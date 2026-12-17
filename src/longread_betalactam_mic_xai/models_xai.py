"""The ablation ladder, its metrics, and the leakage-free fold loop.

Every transform that learns anything from the data (imputation, scaling) is
fitted inside the training fold only. Nothing is fitted on the full matrix
before splitting, which is the usual way results in this field end up optimistic.
"""
import numpy as np
from sklearn.ensemble import (
    HistGradientBoostingRegressor,
    RandomForestClassifier,
)
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    brier_score_loss,
    f1_score,
    roc_auc_score,
)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

# the ladder: each rung adds one mechanism family to the one before it
LADDER = {
    "M1_genes": ["gene"],
    "M2_dosage": ["gene", "dosage"],
    "M3_promoter": ["gene", "dosage", "promoter"],
    "M4_porin": ["gene", "dosage", "promoter", "porin"],
}


def make_classifier(kind="gb", seed=0):
    if kind == "gb":
        # A random forest, not boosting, because these strata are 40-170
        # isolates: gradient boosting spent most of its time on per-fit setup
        # rather than on learning, and the 100-fold permutation control then
        # took 20 minutes a drug. The forest is about three times faster here,
        # copes better with the small resistant classes, and TreeExplainer
        # reads it directly. n_jobs stays at 1: on data this small the thread
        # handoff costs more than the trees do.
        model = RandomForestClassifier(
            n_estimators=200,
            min_samples_leaf=2,
            max_features="sqrt",
            class_weight="balanced",
            n_jobs=1,
            random_state=seed,
        )
        # trees take the raw numbers; only imputation is needed
        return Pipeline([("impute", SimpleImputer(strategy="median")), ("model", model)])
    model = LogisticRegression(max_iter=5000, C=1.0, class_weight="balanced")
    return Pipeline(
        [
            ("impute", SimpleImputer(strategy="median")),
            ("scale", StandardScaler()),
            ("model", model),
        ]
    )


def make_regressor(seed=0):
    model = HistGradientBoostingRegressor(
        max_iter=120,
        learning_rate=0.1,
        max_leaf_nodes=8,
        min_samples_leaf=5,
        l2_regularization=1.0,
        early_stopping=False,
        random_state=seed,
    )
    return Pipeline([("impute", SimpleImputer(strategy="median")), ("model", model)])


def expected_calibration_error(y, p, bins=10):
    """Mean gap between confidence and accuracy, over equal-width probability bins."""
    y, p = np.asarray(y, float), np.asarray(p, float)
    edges = np.linspace(0, 1, bins + 1)
    ece = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (p > lo) & (p <= hi) if lo > 0 else (p >= lo) & (p <= hi)
        if not m.any():
            continue
        ece += m.mean() * abs(y[m].mean() - p[m].mean())
    return ece


def essential_agreement(y_true_log2, y_pred_log2):
    """Share of predictions within one two-fold dilution of the measured MIC.

    EA is the accepted yardstick for a quantitative MIC method: on a log2 scale
    'within one doubling dilution' is simply an absolute error of 1 or less.
    """
    y_true = np.asarray(y_true_log2, float)
    y_pred = np.asarray(y_pred_log2, float)
    ok = np.isfinite(y_true) & np.isfinite(y_pred)
    if not ok.any():
        return float("nan")
    return float((np.abs(y_pred[ok] - y_true[ok]) <= 1.0).mean())


def classification_metrics(y, p, threshold=0.5):
    y = np.asarray(y, int)
    p = np.asarray(p, float)
    pred = (p >= threshold).astype(int)
    out = {
        "n": int(len(y)),
        "n_resistant": int(y.sum()),
        "macro_f1": f1_score(y, pred, average="macro", zero_division=0),
        "resistant_f1": f1_score(y, pred, pos_label=1, zero_division=0),
        "brier": brier_score_loss(y, p),
        "ece": expected_calibration_error(y, p),
    }
    if len(set(y)) > 1:
        out["auroc"] = roc_auc_score(y, p)
        out["auprc"] = average_precision_score(y, p)
    else:
        out["auroc"] = float("nan")
        out["auprc"] = float("nan")
    return out


def cv_predict_proba(X, y, folds, kind="gb", seed=0):
    """Out-of-fold probabilities. The estimator never sees the test fold."""
    X = np.asarray(X, float)
    y = np.asarray(y, int)
    oof = np.full(len(y), np.nan)
    for tr, te in folds:
        clf = make_classifier(kind, seed=seed)
        clf.fit(X[tr], y[tr])
        oof[te] = clf.predict_proba(X[te])[:, 1]
    return oof


def cv_predict_regression(X, y_log2, folds, seed=0):
    X = np.asarray(X, float)
    y = np.asarray(y_log2, float)
    oof = np.full(len(y), np.nan)
    for tr, te in folds:
        keep = np.isfinite(y[tr])
        if keep.sum() < 10:
            continue
        reg = make_regressor(seed=seed)
        reg.fit(X[tr][keep], y[tr][keep])
        oof[te] = reg.predict(X[te])
    return oof


def cv_shap(X, y, folds, feature_names, kind="gb", seed=0):
    """SHAP values for held-out isolates only.

    Explaining a model on the rows it was fitted to overstates how clean the
    signal is, so each fold explains only its own test rows and the pieces are
    concatenated.
    """
    import shap

    X = np.asarray(X, float)
    y = np.asarray(y, int)
    rows = []
    for tr, te in folds:
        clf = make_classifier(kind, seed=seed)
        clf.fit(X[tr], y[tr])
        imp = clf.named_steps["impute"]
        Xte = imp.transform(X[te])
        # the imputer drops any column it saw no value for in this fold, so
        # the names have to follow it or the attributions shift along
        names = feature_names
        if Xte.shape[1] != len(feature_names):
            kept = ~np.isnan(getattr(imp, "statistics_", np.zeros(len(feature_names))))
            names = [n for n, k in zip(feature_names, kept) if k]
            if len(names) != Xte.shape[1]:
                continue
        model = clf.named_steps["model"]
        try:
            explainer = shap.TreeExplainer(model)
            vals = explainer.shap_values(Xte)
        except Exception:
            continue
        vals = np.asarray(vals)
        if vals.ndim == 3:  # some versions return one block per class
            vals = vals[..., 1] if vals.shape[-1] == 2 else vals[1]
        for local_i, global_i in enumerate(te):
            for f_i, fname in enumerate(names):
                rows.append(
                    {
                        "row": int(global_i),
                        "feature": fname,
                        "shap_value": float(vals[local_i, f_i]),
                        "feature_value": float(Xte[local_i, f_i]),
                    }
                )
    return rows


def bootstrap_ci(values, stat=np.mean, n=1000, alpha=0.05, seed=0):
    """Percentile CI, so the headline numbers carry an interval rather than a point."""
    rng = np.random.default_rng(seed)
    values = np.asarray(values, float)
    values = values[np.isfinite(values)]
    if len(values) < 2:
        return (float("nan"), float("nan"))
    draws = [stat(rng.choice(values, len(values), replace=True)) for _ in range(n)]
    return (
        float(np.percentile(draws, 100 * alpha / 2)),
        float(np.percentile(draws, 100 * (1 - alpha / 2))),
    )


def paired_bootstrap_delta(y, p_a, p_b, metric="resistant_f1", n=1000, seed=0):
    """CI on metric(B) - metric(A) over the same isolates, resampled together."""
    rng = np.random.default_rng(seed)
    y = np.asarray(y, int)
    p_a, p_b = np.asarray(p_a, float), np.asarray(p_b, float)
    ok = np.isfinite(p_a) & np.isfinite(p_b)
    y, p_a, p_b = y[ok], p_a[ok], p_b[ok]
    deltas = []
    for _ in range(n):
        idx = rng.choice(len(y), len(y), replace=True)
        if len(set(y[idx])) < 2:
            continue
        a = classification_metrics(y[idx], p_a[idx])[metric]
        b = classification_metrics(y[idx], p_b[idx])[metric]
        deltas.append(b - a)
    if not deltas:
        return (float("nan"), float("nan"), float("nan"))
    return (
        float(np.mean(deltas)),
        float(np.percentile(deltas, 2.5)),
        float(np.percentile(deltas, 97.5)),
    )
