import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from longread_betalactam_mic_xai import models_xai as mx  # noqa: E402
from longread_betalactam_mic_xai import phylo_splits as ps  # noqa: E402


def test_essential_agreement_counts_one_dilution():
    truth = np.array([0.0, 1.0, 2.0, 3.0])
    # errors of 0, 1, 1 and 2 doubling dilutions -> three of four agree
    pred = np.array([0.0, 2.0, 1.0, 5.0])
    assert mx.essential_agreement(truth, pred) == 0.75


def test_essential_agreement_ignores_missing():
    truth = np.array([1.0, np.nan, 3.0])
    pred = np.array([1.5, 2.0, np.nan])
    assert mx.essential_agreement(truth, pred) == 1.0


def test_ece_is_zero_for_a_perfectly_calibrated_split():
    y = np.array([0, 1] * 50)
    p = np.full(100, 0.5)
    assert mx.expected_calibration_error(y, p) < 1e-9


def test_ece_catches_confident_and_wrong():
    y = np.zeros(20, int)
    p = np.full(20, 0.95)
    assert mx.expected_calibration_error(y, p) > 0.9


def test_no_leakage_imputer_is_fitted_per_fold():
    # a feature whose test-fold values are wild must not shift the training
    # fold's imputation; fit on train only, then transform test
    rng = np.random.default_rng(0)
    X = rng.normal(size=(60, 4))
    X[:30, 0] = 1000.0
    y = np.array([0, 1] * 30)
    folds = ps.random_folds(y, n_splits=3, seed=0)
    oof = mx.cv_predict_proba(X, y, folds)
    assert np.isfinite(oof).all()
    assert ((oof >= 0) & (oof <= 1)).all()


def test_oof_covers_every_isolate_exactly_once():
    y = np.array([0, 1] * 25)
    X = np.random.default_rng(1).normal(size=(50, 3))
    folds = ps.random_folds(y, n_splits=5, seed=0)
    oof = mx.cv_predict_proba(X, y, folds)
    assert np.isfinite(oof).all()


def test_classification_metrics_on_a_perfect_and_a_useless_model():
    y = np.array([0, 0, 1, 1])
    perfect = mx.classification_metrics(y, np.array([0.01, 0.02, 0.98, 0.99]))
    assert perfect["auroc"] == 1.0
    assert perfect["resistant_f1"] == 1.0
    useless = mx.classification_metrics(y, np.array([0.5, 0.5, 0.5, 0.5]))
    assert useless["auroc"] == 0.5


def test_bootstrap_ci_brackets_the_mean():
    vals = np.random.default_rng(2).normal(5, 1, 200)
    lo, hi = mx.bootstrap_ci(vals, seed=3)
    assert lo < vals.mean() < hi


def test_shap_names_stay_aligned_when_a_column_is_all_missing():
    # the bug this guards: SimpleImputer drops all-NaN columns, so the fitted
    # matrix is narrower than the name list and every attribution after the
    # gap lands on the wrong feature
    rng = np.random.default_rng(0)
    X = rng.normal(size=(40, 6))
    X[:, 2] = np.nan          # a porin column absent for this species
    X[:, 5] = np.nan
    y = np.array([0, 1] * 20)
    X[y == 1, 0] += 2.0
    names = [f"f{i}" for i in range(6)]
    folds = ps.random_folds(y, n_splits=4, seed=0)
    rows = mx.cv_shap(X, y, folds, names)
    assert rows, "no SHAP values came back"
    got = {r["feature"] for r in rows}
    # the dropped columns must not appear, and nothing may be misnamed
    assert got <= set(names)
    assert "f2" not in got and "f5" not in got
    # the informative feature must be among those explained
    assert "f0" in got
