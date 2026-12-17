"""Work Package 3: the ablation ladder, both CV schemes, and the control checks.

For each drug with enough isolates:
  M0  the rule-based baseline (gene presence -> phenotype), no fitting at all
  M1  carried enzyme classes only
  M2  + copy number and replicon architecture
  M3  + upstream IS context and ORF completeness
  M4  + porin integrity

Every rung is scored twice, under random CV and under lineage-blocked CV, and
the gap between them is reported as the leakage estimate. Two negative controls
run alongside: permuted labels, and a model given only housekeeping copy counts.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from longread_betalactam_mic_xai import models_xai as mx  # noqa: E402
from longread_betalactam_mic_xai import phylo_splits as ps  # noqa: E402
from longread_betalactam_mic_xai import rule_baseline as rb  # noqa: E402

RAW = ROOT / "data" / "raw"
TABLES = ROOT / "results" / "tables"

MIN_PER_CLASS = 10  # below this a drug is reported but not modelled

FEATURE_BLOCKS = {
    "gene": lambda cols: [c for c in cols if c.startswith("class_")],
    "dosage": lambda cols: [
        c
        for c in cols
        if c.startswith("copies_")
        or c.startswith("plasmid_copies_")
        or c in {"n_bla_total", "n_bla_plasmid", "n_bla_chromosome",
                 "max_family_copies", "n_plasmids", "total_plasmid_bp"}
    ],
    "promoter": lambda cols: [
        c
        for c in cols
        if c in {"n_bla_with_is_upstream", "min_is_distance_bp", "n_isecp1_upstream",
                 "n_bla_truncated", "frac_bla_truncated", "n_is_elements_genome"}
    ],
    "porin": lambda cols: [c for c in cols if c.startswith("porin_") or c == "n_porins_lost"],
}

CONTROL_BLOCK = lambda cols: [c for c in cols if c.startswith("control_copies_")]


def build_matrix(df, blocks, cols):
    """Feature matrix and the names that go with it, column for column.

    Columns that are entirely missing in this stratum are dropped here rather
    than left to the imputer. SimpleImputer quietly removes all-NaN columns, so
    leaving them in means the fitted matrix is narrower than the name list and
    every SHAP value after the first gap is attributed to the wrong feature.
    The porin columns do exactly this: ompK35 and ompK36 are all-NaN in every
    E. coli stratum, and ompF and ompC in every K. pneumoniae one.
    """
    use = []
    for b in blocks:
        use += FEATURE_BLOCKS[b](cols)
    use = sorted(set(use))
    frame = df[use].apply(pd.to_numeric, errors="coerce")
    keep = [c for c in use if frame[c].notna().any()]
    return frame[keep].to_numpy(dtype=float), keep


def rule_predictions(df):
    rules = rb.load_rules()
    out = []
    for alleles, drug in zip(df["alleles"].fillna(""), df["drug"]):
        names = [a for a in str(alleles).split(";") if a]
        out.append(rb.predict(names, drug, rules))
    return np.asarray(out, int)


def main():
    feats = pd.read_csv(RAW / "features_isolate.csv", low_memory=False)
    cohort = pd.read_csv(RAW / "cohort_mic_long.csv", low_memory=False)
    groups_df = pd.read_csv(RAW / "lineage_groups.csv", low_memory=False)

    df = cohort.merge(feats, on="biosample", how="inner", suffixes=("", "_f"))
    df = df.merge(groups_df[["biosample", "lineage"]], on="biosample", how="left")
    df["lineage"] = df["lineage"].fillna(df["biosample"])  # unknown lineage = its own block
    print(f"isolate-drug rows with features: {len(df)}  isolates: {df.biosample.nunique()}")

    feat_cols = [c for c in feats.columns if c not in {"biosample", "assembly", "species", "alleles"}]
    results, controls, shap_rows, rescued, deltas = [], [], [], [], []

    for (species, drug), g in df.groupby(["species", "drug"]):
        g = g.drop_duplicates("biosample").reset_index(drop=True)
        y = g["label"].to_numpy(int)
        if min(np.bincount(y, minlength=2)) < MIN_PER_CLASS:
            print(f"  skip {species} {drug}: {np.bincount(y, minlength=2).tolist()}")
            continue
        lineage = g["lineage"].to_numpy()
        print(f"\n{species} / {drug}: n={len(g)} R={y.sum()} lineages={len(set(lineage))} "
              f"singleton_frac={ps.singleton_fraction(lineage):.2f}")

        # M0, the rule baseline, is deterministic: no folds needed
        m0 = rule_predictions(g)
        m0_metrics = mx.classification_metrics(y, m0.astype(float))
        discordant = m0 != y
        results.append({"species": species, "drug": drug, "model": "M0_rules",
                        "cv": "none", **m0_metrics})

        schemes = {
            "random": ps.usable_folds(ps.random_folds(y, 5, seed=0), y),
            "blocked": ps.usable_folds(ps.blocked_folds(y, lineage, 5), y),
        }

        oof_store = {}
        for name, blocks in [("M1_genes", ["gene"]),
                             ("M2_dosage", ["gene", "dosage"]),
                             ("M3_promoter", ["gene", "dosage", "promoter"]),
                             ("M4_porin", ["gene", "dosage", "promoter", "porin"])]:
            X, used = build_matrix(g, blocks, feat_cols)
            for cv, folds in schemes.items():
                if not folds:
                    continue
                oof = mx.cv_predict_proba(X, y, folds)
                ok = np.isfinite(oof)
                m = mx.classification_metrics(y[ok], oof[ok])
                results.append({"species": species, "drug": drug, "model": name,
                                "cv": cv, "n_features": len(used), **m})
                oof_store[(name, cv)] = oof

        # --- controls ------------------------------------------------------
        folds = schemes["blocked"]
        if folds:
            Xc = g[CONTROL_BLOCK(feat_cols)].apply(pd.to_numeric, errors="coerce").to_numpy(float)
            if Xc.shape[1]:
                oofc = mx.cv_predict_proba(Xc, y, folds)
                ok = np.isfinite(oofc)
                controls.append({"species": species, "drug": drug,
                                 "control": "housekeeping_copy_number",
                                 **mx.classification_metrics(y[ok], oofc[ok])})

            Xf, _ = build_matrix(g, ["gene", "dosage", "promoter", "porin"], feat_cols)
            rng = np.random.default_rng(0)
            perm_f1 = []
            for _ in range(100):
                yp = ps.permute_within(y, lineage, rng=rng)
                pf = ps.usable_folds(ps.blocked_folds(yp, lineage, 5), yp)
                if not pf:
                    continue
                oofp = mx.cv_predict_proba(Xf, yp, pf)
                ok = np.isfinite(oofp)
                perm_f1.append(mx.classification_metrics(yp[ok], oofp[ok])["resistant_f1"])
            if perm_f1:
                real = next((r for r in results
                             if r["species"] == species and r["drug"] == drug
                             and r["model"] == "M4_porin" and r["cv"] == "blocked"), None)
                obs = real["resistant_f1"] if real else float("nan")
                controls.append({
                    "species": species, "drug": drug, "control": "label_permutation",
                    "n_permutations": len(perm_f1),
                    "perm_resistant_f1_mean": float(np.mean(perm_f1)),
                    "perm_resistant_f1_p95": float(np.percentile(perm_f1, 95)),
                    "observed_resistant_f1": obs,
                    "empirical_p": float((np.sum(np.asarray(perm_f1) >= obs) + 1) / (len(perm_f1) + 1)),
                })

        # --- does the mechanism model actually beat the rules? --------------
        best = oof_store.get(("M4_porin", "blocked"))
        if best is not None:
            ok = np.isfinite(best)
            d_mean, d_lo, d_hi = mx.paired_bootstrap_delta(
                y[ok], m0[ok].astype(float), best[ok], metric="resistant_f1"
            )
            ea = None
            # a censored MIC ('>128') is stored at its boundary, so scoring a
            # regression against it would reward predicting the boundary.
            # Quantitative metrics are computed on exact values only.
            y_log2 = pd.to_numeric(g["log2_mic"], errors="coerce").to_numpy()
            exact = (g["censor"].fillna("") == "").to_numpy()
            y_exact = np.where(exact, y_log2, np.nan)
            Xf_r, _ = build_matrix(g, ["gene", "dosage", "promoter", "porin"], feat_cols)
            reg_oof = mx.cv_predict_regression(Xf_r, y_exact, schemes["blocked"])
            scored = np.isfinite(reg_oof) & np.isfinite(y_exact)
            if scored.sum() >= 10:
                ea = mx.essential_agreement(y_exact[scored], reg_oof[scored])
                rmse = float(np.sqrt(np.mean((reg_oof[scored] - y_exact[scored]) ** 2)))
                rho = float(pd.Series(reg_oof[scored]).corr(
                    pd.Series(y_exact[scored]), method="spearman"))
            else:
                rmse = rho = float("nan")
            deltas.append({
                "species": species, "drug": drug, "n": int(ok.sum()),
                "m0_resistant_f1": m0_metrics["resistant_f1"],
                "m4_resistant_f1_blocked": next(
                    (r["resistant_f1"] for r in results
                     if r["species"] == species and r["drug"] == drug
                     and r["model"] == "M4_porin" and r["cv"] == "blocked"), float("nan")),
                "delta_mean": d_mean, "delta_ci_lo": d_lo, "delta_ci_hi": d_hi,
                "beats_rules": bool(d_lo > 0),
                "n_exact_mic": int(np.isfinite(y_exact).sum()),
                "n_censored_mic": int((~exact).sum()),
                "mic_essential_agreement": ea,
                "mic_rmse_log2": rmse,
                "mic_spearman_rho": rho,
            })

        # --- SHAP on held-out folds only ------------------------------------
        if schemes["blocked"]:
            Xf, used_f = build_matrix(g, ["gene", "dosage", "promoter", "porin"], feat_cols)
            sv = mx.cv_shap(Xf, y, schemes["blocked"], used_f)
            for rec in sv:
                r = g.iloc[rec["row"]]
                shap_rows.append({
                    "species": species, "drug": drug,
                    "biosample": r["biosample"],
                    "feature": rec["feature"],
                    "shap_value": rec["shap_value"],
                    "feature_value": rec["feature_value"],
                })

        # --- which ResFinder-style errors did the mechanism model fix? ------
        if best is not None:
            fixed = discordant & (np.isfinite(best)) & ((best >= 0.5).astype(int) == y)
            for idx in np.where(fixed)[0]:
                r = g.iloc[idx]
                rescued.append({
                    "species": species, "drug": drug,
                    "biosample": r["biosample"], "assembly": r["assembly"],
                    "mic": r["mic"], "sir": r["sir"],
                    "rule_call": int(m0[idx]), "truth": int(y[idx]),
                    "model_prob": float(best[idx]),
                    "alleles": r.get("alleles", ""),
                    "n_bla_total": r.get("n_bla_total"),
                    "max_family_copies": r.get("max_family_copies"),
                    "min_is_distance_bp": r.get("min_is_distance_bp"),
                    "n_porins_lost": r.get("n_porins_lost"),
                    "n_bla_truncated": r.get("n_bla_truncated"),
                })

    TABLES.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(results).to_csv(TABLES / "ablation_metrics.csv", index=False)
    pd.DataFrame(controls).to_csv(TABLES / "controlomics.csv", index=False)
    pd.DataFrame(rescued).to_csv(TABLES / "rescued_discordances.csv", index=False)
    pd.DataFrame(deltas).to_csv(TABLES / "model_vs_rules.csv", index=False)
    shap_df = pd.DataFrame(shap_rows)
    shap_df.to_csv(TABLES / "shap_values_oof.csv", index=False)
    if not shap_df.empty:
        top = (
            shap_df.assign(abs_shap=shap_df.shap_value.abs())
            .groupby(["species", "drug", "feature"])
            .abs_shap.mean()
            .reset_index()
            .sort_values(["species", "drug", "abs_shap"], ascending=[True, True, False])
        )
        top.to_csv(TABLES / "shap_top_features.csv", index=False)
    print(f"\nwrote {len(results)} metric rows, {len(controls)} control rows, "
          f"{len(rescued)} rescued discordances")
    return results


if __name__ == "__main__":
    main()
