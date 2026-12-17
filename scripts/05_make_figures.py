"""Publication figures, drawn straight from the results tables.

Each panel reads a CSV written by an earlier script. If a table is missing the
figure is skipped with a note rather than drawn from nothing.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from longread_betalactam_mic_xai import plotting as pl  # noqa: E402

RAW = ROOT / "data" / "raw"
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"

DRUG_ORDER = ["TZP", "AMC", "FEP", "CAZ", "ETP", "MEM"]


def fig_cohort(cohort):
    """MIC distribution per drug, with the EUCAST breakpoint marked."""
    import json

    bp = json.loads((ROOT / "configs" / "breakpoints.json").read_text())["EUCAST"]
    drugs = [d for d in DRUG_ORDER if d in set(cohort.drug_code)]
    species = sorted(cohort.species.unique())
    fig, axes = plt.subplots(
        len(species), len(drugs), figsize=(2.3 * len(drugs), 2.6 * len(species)),
        sharey=False, squeeze=False, layout="constrained",
    )
    for i, sp in enumerate(species):
        for j, code in enumerate(drugs):
            ax = axes[i][j]
            sub = cohort[(cohort.species == sp) & (cohort.drug_code == code)]
            if sub.empty:
                ax.set_axis_off()
                continue
            vals = sub.log2_mic.dropna()
            bins = np.arange(np.floor(vals.min()) - 0.5, np.ceil(vals.max()) + 1.5, 1)
            ax.hist(vals, bins=bins, color="#4C72B0", edgecolor="white", linewidth=0.5)
            drug = sub.drug.iloc[0]
            if drug in bp:
                ax.axvline(np.log2(bp[drug]["r_min"]), color="#C44E52", lw=1.2, ls="--")
            ax.set_title(f"{sp.split()[0]} {code}", fontsize=9)
            ax.set_xlabel("log2 MIC (mg/L)")
            if j == 0:
                ax.set_ylabel("isolates")
            pl.annotate_n(ax, len(sub))
    fig.suptitle("Measured MIC distributions, dashed line = EUCAST resistant breakpoint")
    return pl.save(fig, FIGS, "fig1_cohort_mic_distributions")


def fig_ablation(metrics):
    """Resistant-class F1 up the ladder, random CV beside lineage-blocked CV."""
    m = metrics[metrics.cv.isin(["random", "blocked"])]
    if m.empty:
        return None
    keys = m.groupby(["species", "drug"]).size().index.tolist()
    fig, axes = plt.subplots(1, len(keys), figsize=(3.1 * len(keys), 3.1), squeeze=False)
    order = ["M1_genes", "M2_dosage", "M3_promoter", "M4_porin"]
    for ax, (sp, drug) in zip(axes[0], keys):
        sub = m[(m.species == sp) & (m.drug == drug)]
        x = np.arange(len(order))
        for k, cv in enumerate(["random", "blocked"]):
            vals = [
                sub[(sub.model == mod) & (sub.cv == cv)].resistant_f1.mean()
                for mod in order
            ]
            ax.bar(x + (k - 0.5) * 0.38, vals, width=0.36,
                   color=pl.PALETTE[cv], label=cv if ax is axes[0][0] else None)
        base = metrics[(metrics.species == sp) & (metrics.drug == drug)
                       & (metrics.model == "M0_rules")]
        if not base.empty:
            ax.axhline(base.resistant_f1.iloc[0], color=pl.PALETTE["M0_rules"],
                       ls=":", lw=1.4,
                       label="M0 rules" if ax is axes[0][0] else None)
        ax.set_xticks(x)
        ax.set_xticklabels([pl.LABELS[o] for o in order], rotation=30, ha="right")
        ax.set_ylim(0, 1.02)
        ax.set_title(f"{sp.split()[0]} {drug}", fontsize=9)
        if ax is axes[0][0]:
            ax.set_ylabel("resistant-class F1")
            ax.legend(fontsize=8, loc="lower right")
    fig.suptitle("Ablation ladder: what each mechanism family adds", y=1.03)
    return pl.save(fig, FIGS, "fig2_ablation_ladder")


def fig_leakage(metrics):
    """Random minus blocked, i.e. how much the optimistic split flatters each model."""
    piv = (
        metrics[metrics.cv.isin(["random", "blocked"])]
        .pivot_table(index=["species", "drug", "model"], columns="cv",
                     values="resistant_f1", aggfunc="mean")
        .dropna()
        .reset_index()
    )
    if piv.empty:
        return None
    piv["delta"] = piv["random"] - piv["blocked"]
    fig, ax = plt.subplots(figsize=(1.1 * len(piv) + 2, 3.2))
    labels = [f"{r.species.split()[0][0]}.{r.drug[:3]}\n{pl.LABELS.get(r.model, r.model)}"
              for r in piv.itertuples()]
    colors = [pl.PALETTE.get(r.model, "#888888") for r in piv.itertuples()]
    ax.bar(np.arange(len(piv)), piv.delta, color=colors)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(np.arange(len(piv)))
    ax.set_xticklabels(labels, fontsize=7, rotation=45, ha="right")
    ax.set_ylabel("F1 random − F1 blocked")
    ax.set_title("Phylogenetic leakage: positive means random CV was optimistic")
    return pl.save(fig, FIGS, "fig3_phylogenetic_leakage")


def fig_controls(controls):
    perm = controls[controls.control == "label_permutation"]
    if perm.empty:
        return None
    fig, ax = plt.subplots(figsize=(1.6 * len(perm) + 2, 3.2))
    x = np.arange(len(perm))
    ax.bar(x - 0.19, perm.perm_resistant_f1_mean, width=0.36,
           color="#B0B0B0", label="permuted labels (mean)")
    ax.bar(x + 0.19, perm.observed_resistant_f1, width=0.36,
           color=pl.PALETTE["M4_porin"], label="observed M4")
    for i, r in enumerate(perm.itertuples()):
        ax.plot([i - 0.19], [r.perm_resistant_f1_p95], marker="_", ms=14,
                color="#444444")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r.species.split()[0][0]}. {r.drug[:12]}"
                        for r in perm.itertuples()], fontsize=8, rotation=20, ha="right")
    ax.set_ylabel("resistant-class F1")
    ax.set_title("Negative control: permuted labels (dash = 95th percentile of null)")
    ax.legend(fontsize=8)
    return pl.save(fig, FIGS, "fig4_label_permutation_control")


def fig_shap_beeswarm(shap_df, top_n=12):
    """Global SHAP per drug: which mechanism moves the prediction, and which way."""
    made = []
    for (sp, drug), g in shap_df.groupby(["species", "drug"]):
        order = (
            g.assign(a=g.shap_value.abs())
            .groupby("feature")
            .a.mean()
            .sort_values(ascending=False)
            .head(top_n)
            .index.tolist()
        )
        if not order:
            continue
        fig, ax = plt.subplots(figsize=(5.6, 0.34 * len(order) + 1.6))
        for i, feat in enumerate(order[::-1]):
            sub = g[g.feature == feat]
            vals = sub.shap_value.to_numpy()
            fv = sub.feature_value.to_numpy()
            rng = np.ptp(fv)
            norm = (fv - fv.min()) / rng if rng > 0 else np.full_like(fv, 0.5)
            jitter = (np.random.default_rng(i).random(len(vals)) - 0.5) * 0.32
            ax.scatter(vals, np.full(len(vals), i) + jitter, c=norm, cmap="coolwarm",
                       s=11, alpha=0.8, linewidths=0)
        ax.axvline(0, color="#333333", lw=0.8)
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels(order[::-1], fontsize=8)
        ax.set_xlabel("SHAP value (effect on predicted non-susceptibility)")
        ax.set_title(f"{sp} / {drug}: mechanism drivers (out-of-fold)", fontsize=9)
        sm = plt.cm.ScalarMappable(cmap="coolwarm")
        sm.set_array([])
        cb = fig.colorbar(sm, ax=ax, pad=0.02, fraction=0.03)
        cb.set_label("feature value (low to high)", fontsize=7)
        cb.ax.tick_params(labelsize=6)
        made.append(pl.save(fig, FIGS, f"fig5_shap_{sp.split()[0].lower()}_{drug[:12]}"))
    return made


def fig_rescued_cases(rescued, shap_df, max_cases=6):
    """Local explanations for isolates the rule caller got wrong and the model fixed."""
    if rescued.empty or shap_df.empty:
        return []
    made = []
    cases = rescued.head(max_cases)
    n = len(cases)
    fig, axes = plt.subplots(n, 1, figsize=(6.4, 2.3 * n), squeeze=False)
    for ax, case in zip(axes[:, 0], cases.itertuples()):
        g = shap_df[
            (shap_df.biosample == case.biosample)
            & (shap_df.drug == case.drug)
            & (shap_df.species == case.species)
        ]
        if g.empty:
            ax.set_axis_off()
            continue
        g = g.assign(a=g.shap_value.abs()).sort_values("a", ascending=False).head(8)
        colors = ["#C44E52" if v > 0 else "#4C72B0" for v in g.shap_value]
        ax.barh(np.arange(len(g))[::-1], g.shap_value, color=colors)
        ax.set_yticks(np.arange(len(g))[::-1])
        ax.set_yticklabels(g.feature, fontsize=7)
        ax.axvline(0, color="#333333", lw=0.8)
        direction = "called S, truly R" if case.truth == 1 else "called R, truly S"
        ax.set_title(
            f"{case.biosample}  {case.drug}  MIC {case.mic} mg/L ({case.sir})"
            f"  |  rules {direction}  |  model p={case.model_prob:.2f}",
            fontsize=8,
        )
        ax.set_xlabel("SHAP value", fontsize=8)
    fig.suptitle("Rescued rule-caller discordances: why the model disagreed", y=1.005)
    made.append(pl.save(fig, FIGS, "fig6_rescued_discordance_cases"))
    return made


def fig_confound(cohort, feats, qc):
    """The Gate 0 headline: annotation vintage, not biology, tracks the MIC."""
    df = cohort.merge(feats[["biosample", "assembly", "annotation_date"]],
                      on="biosample", how="inner", suffixes=("", "_f"))
    df = df.merge(qc, left_on="assembly_f", right_on="assembly", how="left",
                  suffixes=("", "_qc"))
    df["frac_cds_named"] = df.n_cds_with_gene_name / df.n_cds
    df["year"] = pd.to_numeric(
        df.annotation_date.astype(str).str.extract(r"(\d{4})")[0], errors="coerce"
    )

    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.3), layout="constrained")

    # panel A: the confound itself, on the best powered stratum
    sub = df[(df.species == "Klebsiella pneumoniae") & (df.drug_code == "CAZ")]
    sub = sub.drop_duplicates("biosample")
    ax = axes[0]
    ax.scatter(sub.frac_cds_named, sub.log2_mic, s=16, alpha=0.65,
               color="#C44E52", linewidths=0)
    ax.set_xlabel("share of CDS carrying a gene name")
    ax.set_ylabel("log2 MIC (mg/L)")
    ax.set_title("K. pneumoniae ceftazidime", fontsize=9)
    ok = sub.frac_cds_named.notna() & sub.log2_mic.notna()
    if ok.sum() > 5:
        rho = sub.loc[ok, "frac_cds_named"].corr(sub.loc[ok, "log2_mic"],
                                                 method="spearman")
        ax.text(0.97, 0.04, f"rho = {rho:.2f}", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=9)
    pl.annotate_n(ax, int(ok.sum()), where=(0.97, 0.97))

    # panel B: how annotation richness changed over the years
    ax = axes[1]
    byyear = df.drop_duplicates("biosample").groupby("year").frac_cds_named.median()
    ax.bar(byyear.index.astype(int).astype(str), byyear.values, color="#4C72B0")
    ax.set_xlabel("annotation year")
    ax.set_ylabel("median share of CDS named")
    ax.set_title("annotations are not comparable", fontsize=9)
    ax.tick_params(axis="x", rotation=60, labelsize=7)

    # panel C: the mechanism counts follow the annotation, not the biology
    ax = axes[2]
    iso = feats.copy()
    iso["year"] = pd.to_numeric(
        iso.annotation_date.astype(str).str.extract(r"(\d{4})")[0], errors="coerce"
    )
    iso["era"] = np.where(iso.year >= 2025, "2025 to 2026", "before 2025")
    cols = ["n_porins_lost", "n_bla_total", "n_bla_with_is_upstream"]
    labels = ["porins lost", "bla genes", "bla with IS"]
    means = iso.groupby("era")[cols].mean()
    x = np.arange(len(cols))
    for k, era in enumerate(means.index):
        ax.bar(x + (k - 0.5) * 0.38, means.loc[era, cols].values, width=0.36,
               label=era, color=["#8C8C8C", "#55A868"][k])
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("mean per isolate")
    ax.set_title("features follow the annotation era", fontsize=9)
    ax.legend(fontsize=8)

    fig.suptitle("Gate 0: the mechanism features are confounded with annotation vintage")
    return pl.save(fig, FIGS, "fig7_annotation_confound")


def main():
    pl.style()
    FIGS.mkdir(parents=True, exist_ok=True)
    made = []

    cohort_path = RAW / "cohort_mic_long.csv"
    if cohort_path.exists():
        made.append(fig_cohort(pd.read_csv(cohort_path, low_memory=False)))
    else:
        print("  no cohort table; skipping figure 1")

    qc_path = RAW / "annotation_completeness.csv"
    feat_path = RAW / "features_isolate.csv"
    if cohort_path.exists() and qc_path.exists() and feat_path.exists():
        made.append(fig_confound(
            pd.read_csv(cohort_path, low_memory=False),
            pd.read_csv(feat_path, low_memory=False),
            pd.read_csv(qc_path),
        ))
    else:
        print("  no annotation QC table; skipping the confound figure")

    met_path = TABLES / "ablation_metrics.csv"
    if met_path.exists():
        metrics = pd.read_csv(met_path)
        made.append(fig_ablation(metrics))
        made.append(fig_leakage(metrics))
    else:
        print("  no ablation table; skipping figures 2 and 3")

    ctl_path = TABLES / "controlomics.csv"
    if ctl_path.exists():
        made.append(fig_controls(pd.read_csv(ctl_path)))
    else:
        print("  no control table; skipping figure 4")

    shap_path = TABLES / "shap_values_oof.csv"
    if shap_path.exists():
        shap_df = pd.read_csv(shap_path, low_memory=False)
        if not shap_df.empty:
            made += fig_shap_beeswarm(shap_df)
            resc_path = TABLES / "rescued_discordances.csv"
            if resc_path.exists():
                made += fig_rescued_cases(pd.read_csv(resc_path), shap_df)
    else:
        print("  no SHAP table; skipping figures 5 and 6")

    for m in made:
        if m:
            print(f"  wrote {m.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
