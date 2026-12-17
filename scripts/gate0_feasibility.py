"""GATE 0: is this study feasible on real data, and is there any signal?

Gate 0A  cohort counts per species and drug, from the fetched cohort table
Gate 0B  baseline rule-caller discordance, and univariate association between
         each mechanism feature and the measured MIC

Pass criteria, checked and printed explicitly at the end:
  (a) at least two target drugs with >= 25 non-susceptible and >= 25 susceptible
  (b) baseline rule-caller discordance >= 12 per cent on those drugs
  (c) a measurable univariate signal (p < 0.05, or a clear effect direction)
      from dosage, IS/promoter context, or porin loss

Nothing here is modelled or fitted; it is counting and rank statistics only.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from longread_betalactam_mic_xai import rule_baseline as rb  # noqa: E402

RAW = ROOT / "data" / "raw"
TABLES = ROOT / "results" / "tables"

MIN_CLASS = 25
MIN_DISCORDANCE = 0.12

CONTINUOUS = [
    ("max_family_copies", "highest copy count of any bla family"),
    ("n_bla_total", "total beta-lactamase genes"),
    ("n_bla_plasmid", "plasmid-borne beta-lactamase genes"),
    ("n_isecp1_upstream", "bla genes with ISEcp1 within 500 bp"),
    ("n_bla_with_is_upstream", "bla genes with any IS within 500 bp"),
    ("n_porins_lost", "major porins not intact"),
    ("n_bla_truncated", "truncated bla ORFs"),
    ("control_copies_rpoB", "CONTROL: rpoB copy number"),
    ("control_copies_gyrB", "CONTROL: gyrB copy number"),
]

BINARY = [
    ("n_porins_lost", "porin loss (>=1 not intact)"),
    ("n_isecp1_upstream", "ISEcp1 upstream of a bla"),
    ("n_bla_truncated", "a truncated bla ORF"),
]


def load(min_frac_named=None, min_year=None):
    """Cohort joined to features, optionally restricted to comparable annotations.

    The restriction exists because the deposited annotations are not comparable
    across this cohort: the share of CDS carrying a gene name runs from 2 per
    cent to 86 per cent, and that share tracks the MIC more strongly than any
    mechanism does. Restricting to a homogeneous band is the only mitigation
    available without re-annotating every genome from scratch.
    """
    cohort = pd.read_csv(RAW / "cohort_mic_long.csv", low_memory=False)
    feats = pd.read_csv(RAW / "features_isolate.csv", low_memory=False)

    qc_path = RAW / "annotation_completeness.csv"
    if qc_path.exists():
        qc = pd.read_csv(qc_path)
        qc["frac_cds_named"] = qc.n_cds_with_gene_name / qc.n_cds.replace(0, np.nan)
        feats = feats.merge(
            qc[["assembly", "frac_cds_named", "frac_essential_named"]],
            on="assembly", how="left",
        )
    elif min_frac_named is not None:
        sys.exit("run scripts/qc_annotation_confound.py first to restrict by annotation")

    if min_frac_named is not None or min_year is not None:
        before = len(feats)
        if min_frac_named is not None:
            feats = feats[feats.frac_cds_named >= min_frac_named]
        if min_year is not None:
            year = pd.to_numeric(
                feats.annotation_date.astype(str).str.extract(r"(\d{4})")[0],
                errors="coerce",
            )
            feats = feats[year >= min_year]
        print(f"annotation restriction: {before} -> {len(feats)} isolates "
              f"(min_frac_named={min_frac_named}, min_year={min_year})")
        cohort = cohort[cohort.biosample.isin(set(feats.biosample))]

    df = cohort.merge(feats.drop(columns=["species"], errors="ignore"),
                      on="biosample", how="inner", suffixes=("", "_f"))
    return cohort, feats, df


def gate0a(cohort):
    print("\n" + "=" * 78)
    print("GATE 0A  cohort: closed genomes with a quantitative MIC")
    print("=" * 78)
    uniq = cohort.drop_duplicates(["biosample", "drug_code"])
    rows = []
    for (sp, code), g in uniq.groupby(["species", "drug_code"]):
        ns = int((g.label == 1).sum())
        s = int((g.label == 0).sum())
        rows.append({
            "species": sp, "drug": code, "n": len(g),
            "n_susceptible": s, "n_nonsusceptible": ns,
            "pct_nonsusceptible": round(100 * ns / len(g), 1),
            "n_censored": int((g.censor.fillna("") != "").sum()),
            "meets_25_25": s >= MIN_CLASS and ns >= MIN_CLASS,
        })
    t = pd.DataFrame(rows).sort_values(["species", "drug"])
    print(t.to_string(index=False))
    print(f"\n  unique isolates         : {cohort.biosample.nunique()}")
    print(f"  isolate-drug datapoints : {len(uniq)}")

    pooled = []
    for code, g in uniq.groupby("drug_code"):
        ns = int((g.label == 1).sum())
        s = int((g.label == 0).sum())
        pooled.append({"drug": code, "n": len(g), "n_susceptible": s,
                       "n_nonsusceptible": ns,
                       "meets_25_25": s >= MIN_CLASS and ns >= MIN_CLASS})
    pt = pd.DataFrame(pooled).sort_values("drug")
    print("\n  pooled across both species:")
    print(pt.to_string(index=False))
    return t, pt


def gate0b_discordance(df):
    print("\n" + "=" * 78)
    print("GATE 0B(i)  baseline rule caller (ResFinder-style) vs measured MIC")
    print("=" * 78)
    rules = rb.load_rules()
    rows = []
    for (sp, code), g in df.drop_duplicates(["biosample", "drug_code"]).groupby(
        ["species", "drug_code"]
    ):
        drug = g.drug.iloc[0]
        pred = np.array([
            rb.predict([a for a in str(al).split(";") if a], drug, rules)
            for al in g.alleles.fillna("")
        ])
        truth = g.label.to_numpy(int)
        fp = int(((pred == 1) & (truth == 0)).sum())
        fn = int(((pred == 0) & (truth == 1)).sum())
        tp = int(((pred == 1) & (truth == 1)).sum())
        tn = int(((pred == 0) & (truth == 0)).sum())
        disc = (fp + fn) / len(g)
        prec = tp / (tp + fp) if tp + fp else 0.0
        rec = tp / (tp + fn) if tp + fn else 0.0
        f1 = 2 * prec * rec / (prec + rec) if prec + rec else 0.0
        rows.append({
            "species": sp, "drug": code, "n": len(g),
            "TP": tp, "TN": tn, "FP": fp, "FN": fn,
            "very_major_error_FN_pct": round(100 * fn / max(1, tp + fn), 1),
            "major_error_FP_pct": round(100 * fp / max(1, tn + fp), 1),
            "discordance_pct": round(100 * disc, 1),
            "resistant_f1": round(f1, 3),
            "meets_12pct": disc >= MIN_DISCORDANCE,
        })
    t = pd.DataFrame(rows).sort_values(["species", "drug"])
    print(t.to_string(index=False))
    return t


def gate0b_signal(df):
    print("\n" + "=" * 78)
    print("GATE 0B(ii)  univariate association with log2 MIC")
    print("=" * 78)
    rows = []
    for (sp, code), g in df.drop_duplicates(["biosample", "drug_code"]).groupby(
        ["species", "drug_code"]
    ):
        if len(g) < 20:
            continue
        y = pd.to_numeric(g.log2_mic, errors="coerce")
        for col, label in CONTINUOUS:
            if col not in g.columns:
                continue
            x = pd.to_numeric(g[col], errors="coerce")
            ok = x.notna() & y.notna()
            if ok.sum() < 20 or x[ok].nunique() < 2:
                continue
            rho, p = spearmanr(x[ok], y[ok])
            rows.append({
                "species": sp, "drug": code, "test": "spearman",
                "feature": col, "label": label, "n": int(ok.sum()),
                "stat": round(float(rho), 3), "p": float(p),
                "is_control": col.startswith("control_"),
            })
        for col, label in BINARY:
            if col not in g.columns:
                continue
            flag = pd.to_numeric(g[col], errors="coerce").fillna(0) > 0
            a, b = y[flag], y[~flag]
            if min(len(a.dropna()), len(b.dropna())) < 5:
                continue
            u, p = mannwhitneyu(a.dropna(), b.dropna(), alternative="two-sided")
            rows.append({
                "species": sp, "drug": code, "test": "mannwhitney",
                "feature": col, "label": label,
                "n": int(len(a.dropna()) + len(b.dropna())),
                "stat": round(float(a.median() - b.median()), 3),
                "p": float(p), "is_control": False,
                "note": f"median log2MIC diff, n_with={len(a.dropna())}",
            })
    t = pd.DataFrame(rows)
    if t.empty:
        print("  no feature had enough variation to test")
        return t
    sig = t[(t.p < 0.05) & (~t.is_control)].sort_values("p")
    print(f"\n  significant associations (p<0.05, excluding controls): {len(sig)}")
    show = sig.head(25)[["species", "drug", "test", "feature", "n", "stat", "p"]]
    if not show.empty:
        show = show.assign(p=show.p.map(lambda v: f"{v:.2e}"))
        print(show.to_string(index=False))
    ctl = t[t.is_control]
    if not ctl.empty:
        print(f"\n  negative controls: {len(ctl)} tests, "
              f"{int((ctl.p < 0.05).sum())} with p<0.05 "
              f"(expect about {0.05*len(ctl):.1f} by chance)")
    return t


def confound_tests(df):
    """Annotation richness and vintage against MIC, on whichever cohort is in play.

    Recomputed here rather than read from a file, because a restricted cohort
    has to be re-tested: carrying over the full cohort's confound numbers would
    make a restriction look effective when it had not been checked.
    """
    rows = []
    uniq = df.drop_duplicates(["biosample", "drug_code"]).copy()
    uniq["year"] = pd.to_numeric(
        uniq.annotation_date.astype(str).str.extract(r"(\d{4})")[0], errors="coerce"
    )
    for (sp, code), g in uniq.groupby(["species", "drug_code"]):
        y = pd.to_numeric(g.log2_mic, errors="coerce")
        for col in ["frac_cds_named", "frac_essential_named", "year"]:
            if col not in g.columns:
                continue
            x = pd.to_numeric(g[col], errors="coerce")
            ok = x.notna() & y.notna()
            if ok.sum() < 20 or x[ok].nunique() < 2:
                continue
            rho, p = spearmanr(x[ok], y[ok])
            rows.append({"species": sp, "drug": code, "variable": col,
                         "n": int(ok.sum()), "rho": round(float(rho), 3),
                         "p": float(p)})
    return pd.DataFrame(rows)


def annotation_qc(feats):
    """Is a porin 'absent' call driven by biology or by an old annotation?

    Assemblies here span more than a decade of annotation vintages, and an
    older run may simply never have called the gene. If absent-calls pile up in
    the older annotations, porin loss is partly an artefact and has to be
    reported that way.
    """
    print("\n" + "=" * 78)
    print("QC  annotation vintage vs porin calls")
    print("=" * 78)
    if "annotation_date" not in feats.columns:
        print("  no annotation dates recorded")
        return pd.DataFrame()

    f = feats.copy()
    f["year"] = pd.to_numeric(
        f.annotation_date.astype(str).str.extract(r"(\d{4})")[0], errors="coerce"
    )
    print(f"  annotation years: {f.year.min():.0f}-{f.year.max():.0f}, "
          f"median {f.year.median():.0f}")

    call_cols = [c for c in f.columns if c.endswith("_call")]
    meth_cols = [c for c in f.columns if c.endswith("_method")]
    for c in meth_cols:
        print(f"  {c:26s}: {f[c].value_counts(dropna=False).to_dict()}")

    rows = []
    for c in call_cols:
        porin = c[len("porin_"):-len("_call")]
        sub = f[f[c].notna()]
        if sub.empty:
            continue
        for state, g in sub.groupby(c):
            rows.append({"porin": porin, "call": state, "n": len(g),
                         "median_annotation_year": float(g.year.median())
                         if g.year.notna().any() else float("nan")})
    t = pd.DataFrame(rows)
    if not t.empty:
        print()
        print(t.to_string(index=False))
        absent = t[t.call == "absent"]
        intact = t[t.call == "intact"]
        if not absent.empty and not intact.empty:
            gap = absent.median_annotation_year.median() - intact.median_annotation_year.median()
            print(f"\n  median annotation year, absent minus intact: {gap:+.0f} years")
            if abs(gap) >= 3:
                print("  WARNING: absent-calls skew to a different annotation era; "
                      "treat porin absence as partly an annotation artefact")
            else:
                print("  no large vintage skew between absent and intact calls")
    return t


def verdict(cohort_tbl, pooled_tbl, disc_tbl, sig_tbl, confound_tbl=None):
    print("\n" + "=" * 78)
    print("GATE 0 VERDICT")
    print("=" * 78)
    passing = cohort_tbl[cohort_tbl.meets_25_25]
    pooled_pass = pooled_tbl[pooled_tbl.meets_25_25]
    print(f"(a) drug-species strata with >=25 S and >=25 NS : {len(passing)}")
    for r in passing.itertuples():
        print(f"      {r.species} {r.drug}: {r.n_susceptible} S / {r.n_nonsusceptible} NS")
    print(f"    pooled-species drugs meeting the same bar  : {len(pooled_pass)}"
          f" ({', '.join(pooled_pass.drug)})")

    enough = disc_tbl[disc_tbl.meets_12pct]
    print(f"\n(b) strata with baseline discordance >=12%      : {len(enough)}/{len(disc_tbl)}")
    for r in enough.sort_values("discordance_pct", ascending=False).head(8).itertuples():
        print(f"      {r.species} {r.drug}: {r.discordance_pct}% "
              f"(FN {r.FN}, FP {r.FP} of n={r.n})")

    n_sig = 0 if sig_tbl.empty else int(((sig_tbl.p < 0.05) & (~sig_tbl.is_control)).sum())
    print(f"\n(c) univariate mechanism signals with p<0.05    : {n_sig}")

    # (d) the controls have to be null, or (c) means nothing. A housekeeping
    # copy count that predicts MIC is not biology; it is the annotation.
    n_ctl = 0 if sig_tbl.empty else int(sig_tbl.is_control.sum())
    n_ctl_sig = 0 if sig_tbl.empty else int(
        ((sig_tbl.p < 0.05) & sig_tbl.is_control).sum()
    )
    print(f"\n(d) negative controls significant              : {n_ctl_sig}/{n_ctl}"
          f" (expect about {0.05 * n_ctl:.1f})")
    worst_conf = None
    if confound_tbl is not None and not confound_tbl.empty:
        w = confound_tbl.reindex(confound_tbl.rho.abs().sort_values(ascending=False).index)
        worst_conf = w.iloc[0]
        n_conf_sig = int((confound_tbl.p < 0.05).sum())
        print(f"    annotation-confound tests significant      : {n_conf_sig}/{len(confound_tbl)}")
        print(f"    strongest confound: {worst_conf.variable} vs MIC in "
              f"{worst_conf.species} {worst_conf.drug}, rho={worst_conf.rho}, "
              f"p={worst_conf.p:.1e}")

    crit_a = len(passing) >= 2 or len(pooled_pass) >= 2
    crit_b = len(enough) >= 2
    crit_c = n_sig > 0
    n_conf_sig = 0
    if confound_tbl is not None and not confound_tbl.empty:
        n_conf_sig = int((confound_tbl.p < 0.05).sum())
    if n_ctl == 0:
        # the housekeeping counts went constant, so they carry no information
        # either way; the annotation-confound tests have to decide (d) instead
        crit_d = confound_tbl is not None and not confound_tbl.empty and n_conf_sig == 0
        print("    note: housekeeping controls were constant and could not be tested,"
              " so (d) rests on the annotation-confound tests")
    else:
        crit_d = n_ctl_sig <= max(1, round(0.1 * n_ctl)) and n_conf_sig == 0
    print(f"\n    (a) class balance        : {'PASS' if crit_a else 'FAIL'}")
    print(f"    (b) discordance          : {'PASS' if crit_b else 'FAIL'}")
    print(f"    (c) mechanism signal     : {'PASS' if crit_c else 'FAIL'}")
    print(f"    (d) controls are null    : {'PASS' if crit_d else 'FAIL'}")

    if crit_a and crit_b and crit_c and crit_d:
        print("\n  GATE 0: PASS")
    elif crit_a and crit_b and crit_c:
        print("\n  GATE 0: CONDITIONAL PASS - cohort and discordance are real, but")
        print("  the negative controls are not null, so the univariate 'signal' in")
        print("  (c) cannot yet be separated from annotation artefact. Every feature")
        print("  here is derived from each genome's deposited annotation, and those")
        print("  annotations are not comparable across the cohort. Uniform")
        print("  re-annotation of all genomes with one tool and one database")
        print("  version is required before work package 3 is run.")
    else:
        print("\n  GATE 0: DOES NOT PASS")
    return {"a": crit_a, "b": crit_b, "c": crit_c, "d": crit_d}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--min-frac-named", type=float, default=None,
                    help="keep only isolates whose annotation names at least this "
                         "share of CDS (try 0.35)")
    ap.add_argument("--min-year", type=int, default=None,
                    help="keep only annotations from this year onward (try 2018)")
    ap.add_argument("--tag", default="", help="suffix for the output tables")
    args = ap.parse_args()

    TABLES.mkdir(parents=True, exist_ok=True)
    cohort, feats, df = load(args.min_frac_named, args.min_year)
    print(f"cohort rows {len(cohort)}, isolates with features {feats.biosample.nunique()}, "
          f"merged rows {len(df)}")

    t_a, t_pooled = gate0a(cohort)
    t_qc = annotation_qc(feats)
    t_disc = gate0b_discordance(df)
    t_sig = gate0b_signal(df)

    tag = f"_{args.tag}" if args.tag else ""
    t_a.to_csv(TABLES / f"gate0a_cohort{tag}.csv", index=False)
    t_pooled.to_csv(TABLES / f"gate0a_cohort_pooled{tag}.csv", index=False)
    t_disc.to_csv(TABLES / f"gate0b_baseline_discordance{tag}.csv", index=False)
    t_sig.to_csv(TABLES / f"gate0b_univariate_signal{tag}.csv", index=False)
    if not t_qc.empty:
        t_qc.to_csv(TABLES / "qc_annotation_vintage.csv", index=False)

    t_conf = confound_tests(df)
    if not t_conf.empty:
        t_conf.to_csv(TABLES / f"gate0_annotation_confound{tag}.csv", index=False)
    verdict(t_a, t_pooled, t_disc, t_sig, t_conf)


if __name__ == "__main__":
    main()
