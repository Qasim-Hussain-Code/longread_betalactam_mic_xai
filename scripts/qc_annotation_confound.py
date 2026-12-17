"""QC: how much of the apparent signal is annotation vintage rather than biology?

The housekeeping negative control failed: rpoB copy number correlated with MIC
at rho ~ -0.44. rpoB is essential and present in every one of these genomes, so
a count of zero means the annotation never labelled it, not that the gene is
missing. The control was therefore measuring annotation completeness, and
annotation completeness tracks resistance here because the resistant Klebsiella
clones in this cohort were deposited years earlier than the susceptible ones.

This script measures that confound directly: for a panel of genes every
Enterobacterales genome must carry, it counts how many the annotation actually
names, then tests that score against MIC. Reads only cached GFFs; no network.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from longread_betalactam_mic_xai import genome_features as gf  # noqa: E402

RAW = ROOT / "data" / "raw"
GFF = ROOT / "data" / "gff"
TABLES = ROOT / "results" / "tables"

# genes no viable Enterobacterales genome can be without. Any that the
# annotation fails to name is a naming gap, not a biological absence.
ESSENTIAL = ["rpoB", "rpoA", "rpoC", "gyrA", "gyrB", "recA", "dnaA", "ftsZ",
             "rpsL", "groL", "tuf", "atpD", "infB", "pgi", "mdh"]


def completeness(text):
    feats = gf.parse_gff(text)
    named = set()
    for f in feats:
        if f["type"] != "CDS":
            continue
        g = (f["gene"] or "").strip()
        if g in ESSENTIAL:
            named.add(g)
    return {
        "n_essential_named": len(named),
        "frac_essential_named": len(named) / len(ESSENTIAL),
        "n_cds_with_gene_name": sum(
            1 for f in feats if f["type"] == "CDS" and f["gene"]
        ),
        "n_cds": sum(1 for f in feats if f["type"] == "CDS"),
    }


def main():
    feats = pd.read_csv(RAW / "features_isolate.csv", low_memory=False)
    rows = []
    for acc in feats.assembly:
        path = GFF / f"{acc}.gff"
        if not path.exists():
            continue
        rec = completeness(path.read_text(encoding="utf-8", errors="replace"))
        rows.append({"assembly": acc, **rec})
    qc = pd.DataFrame(rows)
    if qc.empty:
        print("no cached GFFs found")
        return qc
    qc["frac_cds_named"] = qc.n_cds_with_gene_name / qc.n_cds.replace(0, np.nan)
    qc.to_csv(RAW / "annotation_completeness.csv", index=False)

    print("annotation completeness across the cohort")
    print(f"  essential genes named, of {len(ESSENTIAL)}: "
          f"median {qc.n_essential_named.median():.0f}, "
          f"range {qc.n_essential_named.min()}-{qc.n_essential_named.max()}")
    print(f"  CDS carrying any gene name: median "
          f"{100*qc.frac_cds_named.median():.1f}%, "
          f"range {100*qc.frac_cds_named.min():.1f}-{100*qc.frac_cds_named.max():.1f}%")

    # mechanism counts split by annotation era: if these differ, the features
    # are measuring the annotation as much as the genome
    feats2 = feats.copy()
    feats2["year"] = pd.to_numeric(
        feats2.annotation_date.astype(str).str.extract(r"(\d{4})")[0], errors="coerce"
    )
    feats2["era"] = np.where(feats2.year >= 2025, "2025_to_2026", "before_2025")
    era_cols = ["n_porins_lost", "n_bla_total", "n_bla_with_is_upstream",
                "n_bla_plasmid", "max_family_copies"]
    era = (
        feats2.groupby("era")[era_cols]
        .mean()
        .round(2)
        .join(feats2.groupby("era").size().rename("n_isolates"))
        .reset_index()
    )
    era.to_csv(TABLES / "qc_annotation_era_features.csv", index=False)
    print("\nmean mechanism counts per isolate, by annotation era:")
    print(era.to_string(index=False))

    cohort = pd.read_csv(RAW / "cohort_mic_long.csv", low_memory=False)
    df = cohort.merge(feats[["assembly", "biosample", "annotation_date"]],
                      on="biosample", how="inner", suffixes=("", "_f"))
    df = df.merge(qc, left_on="assembly_f", right_on="assembly", how="left",
                  suffixes=("", "_qc"))
    df["year"] = pd.to_numeric(
        df.annotation_date.astype(str).str.extract(r"(\d{4})")[0], errors="coerce"
    )

    print("\nconfound tests (these should be null if annotation is uniform):")
    out = []
    for (sp, code), g in df.drop_duplicates(["biosample", "drug_code"]).groupby(
        ["species", "drug_code"]
    ):
        y = pd.to_numeric(g.log2_mic, errors="coerce")
        for col in ["frac_essential_named", "frac_cds_named", "year"]:
            x = pd.to_numeric(g[col], errors="coerce")
            ok = x.notna() & y.notna()
            if ok.sum() < 20 or x[ok].nunique() < 2:
                continue
            rho, p = spearmanr(x[ok], y[ok])
            out.append({"species": sp, "drug": code, "variable": col,
                        "n": int(ok.sum()), "rho": round(float(rho), 3),
                        "p": float(p)})
    t = pd.DataFrame(out)
    if not t.empty:
        t.to_csv(TABLES / "qc_annotation_confound.csv", index=False)
        sig = t[t.p < 0.05]
        print(f"  {len(sig)} of {len(t)} tests significant at p<0.05")
        show = sig.sort_values("p").head(15).assign(p=lambda d: d.p.map("{:.2e}".format))
        print(show.to_string(index=False))
        print("\n  interpretation: a non-zero rho here means annotation vintage or")
        print("  annotation richness, not biology, tracks the MIC in this cohort.")
        print("  Any gene-name-derived feature inherits that confound.")
    return t


if __name__ == "__main__":
    main()
