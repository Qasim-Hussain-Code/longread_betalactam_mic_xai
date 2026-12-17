"""Gate 0A: is there a real cohort of closed genomes with quantitative beta-lactam MICs?

Pulls every MIC record BV-BRC holds for the six target drugs in E. coli and
K. pneumoniae, keeps the ones whose genome is a complete assembly, and prints
the counts that decide whether the rest of the project is worth building.
Writes nothing but real API output.
"""
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from longread_betalactam_mic_xai import bvbrc, data_io  # noqa: E402

OUT = ROOT / "results" / "tables"
RAW = ROOT / "data" / "raw"

AMR_FIELDS = [
    "genome_id",
    "genome_name",
    "taxon_id",
    "antibiotic",
    "measurement",
    "measurement_value",
    "measurement_sign",
    "measurement_unit",
    "laboratory_typing_method",
    "resistant_phenotype",
    "testing_standard",
    "pmid",
]

GENOME_FIELDS = [
    "genome_id",
    "genome_name",
    "taxon_id",
    "genome_status",
    "contigs",
    "genome_length",
    "sequencing_platform",
    "assembly_method",
    "mlst",
    "assembly_accession",
    "sra_accession",
    "bioproject_accession",
    "biosample_accession",
    "plasmids",
    "chromosomes",
    "collection_year",
    "isolation_country",
]


def fetch_mic_records():
    drugs = list(bvbrc.TARGET_DRUGS)
    drug_q = ",".join(f'"{d}"' for d in drugs)
    frames = []
    for taxon in bvbrc.SPECIES:
        q = (
            f"and(eq(taxon_id,{taxon}),"
            f"in(antibiotic,({drug_q})),"
            f"eq(laboratory_typing_method,MIC))"
        )
        n = bvbrc.count("genome_amr", q)
        print(f"  {bvbrc.SPECIES[taxon]:24s} MIC rows for target drugs: {n}")
        rows = bvbrc.fetch_all("genome_amr", q, select=AMR_FIELDS)
        frames.append(pd.DataFrame(rows))
    return pd.concat(frames, ignore_index=True)


def fetch_genome_meta(genome_ids):
    rows = bvbrc.fetch_by_ids(
        "genome", "genome_id", genome_ids, select=GENOME_FIELDS, chunk=120
    )
    return pd.DataFrame(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    RAW.mkdir(parents=True, exist_ok=True)

    print("\n[1/4] pulling quantitative MIC records from BV-BRC")
    amr = fetch_mic_records()
    print(f"  raw MIC rows: {len(amr)}  genomes: {amr.genome_id.nunique()}")
    amr.to_csv(RAW / "bvbrc_mic_raw.csv", index=False)

    print("\n[2/4] parsing MICs and applying EUCAST v14.0 breakpoints")
    bp = data_io.load_breakpoints("EUCAST")
    parsed = amr.apply(
        lambda r: data_io.parse_mic(
            r.get("measurement_value") or r.get("measurement"),
            r.get("measurement_sign"),
        ),
        axis=1,
        result_type="expand",
    )
    amr["mic"] = parsed[0]
    amr["censor"] = parsed[1]
    amr["log2_mic"] = amr["mic"].map(data_io.log2_mic)
    amr["sir"] = [
        data_io.call_sir(m, c, d, bp)
        for m, c, d in zip(amr["mic"], amr["censor"], amr["antibiotic"])
    ]
    amr["label"] = amr["sir"].map(data_io.binary_label)

    unit = Counter(str(u) for u in amr.get("measurement_unit", []))
    print(f"  measurement units seen: {dict(unit)}")
    print(f"  unparseable MIC strings: {amr.mic.isna().sum()}")
    print(
        f"  censored: left={ (amr.censor=='left').sum() } "
        f"right={ (amr.censor=='right').sum() }"
    )
    print(f"  dropped as ambiguous after censoring: {amr.sir.isna().sum() - amr.mic.isna().sum()}")

    print("\n[3/4] fetching assembly metadata for those genomes")
    gids = sorted(amr.genome_id.dropna().unique())
    meta = fetch_genome_meta(gids)
    print(f"  genome records returned: {len(meta)}")
    meta.to_csv(RAW / "bvbrc_genome_meta.csv", index=False)
    status = Counter(meta.genome_status.fillna("unknown"))
    print(f"  assembly status: {dict(status)}")

    complete = meta[meta.genome_status.str.lower() == "complete"].copy()
    print(f"  complete genomes with target-drug MICs: {len(complete)}")

    print("\n[4/4] Gate 0A summary table")
    keep = amr[amr.genome_id.isin(set(complete.genome_id)) & amr.sir.notna()].copy()
    keep["species"] = keep.taxon_id.map(bvbrc.SPECIES)

    rows = []
    for (sp, drug), g in keep.groupby(["species", "antibiotic"]):
        g = g.drop_duplicates("genome_id")
        rows.append(
            {
                "species": sp,
                "drug": drug,
                "code": bvbrc.TARGET_DRUGS[drug],
                "n_complete_genomes": len(g),
                "n_S": int((g.sir == "S").sum()),
                "n_I": int((g.sir == "I").sum()),
                "n_R": int((g.sir == "R").sum()),
                "pct_R": round(100 * (g.label == 1).mean(), 1),
                "n_censored": int((g.censor != "").sum()),
            }
        )
    summary = pd.DataFrame(rows).sort_values(["species", "code"])
    summary.to_csv(OUT / "gate0a_cohort_summary.csv", index=False)
    keep.to_csv(RAW / "gate0a_mic_complete_genomes.csv", index=False)
    complete.to_csv(RAW / "gate0a_complete_genome_meta.csv", index=False)

    with pd.option_context("display.width", 200, "display.max_columns", 30):
        print(summary.to_string(index=False))

    print(f"\n  unique complete genomes in cohort: {keep.genome_id.nunique()}")
    plat = Counter(
        str(p).split(",")[0].strip() or "unreported"
        for p in complete.sequencing_platform.fillna("")
    )
    print(f"  sequencing platform (first listed): {dict(plat.most_common(8))}")
    sra = complete[complete.sra_accession.fillna("").str.len() > 0]
    print(f"  complete genomes carrying an SRA accession: {len(sra)}")

    return summary


if __name__ == "__main__":
    main()
