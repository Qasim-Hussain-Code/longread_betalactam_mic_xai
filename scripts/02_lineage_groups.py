"""Assigns each isolate a lineage block for phylogeny-blocked cross-validation.

Blocking unit is the MLST sequence type, which is the usual lineage unit for
these two species. STs come from BV-BRC's own typing of the same assemblies,
matched by BioSample. Anything untyped becomes its own block, which is the
conservative choice: it can only make blocked CV harder, never easier.

Prints the singleton fraction, because if most isolates are their own block the
blocked split collapses into the random one and the comparison says nothing.
"""
import re
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from longread_betalactam_mic_xai import bvbrc  # noqa: E402
from longread_betalactam_mic_xai import phylo_splits as ps  # noqa: E402

RAW = ROOT / "data" / "raw"
TABLES = ROOT / "results" / "tables"

ST_RE = re.compile(r"MLST\.[A-Za-z_0-9]+\.(\d+)$")


def st_from_field(value):
    if not isinstance(value, str):
        return None
    m = ST_RE.search(value.strip())
    return f"ST{m.group(1)}" if m else None


def main():
    cohort = pd.read_csv(RAW / "cohort_mic_long.csv", low_memory=False)
    isolates = cohort.drop_duplicates("biosample")[["biosample", "species", "assembly"]]
    accs = sorted(isolates.biosample.unique())
    print(f"isolates needing a lineage: {len(accs)}")

    rows = bvbrc.fetch_by_ids(
        "genome",
        "biosample_accession",
        accs,
        select=["genome_id", "biosample_accession", "mlst", "genome_status", "species"],
        chunk=100,
    )
    print(f"BV-BRC genome records matched: {len(rows)}")

    # one BioSample can map to several BV-BRC records (chromosome, plasmids);
    # keep the first that actually carries a sequence type
    best = {}
    for r in rows:
        bs = r.get("biosample_accession")
        st = st_from_field(r.get("mlst"))
        if not bs or st is None:
            continue
        if bs not in best:
            best[bs] = {"st": st, "bvbrc_genome_id": r.get("genome_id")}

    out = []
    for rec in isolates.itertuples(index=False):
        hit = best.get(rec.biosample)
        if hit:
            lineage = f"{rec.species.split()[0]}_{hit['st']}"
            source = "mlst_bvbrc"
        else:
            lineage = f"untyped_{rec.biosample}"
            source = "singleton_fallback"
        out.append(
            {
                "biosample": rec.biosample,
                "species": rec.species,
                "assembly": rec.assembly,
                "st": hit["st"] if hit else "",
                "lineage": lineage,
                "lineage_source": source,
                "bvbrc_genome_id": hit["bvbrc_genome_id"] if hit else "",
            }
        )

    df = pd.DataFrame(out)
    df.to_csv(RAW / "lineage_groups.csv", index=False)

    typed = (df.lineage_source == "mlst_bvbrc").sum()
    print(f"  typed by MLST      : {typed}/{len(df)} ({100*typed/len(df):.0f}%)")
    print(f"  distinct lineages  : {df.lineage.nunique()}")
    print(f"  singleton fraction : {ps.singleton_fraction(df.lineage):.2f}")
    print("\n  most common STs:")
    for st, n in Counter(df[df.st != ""].lineage).most_common(10):
        print(f"    {st:24s} {n}")

    TABLES.mkdir(parents=True, exist_ok=True)
    (
        df.groupby(["species", "lineage_source"])
        .size()
        .rename("n")
        .reset_index()
        .to_csv(TABLES / "lineage_coverage.csv", index=False)
    )
    return df


if __name__ == "__main__":
    main()
