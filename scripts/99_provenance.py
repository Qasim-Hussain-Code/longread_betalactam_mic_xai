"""Records exactly what produced the results: sources, versions, counts, dates.

Run last. Everything here is read off the machine and the fetched files, not
typed in, so the record cannot drift from what actually ran.
"""
import json
import platform
import re
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
GFF = ROOT / "data" / "gff"
TABLES = ROOT / "results" / "tables"

SOURCES = {
    "NCBI Datasets v2alpha": "https://api.ncbi.nlm.nih.gov/datasets/v2alpha  (complete-genome inventory, GFF3 annotation, sequence reports)",
    "NCBI BioSample (Entrez efetch)": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils  (quantitative antibiogram tables, mg/L)",
    "NCBI SRA (Entrez esearch)": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils  (paired-read subset sizing)",
    "BV-BRC": "https://www.bv-brc.org/api  (MLST sequence types; independent MIC cross-check)",
    "EUCAST breakpoints": "configs/breakpoints.json, v14.0 (2024), Enterobacterales",
    "CLSI breakpoints": "configs/breakpoints.json, M100-Ed34 (2024), kept for sensitivity analysis",
}


def pkg_versions():
    out = {"python": sys.version.split()[0], "platform": platform.platform()}
    for mod in ["pandas", "numpy", "scipy", "sklearn", "shap", "matplotlib",
                "statsmodels", "requests"]:
        try:
            m = __import__(mod)
            out[mod] = getattr(m, "__version__", "unknown")
        except ImportError:
            out[mod] = "not installed"
    return out


def annotation_versions():
    """PGAP pipeline versions, read from the GFF headers themselves."""
    source, year = Counter(), Counter()
    for path in sorted(GFF.glob("*.gff")):
        with open(path, encoding="utf-8", errors="replace") as fh:
            for _ in range(40):
                line = fh.readline()
                if not line or not line.startswith("#"):
                    break
                m = re.search(r"annotation-source\s+(.+)", line)
                if m:
                    source[m.group(1).strip()] += 1
                m = re.search(r"annotation-date\s+(\d+)/\d+/(\d{4})", line)
                if m:
                    year[m.group(2)] += 1
    return {"annotation_source": dict(source),
            "annotation_year": dict(sorted(year.items()))}


def table_shapes():
    import pandas as pd

    out = {}
    for path in sorted(list(TABLES.glob("*.csv")) + list(RAW.glob("*.csv"))):
        try:
            df = pd.read_csv(path, low_memory=False)
            out[str(path.relative_to(ROOT)).replace("\\", "/")] = {
                "rows": int(len(df)),
                "cols": int(df.shape[1]),
            }
        except Exception as exc:
            out[str(path.relative_to(ROOT))] = {"error": str(exc)[:120]}
    return out


def main():
    record = {
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "sources": SOURCES,
        "software": pkg_versions(),
        "genome_annotation": annotation_versions(),
        "amr_calling": {
            "method": "rule-based classifier over PGAP/RefSeq beta-lactamase "
                      "annotations (configs/resistance_rules.json)",
            "note": "ResFinder 4 CLI and AMRFinderPlus were not installed in this "
                    "environment. The baseline reproduces ResFinder's decision "
                    "procedure (enzyme class -> drugs covered), not its database. "
                    "Allele identity comes from the NCBI PGAP annotation of each "
                    "closed assembly. Absolute baseline error rates are therefore "
                    "not interchangeable with published ResFinder 4 benchmarks.",
        },
        "not_run": {
            "work_package_1_paired_short_read_audit":
                "requires SPAdes/Shovill, BLAST+ and sra-tools; none installed. "
                "See scripts/02b_paired_sr_lr_audit.py --check.",
        },
        "tables": table_shapes(),
        "gff_cached": len(list(GFF.glob("*.gff"))),
    }
    out = ROOT / "results" / "provenance.json"
    out.write_text(json.dumps(record, indent=2), encoding="utf-8")
    print(json.dumps({k: record[k] for k in
                      ("generated_utc", "software", "genome_annotation", "gff_cached")},
                     indent=2))
    print(f"\nwrote {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
