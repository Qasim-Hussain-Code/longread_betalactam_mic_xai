"""How many cohort isolates also have public Illumina reads?

This sizes the paired short-read / long-read audit (work package 1) without
running it: the audit needs an assembler, but counting which isolates could
feed it needs only the SRA index.
"""
import sys
import time
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
TABLES = ROOT / "results" / "tables"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def _req(method, url, tries=5, **kw):
    last = None
    for attempt in range(tries):
        r = requests.request(method, url, timeout=300, **kw)
        if r.status_code == 200:
            return r
        last = r.status_code
        time.sleep(4 * (attempt + 1))
    raise RuntimeError(f"{url} failed after {tries} tries (last {last})")


def _item(doc, name):
    for it in doc.findall("Item"):
        if it.get("Name") == name:
            return it.text or ""
    return ""


def runs_for(accessions):
    """-> {biosample: [ {run, platform, layout}, ... ]}

    One query per isolate. Batching several BioSamples into one esearch is
    faster but the summaries come back without a BioSample field, so there is
    no way to tell whose runs are whose; the per-isolate loop keeps the mapping
    exact.
    """
    out = defaultdict(list)
    for n, acc in enumerate(accessions, 1):
        r = _req("GET", f"{EUTILS}/esearch.fcgi",
                 params={"db": "sra", "term": f"{acc}[BioSample]", "retmax": "200"})
        uids = [e.text for e in ET.fromstring(r.content).findall(".//Id")]
        if uids:
            s = _req("POST", f"{EUTILS}/esummary.fcgi",
                     data={"db": "sra", "id": ",".join(uids), "retmode": "xml"})
            for doc in ET.fromstring(s.content).iter("DocSum"):
                # both fields are xml escaped inside the summary
                try:
                    e = ET.fromstring(f"<root>{_item(doc, 'ExpXml')}</root>")
                except ET.ParseError:
                    continue
                plat_el = next(iter(e.iter("Platform")), None)
                platform = ""
                if plat_el is not None:
                    platform = plat_el.get("instrument_model") or (plat_el.text or "")
                lib = next(iter(e.iter("LIBRARY_LAYOUT")), None)
                layout = list(lib)[0].tag if lib is not None and len(lib) else ""
                try:
                    rr = ET.fromstring(f"<root>{_item(doc, 'Runs')}</root>")
                    run_accs = [x.get("acc") for x in rr.iter("Run")]
                except ET.ParseError:
                    run_accs = []
                for run in run_accs:
                    out[acc].append({"run": run, "platform": platform,
                                     "layout": layout})
        if n % 40 == 0:
            print(f"  queried {n}/{len(accessions)} isolates")
        time.sleep(0.34)
    return out


def main():
    cohort = pd.read_csv(RAW / "cohort_mic_long.csv", low_memory=False)
    accs = sorted(cohort.biosample.unique())
    print(f"cohort isolates: {len(accs)}")

    found = runs_for(accs)
    print(f"isolates with any SRA run: {len(found)}")

    rows = []
    for bs, runs in found.items():
        illumina = [r for r in runs if "illumina" in r["platform"].lower()
                    or "nextseq" in r["platform"].lower()
                    or "miseq" in r["platform"].lower()
                    or "hiseq" in r["platform"].lower()
                    or "novaseq" in r["platform"].lower()]
        longread = [r for r in runs if any(
            k in r["platform"].lower()
            for k in ("minion", "promethion", "gridion", "nanopore", "pacbio",
                      "sequel", "revio", "rs ii"))]
        rows.append({
            "biosample": bs,
            "n_runs": len(runs),
            "n_illumina_runs": len(illumina),
            "n_longread_runs": len(longread),
            "illumina_runs": ";".join(r["run"] for r in illumina),
            "longread_runs": ";".join(r["run"] for r in longread),
            "platforms": ";".join(sorted({r["platform"] for r in runs if r["platform"]})),
        })
    df = pd.DataFrame(rows, columns=["biosample", "n_runs", "n_illumina_runs",
                                     "n_longread_runs", "illumina_runs",
                                     "longread_runs", "platforms"])
    df = cohort.drop_duplicates("biosample")[["biosample", "species"]].merge(
        df, on="biosample", how="left"
    )
    df[["n_runs", "n_illumina_runs", "n_longread_runs"]] = df[
        ["n_runs", "n_illumina_runs", "n_longread_runs"]
    ].fillna(0).astype(int)
    df.to_csv(TABLES / "paired_read_subset.csv", index=False)

    both = df[(df.n_illumina_runs > 0) & (df.n_longread_runs > 0)]
    print(f"\n  with Illumina reads            : {(df.n_illumina_runs > 0).sum()}")
    print(f"  with long reads                : {(df.n_longread_runs > 0).sum()}")
    print(f"  with BOTH (audit-ready subset) : {len(both)}")
    print(f"  by species:\n{both.species.value_counts().to_string()}")
    return df


if __name__ == "__main__":
    main()
