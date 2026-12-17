"""Builds the cohort: closed assemblies that also carry a quantitative MIC panel.

Three real queries, intersected:
  1. NCBI Datasets  -> every complete-genome assembly for E. coli and K. pneumoniae
  2. Entrez         -> every BioSample carrying an antibiogram table
  3. Entrez efetch  -> the antibiogram itself, for the overlap only

Step 3 is the expensive one, so the intersection is taken first. Nothing is
simulated; isolates without a usable MIC are dropped and counted.
"""
import csv
import json
import sys
import time
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from longread_betalactam_mic_xai import biosample_ast as ba  # noqa: E402
from longread_betalactam_mic_xai import data_io  # noqa: E402

RAW = ROOT / "data" / "raw"
TABLES = ROOT / "results" / "tables"

DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

SPECIES = {562: "Escherichia coli", 573: "Klebsiella pneumoniae"}

# the six target agents, as BioSample spells them
TARGETS = {
    "piperacillin-tazobactam": "TZP",
    "amoxicillin-clavulanic acid": "AMC",
    "cefepime": "FEP",
    "ceftazidime": "CAZ",
    "ertapenem": "ETP",
    "meropenem": "MEM",
}


def _request(method, url, tries=5, **kw):
    """eutils answers 502/429 under load often enough that one try is not enough."""
    last = None
    for attempt in range(tries):
        r = requests.request(method, url, timeout=300, **kw)
        if r.status_code == 200:
            return r
        last = r.status_code
        time.sleep(4 * (attempt + 1))
    raise RuntimeError(f"{method} {url.rsplit('/', 1)[-1]} failed after {tries} tries (last {last})")


def complete_assemblies(taxon):
    """Every complete-genome assembly for a taxon, with its BioSample."""
    out = {}
    token = None
    while True:
        params = {
            "filters.assembly_level": "complete_genome",
            "page_size": "1000",
        }
        if token:
            params["page_token"] = token
        r = requests.get(
            f"{DATASETS}/genome/taxon/{taxon}/dataset_report", params=params, timeout=600
        )
        r.raise_for_status()
        d = r.json()
        for rep in d.get("reports", []):
            ai = rep.get("assembly_info", {})
            bs = (ai.get("biosample") or {}).get("accession")
            if not bs:
                continue
            stats = rep.get("assembly_stats", {})
            out[bs] = {
                "assembly": rep.get("accession"),
                "refseq": rep.get("paired_accession"),
                "biosample": bs,
                "taxon": taxon,
                "organism": rep.get("organism", {}).get("organism_name"),
                "strain": (rep.get("organism", {}).get("infraspecific_names") or {}).get("strain"),
                "level": ai.get("assembly_level"),
                "seq_tech": ai.get("sequencing_tech"),
                "assembly_method": ai.get("assembly_method"),
                "bioproject": ai.get("bioproject_accession"),
                "release_date": ai.get("release_date"),
                "n_contigs": stats.get("number_of_contigs"),
                "n_chromosomes": stats.get("total_number_of_chromosomes"),
                "total_length": stats.get("total_sequence_length"),
            }
        token = d.get("next_page_token")
        if not token:
            break
    return out


def biosamples_with_antibiogram(organism):
    """Accessions of BioSamples that carry an antibiogram table."""
    r = _request(
        "GET",
        f"{EUTILS}/esearch.fcgi",
        params={
            "db": "biosample",
            "term": f'"{organism}"[Organism] AND antibiogram[filter]',
            "retmax": "100000",
            "usehistory": "y",
        },
    )
    root = ET.fromstring(r.content)
    uids = [e.text for e in root.findall(".//Id")]
    accs = set()
    for i in range(0, len(uids), 500):
        chunk = uids[i : i + 500]
        s = _request(
            "POST",
            f"{EUTILS}/esummary.fcgi",
            data={"db": "biosample", "id": ",".join(chunk), "retmode": "xml"},
        )
        for doc in ET.fromstring(s.content).iter("DocumentSummary"):
            acc = doc.findtext("Accession")
            if acc:
                accs.add(acc)
        time.sleep(0.35)
    return accs


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)

    inv_path = RAW / "complete_assembly_inventory.csv"
    cached = {}
    if inv_path.exists():
        prev = pd.read_csv(inv_path, low_memory=False)
        cached = {r["biosample"]: dict(r) for _, r in prev.iterrows()}
        print(f"reusing cached assembly inventory: {len(cached)} entries")

    raw_path = RAW / "antibiograms_raw.csv"
    asm = dict(cached)
    grams = {}

    if raw_path.exists():
        # the antibiograms are already on disk from an earlier run; re-reading
        # them keeps breakpoint changes cheap to re-apply
        prev = pd.read_csv(raw_path, low_memory=False)
        for bs, g in prev.groupby("biosample"):
            grams[bs] = g.drop(columns=["biosample"]).to_dict("records")
        print(f"reusing cached antibiograms: {len(grams)} isolates, {len(prev)} rows")
    else:
        ab_accs = {}
        for taxon, organism in SPECIES.items():
            print(f"\n[{organism}]")
            a = {k: v for k, v in cached.items() if v.get("taxon") == taxon}
            if not a:
                a = complete_assemblies(taxon)
                asm.update(a)
            print(f"  complete-genome assemblies      : {len(a)}")
            s = biosamples_with_antibiogram(organism)
            print(f"  BioSamples with an antibiogram  : {len(s)}")
            ab_accs[taxon] = s
            print(f"  closed genome AND antibiogram   : {len(set(a) & s)}")

        overlap = sorted(set(asm) & set().union(*ab_accs.values()))
        print(f"\ntotal closed genomes with an antibiogram: {len(overlap)}")
        print("fetching antibiogram tables for the overlap ...")
        grams = ba.fetch_antibiograms(overlap, batch=80)
        print(f"  antibiograms returned: {len(grams)}")

        raw_rows = []
        for bs, table in grams.items():
            for rec in table:
                raw_rows.append({"biosample": bs, **rec})
        pd.DataFrame(raw_rows).to_csv(raw_path, index=False)
    bp = data_io.load_breakpoints("EUCAST")
    rows = []
    drops = Counter()
    drop_detail = Counter()
    for bs, table in grams.items():
        meta = asm[bs]
        for rec in table:
            drug = data_io.normalize_drug(rec.get("antibiotic"))
            if drug not in TARGETS:
                continue
            method = (rec.get("method") or "").strip().upper()
            if "MIC" not in method:
                drops["not_an_MIC_method"] += 1
                drop_detail[f"{TARGETS[drug]}:not_MIC"] += 1
                continue
            unit = (rec.get("unit") or "").strip().lower()
            if unit and unit not in {"mg/l", "ug/ml", "µg/ml", "mcg/ml"}:
                drops["unexpected_unit"] += 1
                continue
            mic, censor = data_io.parse_mic(rec.get("value"), rec.get("sign"))
            if mic is None:
                drops["unparseable_value"] += 1
                drop_detail[f"{TARGETS[drug]}:unparseable"] += 1
                continue
            sir = data_io.call_sir(mic, censor, drug, bp)
            if sir is None:
                drops["censored_beyond_use"] += 1
                drop_detail[f"{TARGETS[drug]}:censored({censor})"] += 1
                continue
            rows.append(
                {
                    **meta,
                    "species": SPECIES[meta["taxon"]],
                    "drug": drug,
                    "drug_code": TARGETS[drug],
                    "mic": mic,
                    "censor": censor,
                    "log2_mic": data_io.log2_mic(mic),
                    "sir": sir,
                    "label": data_io.binary_label(sir),
                    "reported_phenotype": rec.get("phenotype", ""),
                    "standard": rec.get("standard", ""),
                    "method": method,
                }
            )

    df = pd.DataFrame(rows)
    df.to_csv(RAW / "cohort_mic_long.csv", index=False)
    pd.DataFrame(asm.values()).to_csv(RAW / "complete_assembly_inventory.csv", index=False)

    print(f"\n  usable isolate-drug measurements: {len(df)}")
    print(f"  dropped: {dict(drops)}")
    print(f"  dropped by drug: {dict(sorted(drop_detail.items()))}")
    if df.empty:
        print("  nothing usable; stopping here")
        return df

    print(f"  unique isolates: {df.biosample.nunique()}")
    summary = (
        df.drop_duplicates(["biosample", "drug"])
        .groupby(["species", "drug_code"])
        .agg(
            n=("biosample", "nunique"),
            n_S=("sir", lambda s: (s == "S").sum()),
            n_I=("sir", lambda s: (s == "I").sum()),
            n_R=("sir", lambda s: (s == "R").sum()),
            n_censored=("censor", lambda s: (s != "").sum()),
        )
        .reset_index()
    )
    summary["pct_nonsusceptible"] = (
        100 * (summary.n_I + summary.n_R) / summary.n
    ).round(1)
    summary.to_csv(TABLES / "cohort_summary.csv", index=False)
    print()
    print(summary.to_string(index=False))
    return df


if __name__ == "__main__":
    main()
