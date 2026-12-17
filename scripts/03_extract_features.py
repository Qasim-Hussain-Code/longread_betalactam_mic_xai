"""Work Package 2: the interpretable mechanism matrix, one row per isolate.

Reads each isolate's PGAP annotation and records, for every beta-lactamase it
carries: which family, how many copies, which replicon, whether the ORF is
intact, and how far upstream the nearest IS sits. Then the porin state, and a
housekeeping copy count that acts as a negative control. No k-mers, nothing
opaque: every column names a mechanism.
"""
import json
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from longread_betalactam_mic_xai import genome_features as gf  # noqa: E402
from longread_betalactam_mic_xai import porin_homology as ph  # noqa: E402
from longread_betalactam_mic_xai import rule_baseline as rb  # noqa: E402

RAW = ROOT / "data" / "raw"
CACHE = ROOT / "data" / "gff"
TABLES = ROOT / "results" / "tables"

FAMILIES = ["TEM", "SHV", "OXA", "CTX-M", "CMY", "DHA", "KPC", "NDM", "VIM", "IMP"]
CLASSES = ["narrow_spectrum", "inhibitor_resistant", "esbl", "plasmid_ampc",
           "carbapenemase", "oxa48_like"]

# negative control: single-copy housekeeping genes. If the pipeline is sound
# these counts carry no resistance signal, and SHAP should ignore them.
HOUSEKEEPING = {"rpoB": r"\brpoB\b", "gyrB": r"\bgyrB\b", "recA": r"\brecA\b"}

PORIN_CODE = {"intact": 0, "truncated": 1, "absent": 2}

ALLELE_RE = re.compile(
    r"\b(TEM|SHV|OXA|CTX-M|CMY|DHA|KPC|NDM|VIM|IMP|GES|ACT|MIR|FOX|SCO|LEN|OKP)-\d+[a-z]?\b",
    re.I,
)


def cached_gff(accession):
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / f"{accession}.gff"
    if path.exists() and path.stat().st_size > 0:
        return path.read_text(encoding="utf-8", errors="replace")
    text = gf.fetch_gff(accession)
    if text:
        path.write_text(text, encoding="utf-8")
    return text


HEADER_RE = {
    "annotation_source": re.compile(r"annotation-source\s+(.+)"),
    "annotation_date": re.compile(r"annotation-date\s+(\S+)"),
}


def header_fields(text):
    """Annotation provenance from the GFF header.

    Worth carrying: the broken-ORF notes this pipeline relies on for porin and
    bla truncation calls come from the annotation, and older annotation runs
    flag them less consistently.
    """
    out = {"annotation_source": "", "annotation_date": ""}
    for line in text.split("\n", 40)[:40]:
        if not line.startswith("#"):
            break
        for key, rx in HEADER_RE.items():
            m = rx.search(line)
            if m:
                out[key] = m.group(1).strip()
    return out


def allele_names(feat):
    """Pull allele designations out of the PGAP product string."""
    text = f"{feat['gene']} {feat['product']}"
    return [m.group(0).upper() for m in ALLELE_RE.finditer(text)]


def porin_calls(feats, species, refs):
    """Porin state, from the gene name where PGAP gives one and homology otherwise.

    Most K. pneumoniae assemblies label OmpK35 and OmpK36 as a bare "porin", so
    the name alone would mark them absent in almost every Klebsiella isolate.
    """
    by_name = gf.porin_status(feats, species)
    calls, methods, evidence = {}, {}, []
    need = [p for p, state in by_name.items() if state == "absent"]

    homology = {}
    if need and refs:
        cands = ph.candidates(feats)
        accs = [c["protein_id"] for c in cands if c["protein_id"]]
        seqs = ph.fetch_proteins(accs) if accs else {}
        homology, evidence = ph.assign(cands, seqs, refs, species, gf.is_broken)

    for porin, state in by_name.items():
        if state != "absent":
            calls[porin], methods[porin] = state, "gene_name"
        else:
            calls[porin] = homology.get(porin, "absent")
            methods[porin] = "homology" if porin in homology else "gene_name"
    return calls, methods, evidence


def features_for(accession, species, refs=None):
    text = cached_gff(accession)
    if not text:
        return None
    feats = gf.parse_gff(text)
    if not feats:
        return None
    seqs = gf.sequence_report(accession)

    blas = gf.find_betalactamases(feats)
    iss = gf.find_is_elements(feats)

    row = {"assembly": accession, "species": species, "n_features": len(feats),
           **header_fields(text)}

    # --- replicon architecture -------------------------------------------
    # seqs holds each replicon under both its GenBank and RefSeq accession, so
    # the lookup works whichever the GFF uses; count by object identity to
    # avoid seeing every replicon twice
    plasmids = {k for k, v in seqs.items() if v["kind"] == "plasmid"}
    unique = {id(v): v for v in seqs.values()}.values()
    row["n_plasmids"] = sum(1 for v in unique if v["kind"] == "plasmid")
    row["total_plasmid_bp"] = sum(
        int(v["length"] or 0) for v in unique if v["kind"] == "plasmid"
    )

    # --- per beta-lactamase ----------------------------------------------
    fam_copies = Counter()
    fam_plasmid = Counter()
    alleles = []
    classes = set()
    n_truncated = 0
    is_dists = []
    isecp1_upstream = 0
    detail = []

    for b in blas:
        names = allele_names(b) or [b["gene"] or b["product"]]
        alleles += names
        fam = None
        for nm in names:
            fam = gf.family_of(nm) or fam
        if fam is None and b["gene"]:
            fam = gf.family_of(b["gene"])
        if fam:
            fam_copies[fam] += 1
            if b["seqid"] in plasmids:
                fam_plasmid[fam] += 1
        for nm in names:
            cls = rb.classify_allele(nm)
            if cls:
                classes.add(cls)
        broken = gf.is_broken(b)
        n_truncated += int(broken)
        dist, is_name = gf.nearest_is_upstream(b, iss, window=500)
        if dist is not None:
            is_dists.append(dist)
            if re.search(r"ISEcp1|IS1380", is_name, re.I):
                isecp1_upstream += 1
        detail.append(
            {
                "assembly": accession,
                "allele": ";".join(names),
                "family": fam or "",
                "replicon": seqs.get(b["seqid"], {}).get("kind", "unknown"),
                "seqid": b["seqid"],
                "start": b["start"],
                "truncated": broken,
                "is_upstream_bp": dist,
                "is_name": is_name,
            }
        )

    row["n_bla_total"] = len(blas)
    row["n_bla_plasmid"] = sum(1 for b in blas if b["seqid"] in plasmids)
    row["n_bla_chromosome"] = len(blas) - row["n_bla_plasmid"]
    row["n_bla_truncated"] = n_truncated
    row["frac_bla_truncated"] = n_truncated / len(blas) if blas else 0.0
    row["max_family_copies"] = max(fam_copies.values()) if fam_copies else 0
    row["n_bla_with_is_upstream"] = len(is_dists)
    row["min_is_distance_bp"] = min(is_dists) if is_dists else None
    row["n_isecp1_upstream"] = isecp1_upstream
    row["n_is_elements_genome"] = len(iss)

    for fam in FAMILIES:
        row[f"copies_{fam}"] = fam_copies.get(fam, 0)
        row[f"plasmid_copies_{fam}"] = fam_plasmid.get(fam, 0)
    row["copies_ampC_chromosomal"] = fam_copies.get("ampC_chromosomal", 0)

    for cls in CLASSES:
        row[f"class_{cls}"] = int(cls in classes)

    # --- porins -----------------------------------------------------------
    porins, methods, porin_evidence = porin_calls(feats, species, refs)
    lost = 0
    for porin, state in porins.items():
        row[f"porin_{porin}"] = PORIN_CODE[state]
        row[f"porin_{porin}_call"] = state
        row[f"porin_{porin}_method"] = methods[porin]
        lost += int(state != "intact")
    row["n_porins_lost"] = lost
    for e in porin_evidence:
        detail.append({"assembly": accession, "allele": "", "family": "porin",
                       "replicon": "", "seqid": "", "start": None,
                       "truncated": e["call"] != "intact",
                       "is_upstream_bp": None,
                       "is_name": f"{e['porin']} id={e['identity']} {e['reason']}"})

    # --- negative control --------------------------------------------------
    for hk, pat in HOUSEKEEPING.items():
        hits = [
            f
            for f in feats
            if f["type"] == "CDS" and re.search(pat, f"{f['gene']} {f['product']}", re.I)
        ]
        row[f"control_copies_{hk}"] = len(gf._dedupe(hits))

    row["alleles"] = ";".join(sorted(set(alleles)))
    return row, detail


def main():
    cohort = pd.read_csv(RAW / "cohort_mic_long.csv", low_memory=False)
    isolates = cohort.drop_duplicates("biosample")[
        ["biosample", "assembly", "refseq", "species", "strain"]
    ]
    print(f"isolates to annotate: {len(isolates)}")

    refs = ph.fetch_references(cache_dir=str(RAW))
    print("porin reference lengths:", {k: len(v) for k, v in refs.items()})
    rows, details, failed = [], [], []
    for i, rec in enumerate(isolates.itertuples(index=False), 1):
        acc = rec.refseq if isinstance(rec.refseq, str) and rec.refseq else rec.assembly
        try:
            got = features_for(acc, rec.species, refs=refs)
        except Exception as exc:  # keep going, record what broke
            got = None
            print(f"  [{i}/{len(isolates)}] {acc} failed: {exc}")
        if not got:
            failed.append({"biosample": rec.biosample, "assembly": acc})
            continue
        row, detail = got
        row["biosample"] = rec.biosample
        rows.append(row)
        details += detail
        if i % 20 == 0:
            print(f"  [{i}/{len(isolates)}] annotated {len(rows)}")
        time.sleep(0.2)

    feats = pd.DataFrame(rows)
    feats.to_csv(RAW / "features_isolate.csv", index=False)
    pd.DataFrame(details).to_csv(TABLES / "betalactamase_inventory.csv", index=False)
    if failed:
        pd.DataFrame(failed).to_csv(RAW / "features_failed.csv", index=False)
    print(f"\nannotated {len(feats)} isolates, {len(failed)} failed")
    if not feats.empty:
        print(f"  carrying >=1 beta-lactamase : {(feats.n_bla_total > 0).sum()}")
        print(f"  with a plasmid copy         : {(feats.n_bla_plasmid > 0).sum()}")
        print(f"  with an IS within 500 bp    : {(feats.n_bla_with_is_upstream > 0).sum()}")
        print(f"  with a truncated bla        : {(feats.n_bla_truncated > 0).sum()}")
        print(f"  with >=1 porin not intact   : {(feats.n_porins_lost > 0).sum()}")
        meth = [c for c in feats.columns if c.endswith("_method")]
        for c in meth:
            print(f"  {c:28s}: {feats[c].value_counts().to_dict()}")
    return feats


if __name__ == "__main__":
    main()
