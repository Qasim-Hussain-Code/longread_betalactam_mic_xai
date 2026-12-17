"""Pulls PGAP annotation for a closed assembly and turns it into mechanism features.

Everything here comes from the NCBI Datasets GFF3 plus the assembly report, so
no local aligner is needed. What the GFF gives us, and why each matters:

  GO:0008800 on a CDS        -> it is a beta-lactamase, named or not
  one GFF seqid per replicon -> chromosome vs plasmid, and copy number per replicon
  Note=frameshifted/internal stop/incomplete -> truncated ORF, i.e. a silent gene
  transposase CDS coordinates -> distance from a bla gene to the nearest IS
"""
import io
import re
import time
import urllib.parse
import zipfile
from collections import defaultdict

import requests

DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha"

BETA_LACTAMASE_GO = "GO:0008800"

# families we score separately, matched against the AMRFinder allele or gene name
BLA_FAMILIES = {
    "TEM": r"^bla?TEM|^TEM-",
    "SHV": r"^bla?SHV|^SHV-",
    "OXA": r"^bla?OXA|^OXA-",
    "CTX-M": r"^bla?CTX-M|^CTX-M-",
    "CMY": r"^bla?CMY|^CMY-",
    "DHA": r"^bla?DHA|^DHA-",
    "KPC": r"^bla?KPC|^KPC-",
    "NDM": r"^bla?NDM|^NDM-",
    "VIM": r"^bla?VIM|^VIM-",
    "IMP": r"^bla?IMP|^IMP-",
    "ampC_chromosomal": r"^ampC$|^blaEC|^blaAmpC",
}

# enzyme classes, for the ResFinder-style baseline indicators
BLA_CLASS = {
    "narrow_spectrum": ["TEM-1", "TEM-2", "SHV-1", "SHV-11", "LEN", "OKP"],
    "inhibitor_resistant": ["TEM-30", "TEM-31", "TEM-32", "TEM-33", "TEM-34",
                            "TEM-35", "TEM-36", "TEM-39", "TEM-40", "OXA-1",
                            "OXA-9", "OXA-10"],
    "esbl": ["CTX-M", "SHV-2", "SHV-5", "SHV-12", "SHV-27", "TEM-52", "TEM-10",
             "VEB", "PER", "GES"],
    "plasmid_ampc": ["CMY", "DHA", "FOX", "ACT", "MIR", "MOX", "ACC"],
    "carbapenemase": ["KPC", "NDM", "VIM", "IMP", "OXA-48", "OXA-181",
                      "OXA-232", "OXA-244", "GES-5"],
}

PORINS = {
    "Escherichia coli": {"ompF": r"\bompF\b", "ompC": r"\bompC\b"},
    "Klebsiella pneumoniae": {"ompK35": r"\bompK35\b|\bompk35\b",
                              "ompK36": r"\bompK36\b|\bompk36\b"},
}

# PGAP writes these when an ORF is broken
BROKEN_NOTES = [
    "frameshifted",
    "internal stop",
    "incomplete",
    "partial",
    "missing n-terminus",
    "missing c-terminus",
]

IS_PATTERNS = r"transposase|insertion sequence|\bIS[0-9]{1,4}\b|\btnpA\b|\btnp\b"


def _get(url, params=None, tries=4, timeout=600):
    for attempt in range(tries):
        r = requests.get(url, params=params, timeout=timeout)
        if r.status_code == 200:
            return r
        if r.status_code in (404, 400):
            return None
        time.sleep(3 * (attempt + 1))
    return None


def assembly_report(accession):
    r = _get(f"{DATASETS}/genome/accession/{accession}/dataset_report", timeout=180)
    if r is None:
        return None
    reports = r.json().get("reports") or []
    return reports[0] if reports else None


def fetch_gff(accession):
    """Returns the genomic.gff text for an assembly, or None."""
    r = _get(
        f"{DATASETS}/genome/accession/{accession}/download",
        params={"include_annotation_type": "GENOME_GFF"},
    )
    if r is None or not r.content[:2] == b"PK":
        return None
    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
        gffs = [n for n in z.namelist() if n.endswith(".gff")]
        if not gffs:
            return None
        return z.read(gffs[0]).decode("utf-8", errors="replace")


def _attrs(field):
    out = {}
    for kv in field.split(";"):
        if "=" not in kv:
            continue
        k, v = kv.split("=", 1)
        out[k.strip()] = urllib.parse.unquote(v.strip())
    return out


def parse_gff(text):
    """-> list of CDS/pseudogene dicts with coordinates and decoded attributes."""
    feats = []
    for line in text.split("\n"):
        if not line or line.startswith("#"):
            continue
        f = line.rstrip("\r").split("\t")
        if len(f) != 9:
            continue
        if f[2] not in {"CDS", "gene", "pseudogene"}:
            continue
        a = _attrs(f[8])
        feats.append(
            {
                "seqid": f[0],
                "type": f[2],
                "start": int(f[3]),
                "end": int(f[4]),
                "strand": f[6],
                "gene": a.get("gene", ""),
                "product": a.get("product", ""),
                "note": a.get("Note", ""),
                "go": a.get("Ontology_term", ""),
                "pseudo": "pseudo" in a or f[2] == "pseudogene",
                "attrs": a,
            }
        )
    return feats


def sequence_report(accession):
    r = _get(f"{DATASETS}/genome/accession/{accession}/sequence_reports", timeout=180)
    if r is None:
        return {}
    out = {}
    for s in r.json().get("reports", []):
        role = (s.get("assigned_molecule_location_type") or "").lower()
        if "plasmid" in (s.get("chr_name") or "").lower() or role == "plasmid":
            kind = "plasmid"
        elif "chromosome" in role:
            kind = "chromosome"
        else:
            kind = role or "unplaced"
        entry = {
            "kind": kind,
            "length": s.get("length"),
            "name": s.get("chr_name"),
        }
        # a GenBank assembly's GFF names sequences CP024852.1 while a RefSeq one
        # says NZ_CP024852.1; key both so the replicon lookup works either way
        for key in (s.get("refseq_accession"), s.get("genbank_accession")):
            if key:
                out[key] = entry
    return out


def is_broken(feat):
    note = (feat["note"] or "").lower()
    if feat["pseudo"]:
        return True
    return any(b in note for b in BROKEN_NOTES)


# ampC's neighbours regulate it, they do not hydrolyse anything
NOT_ENZYMES = r"^amp[DEGR]$|regulat|sensor|permease|transcription"


def _dedupe(feats):
    # PGAP emits a pseudogene row and a CDS row for the same locus, so a broken
    # gene would otherwise be counted twice
    seen, out = set(), []
    for f in feats:
        key = (f["seqid"], f["start"], f["end"])
        if key in seen:
            continue
        seen.add(key)
        out.append(f)
    return out


def find_betalactamases(feats):
    """CDS that are beta-lactamases, by GO term first and name second."""
    out = []
    for f in feats:
        if f["type"] not in {"CDS", "pseudogene"}:
            continue
        name = f"{f['gene']} {f['product']}"
        if re.search(NOT_ENZYMES, f["gene"] or "", re.I):
            continue
        if re.search(NOT_ENZYMES, f["product"] or "", re.I):
            continue
        if BETA_LACTAMASE_GO in f["go"] or re.search(
            r"beta-lactamase|carbapenemase|cephalosporinase|penicillinase", name, re.I
        ):
            out.append(f)
    return _dedupe(out)


def find_is_elements(feats):
    out = []
    for f in feats:
        if f["type"] != "CDS":
            continue
        name = f"{f['gene']} {f['product']} {f['note']}"
        if re.search(IS_PATTERNS, name, re.I):
            out.append(f)
    return _dedupe(out)


def nearest_is_upstream(bla, is_feats, window=500):
    """bp from the start codon back to the closest IS on the same replicon.

    Upstream is defined by strand, so a + strand gene looks left and a - strand
    gene looks right. Returns (distance, gene_name) or (None, '').
    """
    best, best_name = None, ""
    for f in is_feats:
        if f["seqid"] != bla["seqid"]:
            continue
        if bla["strand"] == "-":
            dist = f["start"] - bla["end"]
        else:
            dist = bla["start"] - f["end"]
        if dist < 0:
            continue
        if best is None or dist < best:
            # keep gene and product together: the family name that matters
            # (ISEcp1, IS26) usually sits in the product, while gene is a bare
            # tnpA, so returning one or the other loses the identification
            best, best_name = dist, " ".join(
                p for p in (f["gene"], f["product"]) if p
            ) or "IS"
    if best is None or best > window:
        return None, ""
    return best, best_name


def porin_status(feats, species):
    """-> {porin: 'intact'|'truncated'|'absent'} using PGAP's own broken-ORF notes."""
    wanted = PORINS.get(species, {})
    out = {}
    for porin, pat in wanted.items():
        hits = [
            f
            for f in feats
            if re.search(pat, f"{f['gene']} {f['product']}", re.I)
        ]
        if not hits:
            out[porin] = "absent"
            continue
        # if any copy is intact, the isolate has a working porin
        out[porin] = "truncated" if all(is_broken(h) for h in hits) else "intact"
    return out


def family_of(name):
    for fam, pat in BLA_FAMILIES.items():
        if re.search(pat, name, re.I):
            return fam
    return None
