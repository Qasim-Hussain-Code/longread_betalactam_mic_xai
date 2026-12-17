# find the porins by protein identity
# most Klebsiella files just say "porin"
import re
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

REFERENCE_QUERIES = {
    "ompK35": 'ompK35[Gene] AND "Klebsiella pneumoniae"[Organism] AND refseq[filter]',
    "ompK36": 'ompK36[Gene] AND "Klebsiella pneumoniae"[Organism] AND refseq[filter]',
    "ompF": 'ompF[Gene] AND "Escherichia coli"[Organism] AND refseq[filter]',
    "ompC": 'ompC[Gene] AND "Escherichia coli"[Organism] AND refseq[filter]',
}

SPECIES_PORINS = {
    "Klebsiella pneumoniae": ["ompK35", "ompK36"],
    "Escherichia coli": ["ompF", "ompC"],
}

# only align things that look like porins
CANDIDATE_RE = re.compile(r"\bporin\b|^omp[A-Z0-9]|outer membrane protein", re.I)

# real OmpK36 hits 0.997, OmpK35 0.62
# paralogues stop at 0.79, cut at 0.90
MIN_IDENTITY = 0.90
MIN_LENGTH_FRACTION = 0.90   # below this the protein is treated as truncated


def _req(method, url, tries=5, **kw):
    last = None
    for attempt in range(tries):
        r = requests.request(method, url, timeout=300, **kw)
        if r.status_code == 200:
            return r
        last = r.status_code
        time.sleep(4 * (attempt + 1))
    raise RuntimeError(f"{url} failed after {tries} tries (last {last})")


def _parse_fasta(text):
    out, name, seq = {}, None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if name:
                out[name] = "".join(seq)
            name = line[1:].split()[0]
            seq = []
        elif line.strip():
            seq.append(line.strip())
    if name:
        out[name] = "".join(seq)
    return out


def fetch_references(cache_dir=None):
    # reference porins, cached after the first call
    cache = Path(cache_dir) / "porin_references.fasta" if cache_dir else None
    if cache and cache.exists():
        return _parse_fasta(cache.read_text(encoding="utf-8"))

    refs = {}
    for porin, term in REFERENCE_QUERIES.items():
        r = _req("GET", f"{EUTILS}/esearch.fcgi",
                 params={"db": "protein", "term": term, "retmax": "40"})
        ids = [e.text for e in ET.fromstring(r.content).findall(".//Id")]
        if not ids:
            continue
        f = _req("GET", f"{EUTILS}/efetch.fcgi",
                 params={"db": "protein", "id": ",".join(ids), "rettype": "fasta",
                         "retmode": "text"})
        seqs = [s for s in _parse_fasta(f.text).values() if s]
        if seqs:
            # the first hit is often a partial
            # take the usual length instead
            lengths = [len(s) for s in seqs]
            modal = max(set(lengths), key=lengths.count)
            refs[porin] = max((s for s in seqs if len(s) == modal), key=len)
        time.sleep(0.4)

    if cache and refs:
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(
            "\n".join(f">{k}\n{v}" for k, v in refs.items()), encoding="utf-8"
        )
    return refs


def fetch_proteins(accessions, batch=150, pause=0.4):
    # sequences for a list of accessions
    out = {}
    accs = [a for a in accessions if a]
    for i in range(0, len(accs), batch):
        chunk = accs[i : i + batch]
        r = _req("POST", f"{EUTILS}/efetch.fcgi",
                 data={"db": "protein", "id": ",".join(chunk),
                       "rettype": "fasta", "retmode": "text"})
        out.update(_parse_fasta(r.text))
        time.sleep(pause)
    return out


def candidates(feats):
    # porin-like CDS that have a protein id
    out = []
    for f in feats:
        if f["type"] not in {"CDS", "pseudogene"}:
            continue
        text = f"{f['gene']} {f['product']}"
        if not CANDIDATE_RE.search(text):
            continue
        acc = f["attrs"].get("protein_id") or f["attrs"].get("Name") or ""
        out.append({**f, "protein_id": acc})
    return out


def _aligner():
    from Bio import Align

    a = Align.PairwiseAligner()
    a.mode = "global"
    a.open_gap_score = -10
    a.extend_gap_score = -0.5
    a.substitution_matrix = __import__(
        "Bio.Align.substitution_matrices", fromlist=["load"]
    ).load("BLOSUM62")
    return a


def identity(aligner, a, b):
    # matched fraction of the shorter protein
    if not a or not b:
        return 0.0
    try:
        aln = aligner.align(a, b)[0]
    except Exception:
        return 0.0
    matches = sum(
        1
        for x, y in zip(aln[0], aln[1])
        if x == y and x != "-"
    )
    return matches / min(len(a), len(b))


def assign(cands, seqs, refs, species, is_broken):
    # best match per porin
    # with the evidence behind it
    wanted = SPECIES_PORINS.get(species, [])
    aligner = _aligner()
    result, evidence = {}, []

    scored = []
    for c in cands:
        seq = seqs.get(c["protein_id"], "")
        if not seq:
            continue
        for porin in wanted:
            ref = refs.get(porin)
            if not ref:
                continue
            ident = identity(aligner, seq, ref)
            if ident >= MIN_IDENTITY:
                scored.append((porin, ident, c, seq, ref))

    for porin in wanted:
        hits = sorted([s for s in scored if s[0] == porin], key=lambda s: -s[1])
        if not hits:
            result[porin] = "absent"
            evidence.append({"porin": porin, "call": "absent", "identity": None,
                             "protein_id": "", "length": None, "ref_length":
                             len(refs.get(porin, "")) or None, "reason":
                             "no full-length porin protein in the annotation"})
            continue
        _, ident, feat, seq, ref = hits[0]
        short = len(seq) < MIN_LENGTH_FRACTION * len(ref)
        broken = is_broken(feat)
        call = "truncated" if (short or broken) else "intact"
        result[porin] = call
        evidence.append({
            "porin": porin, "call": call, "identity": round(ident, 3),
            "protein_id": feat["protein_id"], "length": len(seq),
            "ref_length": len(ref),
            "reason": ("annotation flags a broken ORF" if broken else
                       "protein shorter than reference" if short else "full length"),
        })
    return result, evidence
