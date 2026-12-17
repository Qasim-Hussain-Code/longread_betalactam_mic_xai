"""Homology-based porin assignment, with sequences injected rather than fetched.

No network: fetch_references and fetch_proteins are the only parts that talk to
NCBI, and they are not exercised here. What is tested is the decision logic that
turns alignments into intact / truncated / absent.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from longread_betalactam_mic_xai import genome_features as gf  # noqa: E402
from longread_betalactam_mic_xai import porin_homology as ph  # noqa: E402

# two deliberately different 200-mers standing in for the two porins
REF_A = ("MKVKVLSLLVPALLVAGAANAAEIYNKDGNKLDLYGKVDGLHYFSDNKDVDGDQTYMRLGF" * 4)[:200]
REF_B = ("MKRNILAVIVPALLVAGTANAAEVYNKDGNKLDLYGKIDGLHYFSQNKGVDGDQTYMRIGI" * 4)[:200]

REFS = {"ompK35": REF_A, "ompK36": REF_B}


def feat(product="porin", protein_id="P1", note="", pseudo=False, gene=""):
    return {
        "seqid": "chr", "type": "CDS", "start": 1, "end": 600, "strand": "+",
        "gene": gene, "product": product, "note": note, "go": "",
        "pseudo": pseudo, "attrs": {"protein_id": protein_id},
        "protein_id": protein_id,
    }


def test_candidates_need_a_porin_like_name():
    feats = [
        {**feat(product="porin"), "attrs": {"protein_id": "P1"}},
        {**feat(product="DNA gyrase subunit B"), "attrs": {"protein_id": "P2"}},
        {**feat(product="outer membrane protein X"), "attrs": {"protein_id": "P3"}},
    ]
    got = {c["protein_id"] for c in ph.candidates(feats)}
    assert got == {"P1", "P3"}


def test_exact_match_is_called_intact():
    cands = [feat(protein_id="P1")]
    calls, ev = ph.assign(cands, {"P1": REF_B}, REFS, "Klebsiella pneumoniae", gf.is_broken)
    assert calls["ompK36"] == "intact"
    assert calls["ompK35"] == "absent"
    hit = next(e for e in ev if e["porin"] == "ompK36")
    assert hit["identity"] > 0.99


def test_a_paralogue_below_the_floor_is_not_claimed():
    # REF_A against the ompK36 slot sits well under 0.90
    cands = [feat(protein_id="P1")]
    calls, _ = ph.assign(cands, {"P1": REF_A}, REFS, "Klebsiella pneumoniae", gf.is_broken)
    assert calls["ompK36"] == "absent"
    assert calls["ompK35"] == "intact"


def test_short_protein_is_truncated_even_when_it_matches():
    cands = [feat(protein_id="P1")]
    short = REF_B[: int(0.6 * len(REF_B))]
    calls, ev = ph.assign(cands, {"P1": short}, REFS, "Klebsiella pneumoniae", gf.is_broken)
    assert calls["ompK36"] == "truncated"
    assert "shorter" in next(e for e in ev if e["porin"] == "ompK36")["reason"]


def test_annotation_note_marks_truncation_even_at_full_length():
    cands = [feat(protein_id="P1", note="frameshifted")]
    calls, ev = ph.assign(cands, {"P1": REF_B}, REFS, "Klebsiella pneumoniae", gf.is_broken)
    assert calls["ompK36"] == "truncated"
    assert "broken ORF" in next(e for e in ev if e["porin"] == "ompK36")["reason"]


def test_missing_sequence_cannot_be_called_present():
    # a pseudogene has no translation, so no protein comes back for it
    cands = [feat(protein_id="P1")]
    calls, _ = ph.assign(cands, {}, REFS, "Klebsiella pneumoniae", gf.is_broken)
    assert calls == {"ompK35": "absent", "ompK36": "absent"}


def test_species_decides_which_porins_are_looked_for():
    cands = [feat(protein_id="P1")]
    calls, _ = ph.assign(cands, {"P1": REF_B}, REFS, "Escherichia coli", gf.is_broken)
    assert set(calls) == {"ompF", "ompC"}


def test_best_of_several_copies_wins():
    cands = [feat(protein_id="P1"), feat(protein_id="P2")]
    seqs = {"P1": REF_A, "P2": REF_B}
    calls, ev = ph.assign(cands, seqs, REFS, "Klebsiella pneumoniae", gf.is_broken)
    assert calls["ompK36"] == "intact"
    assert next(e for e in ev if e["porin"] == "ompK36")["protein_id"] == "P2"
