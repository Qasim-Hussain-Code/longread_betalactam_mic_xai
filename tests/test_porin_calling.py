"""Porin and beta-lactamase calling, against hand-written GFF fixtures.

The fixtures below are not data: they are the smallest GFF3 snippets that
exercise each branch, written in the exact format PGAP emits (including the
duplicated pseudogene/CDS pair and the percent-encoded Note field).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from longread_betalactam_mic_xai import genome_features as gf  # noqa: E402

HEADER = "##gff-version 3\n"


def line(seqid, ftype, start, end, strand, attrs):
    return f"{seqid}\tRefSeq\t{ftype}\t{start}\t{end}\t.\t{strand}\t0\t{attrs}\n"


def test_intact_porin_is_called_intact():
    gff = HEADER + line("chr", "CDS", 100, 1200, "+", "ID=c1;gene=ompK36;product=porin OmpK36")
    feats = gf.parse_gff(gff)
    assert gf.porin_status(feats, "Klebsiella pneumoniae")["ompK36"] == "intact"


def test_frameshifted_porin_is_called_truncated():
    gff = HEADER + (
        line("chr", "pseudogene", 100, 1100, "+", "ID=g1;gene=ompK36;pseudo=true")
        + line("chr", "CDS", 100, 1100, "+",
               "ID=c1;Parent=g1;gene=ompK36;product=porin OmpK36;Note=frameshifted;pseudo=true")
    )
    feats = gf.parse_gff(gff)
    assert gf.porin_status(feats, "Klebsiella pneumoniae")["ompK36"] == "truncated"


def test_internal_stop_is_truncated():
    gff = HEADER + line(
        "chr", "CDS", 100, 1100, "+",
        "ID=c1;gene=ompF;product=porin OmpF;Note=internal stop",
    )
    feats = gf.parse_gff(gff)
    assert gf.porin_status(feats, "Escherichia coli")["ompF"] == "truncated"


def test_missing_porin_is_called_absent():
    gff = HEADER + line("chr", "CDS", 100, 1100, "+", "ID=c1;gene=ompA;product=porin OmpA")
    status = gf.porin_status(gf.parse_gff(gff), "Klebsiella pneumoniae")
    assert status["ompK35"] == "absent"
    assert status["ompK36"] == "absent"


def test_one_intact_copy_outweighs_a_broken_one():
    # a genome carrying a broken copy and a working copy still has the porin
    gff = HEADER + (
        line("chr", "CDS", 100, 1100, "+", "ID=c1;gene=ompC;product=porin OmpC;Note=frameshifted")
        + line("chr", "CDS", 5000, 6100, "+", "ID=c2;gene=ompC;product=porin OmpC")
    )
    assert gf.porin_status(gf.parse_gff(gff), "Escherichia coli")["ompC"] == "intact"


def test_species_specific_porins_only():
    gff = HEADER + line("chr", "CDS", 1, 100, "+", "ID=c1;gene=ompK36;product=porin OmpK36")
    assert set(gf.porin_status(gf.parse_gff(gff), "Escherichia coli")) == {"ompF", "ompC"}


def test_betalactamase_found_by_go_term_without_a_gene_name():
    gff = HEADER + line(
        "chr", "CDS", 100, 1000, "+",
        "ID=c1;product=hypothetical protein;Ontology_term=GO:0008800",
    )
    assert len(gf.find_betalactamases(gf.parse_gff(gff))) == 1


def test_ampc_regulators_are_not_counted_as_enzymes():
    gff = HEADER + (
        line("chr", "CDS", 100, 1000, "+", "ID=c1;gene=ampC;product=beta-lactamase AmpC")
        + line("chr", "CDS", 1100, 2000, "+", "ID=c2;gene=ampE;product=beta-lactamase regulator AmpE")
    )
    found = gf.find_betalactamases(gf.parse_gff(gff))
    assert [f["gene"] for f in found] == ["ampC"]


def test_duplicate_pseudogene_and_cds_count_once():
    gff = HEADER + (
        line("chr", "pseudogene", 100, 1000, "+", "ID=g1;gene=blaTEM;pseudo=true")
        + line("chr", "CDS", 100, 1000, "+",
               "ID=c1;gene=blaTEM;product=beta-lactamase TEM-1;Note=frameshifted;pseudo=true")
    )
    assert len(gf.find_betalactamases(gf.parse_gff(gff))) == 1


def test_two_copies_at_different_loci_count_twice():
    gff = HEADER + (
        line("p1", "CDS", 100, 1000, "+", "ID=c1;product=beta-lactamase TEM-1")
        + line("p2", "CDS", 100, 1000, "+", "ID=c2;product=beta-lactamase TEM-1")
    )
    assert len(gf.find_betalactamases(gf.parse_gff(gff))) == 2


def test_upstream_is_distance_respects_strand():
    # forward-strand bla: the IS must sit to its left to be upstream
    gff = HEADER + (
        line("chr", "CDS", 2000, 3000, "+", "ID=b1;product=beta-lactamase CTX-M-15")
        + line("chr", "CDS", 1500, 1800, "+", "ID=i1;gene=tnpA;product=ISEcp1 family transposase")
    )
    feats = gf.parse_gff(gff)
    bla = gf.find_betalactamases(feats)[0]
    dist, name = gf.nearest_is_upstream(bla, gf.find_is_elements(feats))
    assert dist == 200
    assert "ISEcp1" in name


def test_is_downstream_is_not_counted_as_upstream():
    gff = HEADER + (
        line("chr", "CDS", 2000, 3000, "+", "ID=b1;product=beta-lactamase CTX-M-15")
        + line("chr", "CDS", 3200, 3500, "+", "ID=i1;product=ISEcp1 family transposase")
    )
    feats = gf.parse_gff(gff)
    bla = gf.find_betalactamases(feats)[0]
    assert gf.nearest_is_upstream(bla, gf.find_is_elements(feats))[0] is None


def test_reverse_strand_looks_the_other_way():
    gff = HEADER + (
        line("chr", "CDS", 2000, 3000, "-", "ID=b1;product=beta-lactamase CTX-M-15")
        + line("chr", "CDS", 3100, 3400, "+", "ID=i1;product=ISEcp1 family transposase")
    )
    feats = gf.parse_gff(gff)
    bla = gf.find_betalactamases(feats)[0]
    assert gf.nearest_is_upstream(bla, gf.find_is_elements(feats))[0] == 100


def test_is_beyond_the_window_is_ignored():
    gff = HEADER + (
        line("chr", "CDS", 5000, 6000, "+", "ID=b1;product=beta-lactamase CTX-M-15")
        + line("chr", "CDS", 100, 400, "+", "ID=i1;product=ISEcp1 family transposase")
    )
    feats = gf.parse_gff(gff)
    bla = gf.find_betalactamases(feats)[0]
    assert gf.nearest_is_upstream(bla, gf.find_is_elements(feats), window=500)[0] is None


def test_is_on_another_replicon_does_not_count():
    gff = HEADER + (
        line("p1", "CDS", 2000, 3000, "+", "ID=b1;product=beta-lactamase CTX-M-15")
        + line("chr", "CDS", 1500, 1800, "+", "ID=i1;product=ISEcp1 family transposase")
    )
    feats = gf.parse_gff(gff)
    bla = gf.find_betalactamases(feats)[0]
    assert gf.nearest_is_upstream(bla, gf.find_is_elements(feats))[0] is None


def test_percent_encoded_notes_are_decoded():
    gff = HEADER + line(
        "chr", "CDS", 100, 1100, "+",
        "ID=c1;gene=ompK35;product=porin OmpK35;Note=frameshifted%3B incomplete",
    )
    feats = gf.parse_gff(gff)
    assert "frameshifted;" in feats[0]["note"]
    assert gf.porin_status(feats, "Klebsiella pneumoniae")["ompK35"] == "truncated"
