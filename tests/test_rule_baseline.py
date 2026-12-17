import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from longread_betalactam_mic_xai import rule_baseline as rb  # noqa: E402

R = rb.load_rules()


def test_allele_classes():
    assert rb.classify_allele("blaCTX-M-15") == "esbl"
    assert rb.classify_allele("blaKPC-2") == "carbapenemase"
    assert rb.classify_allele("blaNDM-5") == "carbapenemase"
    assert rb.classify_allele("blaCMY-2") == "plasmid_ampc"
    assert rb.classify_allele("blaTEM-1") == "narrow_spectrum"
    assert rb.classify_allele("blaOXA-1") == "inhibitor_resistant"
    assert rb.classify_allele("blaSHV-12") == "esbl"
    assert rb.classify_allele("blaSHV-1") == "narrow_spectrum"


def test_oxa48_is_not_lumped_with_the_other_carbapenemases():
    # OXA-48 hydrolyses carbapenems but spares ceftazidime, so it gets its own
    # class; calling it a plain carbapenemase would invent CAZ resistance
    assert rb.classify_allele("blaOXA-48") == "oxa48_like"
    assert rb.classify_allele("blaOXA-181") == "oxa48_like"
    assert rb.predict(["blaOXA-48"], "ertapenem", R) == 1
    assert rb.predict(["blaOXA-48"], "ceftazidime", R) == 0


def test_pgap_product_strings_also_classify():
    assert rb.classify_allele("extended-spectrum class A beta-lactamase CTX-M-15") == "esbl"
    assert rb.classify_allele("broad-spectrum class A beta-lactamase TEM-1") == "narrow_spectrum"
    assert rb.classify_allele("class A carbapenemase KPC-3") == "carbapenemase"


def test_narrow_spectrum_does_not_confer_cephalosporin_resistance():
    # TEM-1 alone must not predict cefepime or ceftazidime resistance
    assert rb.predict(["blaTEM-1"], "cefepime", R) == 0
    assert rb.predict(["blaTEM-1"], "ceftazidime", R) == 0
    assert rb.predict(["blaTEM-1"], "amoxicillin-clavulanic acid", R) == 1


def test_no_genes_means_susceptible():
    assert rb.predict([], "meropenem", R) == 0
    assert rb.predict(["aac(3)-IId", "sul1"], "cefepime", R) == 0


def test_unknown_names_are_not_forced_into_a_class():
    assert rb.classify_allele("") is None
    assert rb.classify_allele("gyrA_S83L") is None
