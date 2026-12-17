import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from longread_betalactam_mic_xai import data_io  # noqa: E402

BP = data_io.load_breakpoints("EUCAST")


def test_plain_values():
    assert data_io.parse_mic("8", "") == (8.0, "")
    assert data_io.parse_mic("0.25", "=") == (0.25, "")


def test_sign_in_its_own_column_or_glued():
    assert data_io.parse_mic("8", "<=") == (8.0, "left")
    assert data_io.parse_mic("<=8", "") == (8.0, "left")
    assert data_io.parse_mic("32", ">") == (32.0, "right")
    assert data_io.parse_mic(">32", "") == (32.0, "right")


def test_junk_is_rejected_not_guessed():
    for bad in ["", None, "NA", "nan", "-", "resistant", "0", "-4"]:
        assert data_io.parse_mic(bad, "")[0] is None


def test_log2():
    assert data_io.log2_mic(8) == 3.0
    assert data_io.log2_mic(0.5) == -1.0
    assert data_io.log2_mic(None) is None
    assert data_io.log2_mic(float("nan")) is None


def test_nan_mic_never_becomes_a_category():
    # the bug this guards: NaN fails every comparison, so an unparsed MIC
    # used to fall through both branches and be labelled "I"
    assert data_io.call_sir(float("nan"), "", "cefepime", BP) is None
    assert data_io.call_sir(None, "", "cefepime", BP) is None


def test_uncensored_calls():
    # EUCAST cefepime: S<=1, R>4
    assert data_io.call_sir(1, "", "cefepime", BP) == "S"
    assert data_io.call_sir(2, "", "cefepime", BP) == "I"
    assert data_io.call_sir(8, "", "cefepime", BP) == "R"
    # ertapenem has no intermediate band: S<=0.5, R>0.5
    assert data_io.call_sir(0.5, "", "ertapenem", BP) == "S"
    assert data_io.call_sir(1, "", "ertapenem", BP) == "R"


def test_censored_calls_refuse_to_overreach():
    # "<=1" with breakpoint at 1 is genuinely susceptible
    assert data_io.call_sir(1, "left", "cefepime", BP) == "S"
    # "<=16" tells us nothing: the true MIC could be 0.06 or 16
    assert data_io.call_sir(16, "left", "cefepime", BP) is None
    # ">4" is above the resistant breakpoint, so it is resistant
    assert data_io.call_sir(4, "right", "cefepime", BP) == "R"
    # ">0.5" for cefepime could still be susceptible-ish, so drop it
    assert data_io.call_sir(0.5, "right", "cefepime", BP) is None


def test_intermediate_pools_with_resistant():
    assert data_io.binary_label("S") == 0
    assert data_io.binary_label("I") == 1
    assert data_io.binary_label("R") == 1
    assert data_io.binary_label(None) is None


def test_unknown_drug_is_not_called():
    assert data_io.call_sir(4, "", "vancomycin", BP) is None


def test_combination_agents_use_the_betalactam_component():
    # piperacillin-tazobactam and amoxicillin-clavulanate are reported as a
    # pair; breakpoints are written against the first number
    assert data_io.parse_mic("8/4", "==") == (8.0, "")
    assert data_io.parse_mic("2/1", "<=") == (2.0, "left")
    assert data_io.parse_mic("128/4", ">") == (128.0, "right")
    assert data_io.parse_mic("1/0.5", "<=") == (1.0, "left")


def test_double_equals_sign_is_not_censoring():
    # NCBI BioSample writes an exact value as '=='
    assert data_io.parse_mic("16", "==") == (16.0, "")
    assert data_io.call_sir(16, "", "piperacillin/tazobactam", BP) == "R"


def test_every_source_spelling_resolves_to_a_breakpoint():
    # the bug this guards: breakpoints were keyed 'piperacillin/tazobactam'
    # while BioSample writes 'piperacillin-tazobactam', so all 332 TZP and AMC
    # measurements were silently dropped as an unknown drug
    for spelling in [
        "piperacillin-tazobactam",
        "piperacillin/tazobactam",
        "amoxicillin-clavulanic acid",
        "amoxicillin/clavulanic acid",
        "amoxicillin-clavulanate",
        "Cefepime",
        "MEROPENEM",
    ]:
        canon = data_io.normalize_drug(spelling)
        assert canon in BP, f"{spelling} -> {canon} has no breakpoint"
        assert data_io.call_sir(64, "", spelling, BP) == "R"


def test_tzp_values_as_reported_by_biosample():
    # real strings from the fetched antibiograms
    assert data_io.call_sir(*data_io.parse_mic("128/4", "=="), "piperacillin-tazobactam", BP) == "R"
    assert data_io.call_sir(*data_io.parse_mic("4/4", "<="), "piperacillin-tazobactam", BP) == "S"
    assert data_io.call_sir(*data_io.parse_mic("32/16", ">"), "amoxicillin-clavulanic acid", BP) == "R"
