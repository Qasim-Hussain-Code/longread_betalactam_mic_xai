# MIC string -> numbers and S/I/R, plus the censoring bookkeeping
import json
import math
import re
from pathlib import Path

CONFIG = Path(__file__).resolve().parents[2] / "configs" / "breakpoints.json"

_NUM = re.compile(r"^\s*(<=|>=|==|<|>|=)?\s*([0-9]*\.?[0-9]+)(?:\s*/\s*[0-9]*\.?[0-9]+)?\s*$")


def parse_mic(value, sign=""):
    """Returns (mic_mg_L, censor) where censor is one of '', 'left', 'right'.

    BV-BRC splits the operator into its own column but not always, so the
    sign can turn up glued to the value instead. Handle both.

    Combination agents come through as the pair, e.g. piperacillin-tazobactam
    '8/4' or amoxicillin-clavulanate '2/1'. Breakpoints for these are written
    against the beta-lactam at a fixed inhibitor concentration, so the first
    number is the one that is compared; dropping these rows instead would throw
    away every TZP and AMC measurement.
    """
    if value is None:
        return None, None
    raw = str(value).strip()
    if not raw or raw.lower() in {"na", "nan", "none", "-"}:
        return None, None

    sign = (str(sign) or "").strip()
    m = _NUM.match(raw)
    if not m:
        return None, None
    glued, num = m.group(1), m.group(2)
    op = sign or glued or "="
    if op == "==":
        op = "="

    # a dilution series value like 0.5/4 is already split by BV-BRC, but guard
    try:
        mic = float(num)
    except ValueError:
        return None, None
    if mic <= 0:
        return None, None

    if op in {"<", "<="}:
        censor = "left"
    elif op in {">", ">="}:
        censor = "right"
    else:
        censor = ""
    return mic, censor


def _missing(x):
    # pandas turns our None into NaN, and NaN silently fails every comparison,
    # so an unparsed MIC would otherwise fall through call_sir and come out "I"
    return x is None or (isinstance(x, float) and math.isnan(x))


def log2_mic(mic):
    return None if _missing(mic) else math.log2(mic)


# every spelling of the six target agents seen across BV-BRC, NCBI BioSample
# and Pathogen Detection, mapped onto one canonical name. Without this the
# combination agents silently vanish: BV-BRC writes 'piperacillin/tazobactam'
# and BioSample writes 'piperacillin-tazobactam', so a lookup keyed on one
# spelling drops every row carrying the other.
DRUG_ALIASES = {
    "piperacillin-tazobactam": "piperacillin-tazobactam",
    "piperacillin/tazobactam": "piperacillin-tazobactam",
    "piperacillin tazobactam": "piperacillin-tazobactam",
    "tzp": "piperacillin-tazobactam",
    "amoxicillin-clavulanic acid": "amoxicillin-clavulanic acid",
    "amoxicillin/clavulanic acid": "amoxicillin-clavulanic acid",
    "amoxicillin-clavulanate": "amoxicillin-clavulanic acid",
    "amoxicillin/clavulanate": "amoxicillin-clavulanic acid",
    "amoxicillin clavulanic acid": "amoxicillin-clavulanic acid",
    "co-amoxiclav": "amoxicillin-clavulanic acid",
    "amc": "amoxicillin-clavulanic acid",
    "cefepime": "cefepime",
    "fep": "cefepime",
    "ceftazidime": "ceftazidime",
    "caz": "ceftazidime",
    "ertapenem": "ertapenem",
    "etp": "ertapenem",
    "meropenem": "meropenem",
    "mem": "meropenem",
}


def normalize_drug(name):
    """Fold a source's spelling of a drug onto the canonical one."""
    if name is None:
        return None
    key = str(name).strip().lower()
    return DRUG_ALIASES.get(key, key)


def load_breakpoints(standard="EUCAST"):
    with open(CONFIG) as fh:
        bp = json.load(fh)
    return bp[standard]


def call_sir(mic, censor, drug, breakpoints):
    """S/I/R from an MIC, refusing to guess when censoring makes it ambiguous.

    A '<=8' with the breakpoint at 8 is genuinely susceptible. A '<=8' with the
    breakpoint at 1 could be anything from 0.06 to 8, so it is dropped rather
    than silently called S. Same logic mirrored for '>'.
    """
    drug = normalize_drug(drug)
    if _missing(mic) or drug not in breakpoints:
        return None
    s_max = breakpoints[drug]["s_max"]
    r_min = breakpoints[drug]["r_min"]

    if censor == "left":
        # we only know MIC <= mic
        if mic <= s_max:
            return "S"
        return None
    if censor == "right":
        # we only know MIC > mic
        if mic >= r_min:
            return "R"
        return None

    if mic <= s_max:
        return "S"
    if mic > r_min:
        return "R"
    return "I"


def binary_label(sir):
    # I is pooled with R: both fail at standard dosing
    if sir is None:
        return None
    return 1 if sir in {"R", "I"} else 0
