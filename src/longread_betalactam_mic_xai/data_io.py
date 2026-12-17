# MIC strings to numbers and S/I/R
import json
import math
import re
from pathlib import Path

CONFIG = Path(__file__).resolve().parents[2] / "configs" / "breakpoints.json"

_NUM = re.compile(r"^\s*(<=|>=|==|<|>|=)?\s*([0-9]*\.?[0-9]+)(?:\s*/\s*[0-9]*\.?[0-9]+)?\s*$")


def parse_mic(value, sign=""):
    # the sign is sometimes glued on
    # TZP and AMC come as 8/4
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
    # NaN fails every comparison silently
    return x is None or (isinstance(x, float) and math.isnan(x))


def log2_mic(mic):
    return None if _missing(mic) else math.log2(mic)


# one name per drug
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
    if name is None:
        return None
    key = str(name).strip().lower()
    return DRUG_ALIASES.get(key, key)


def load_breakpoints(standard="EUCAST"):
    with open(CONFIG) as fh:
        bp = json.load(fh)
    return bp[standard]


def call_sir(mic, censor, drug, breakpoints):
    # drop a censored value we cannot place
    drug = normalize_drug(drug)
    if _missing(mic) or drug not in breakpoints:
        return None
    s_max = breakpoints[drug]["s_max"]
    r_min = breakpoints[drug]["r_min"]

    if censor == "left":
        # only know it is at most this
        if mic <= s_max:
            return "S"
        return None
    if censor == "right":
        # we only know it is above this
        if mic >= r_min:
            return "R"
        return None

    if mic <= s_max:
        return "S"
    if mic > r_min:
        return "R"
    return "I"


def binary_label(sir):
    # I counts with R
    if sir is None:
        return None
    return 1 if sir in {"R", "I"} else 0
