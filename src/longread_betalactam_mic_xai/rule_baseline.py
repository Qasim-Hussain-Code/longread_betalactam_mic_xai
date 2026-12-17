"""The rule-based baseline: gene presence -> predicted phenotype, nothing else.

This stands in for ResFinder 4, which was not installable in this environment.
It reproduces ResFinder's decision procedure rather than its database: an
acquired beta-lactamase of a given class is taken to confer resistance to every
drug that class covers. Copy number, promoter context and porin state are
deliberately ignored, because the point of the study is to measure what that
omission costs.
"""
import json
import re
from pathlib import Path

RULES = Path(__file__).resolve().parents[2] / "configs" / "resistance_rules.json"

# allele -> class. Order matters: the first pattern that matches wins, so the
# specific OXA carbapenemases are tested before the OXA penicillinases.
CLASS_PATTERNS = [
    ("oxa48_like", r"OXA-(48|162|163|181|204|232|244|245|247|181)\b"),
    ("carbapenemase", r"\b(KPC|NDM|VIM|IMP|SPM|GIM|SIM|BIC|AIM|DIM)-?\d*"),
    ("carbapenemase", r"GES-(2|4|5|6|14|20)\b"),
    ("plasmid_ampc", r"\b(CMY|DHA|FOX|ACT|MIR|MOX|ACC|LAT|BIL)-?\d*"),
    ("esbl", r"\bCTX-M"),
    ("esbl", r"\b(VEB|PER|BEL|TLA|SFO)-?\d*"),
    ("esbl", r"\bSHV-(2|2a|5|12|27|28a|30|31|38|55|106|108|110|129|133|134)\b"),
    ("esbl", r"\bTEM-(3|4|10|12|19|24|26|52|63|116|126)\b"),
    ("inhibitor_resistant", r"\bOXA-(1|9|10|2|3|30)\b"),
    ("inhibitor_resistant", r"\bTEM-(30|31|32|33|34|35|36|37|38|39|40|44|45|51|59|76|79)\b"),
    ("narrow_spectrum", r"\b(TEM|SHV|LEN|OKP|SCO|PSE|CARB)-?\d*"),
]


def load_rules():
    with open(RULES) as fh:
        return json.load(fh)


def classify_allele(name):
    """'blaCTX-M-15' or 'extended-spectrum class A beta-lactamase CTX-M-15' -> 'esbl'."""
    if not name:
        return None
    text = name.replace("bla", " ").upper().replace("_", "-")
    for cls, pat in CLASS_PATTERNS:
        if re.search(pat, text, re.I):
            return cls
    # fall back on the words PGAP uses when it cannot name the allele
    low = name.lower()
    if "carbapenem" in low:
        return "carbapenemase"
    if "extended-spectrum" in low:
        return "esbl"
    if "class c" in low or "cephalosporinase" in low:
        return "plasmid_ampc"
    if "beta-lactamase" in low:
        return "narrow_spectrum"
    return None


def predict(alleles, drug, rules=None):
    """1 if any carried enzyme class covers the drug, else 0."""
    rules = rules or load_rules()
    confers = rules["class_confers"]
    for name in alleles:
        cls = classify_allele(name)
        if cls and drug in confers.get(cls, []):
            return 1
    return 0


def predict_all(alleles, drugs, rules=None):
    rules = rules or load_rules()
    return {d: predict(alleles, d, rules) for d in drugs}


def classes_present(alleles):
    out = set()
    for name in alleles:
        cls = classify_allele(name)
        if cls:
            out.add(cls)
    return out
