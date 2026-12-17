# pulls the quantitative antibiogram table out of NCBI BioSample xml
import time
import xml.etree.ElementTree as ET

import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# BioSample antibiogram tables use these headings
COL_ALIASES = {
    "antibiotic": "antibiotic",
    "resistance phenotype": "phenotype",
    "measurement": "value",
    "measurement value": "value",
    "measurement sign": "sign",
    "measurement units": "unit",
    "measurement unit": "unit",
    "laboratory typing method": "method",
    "laboratory typing platform": "platform",
    "testing standard": "standard",
    "vendor": "vendor",
    "testing standard year": "standard_year",
}


def _post_ids(ids):
    return ",".join(str(i) for i in ids)


def fetch_biosample_xml(accessions, api_key=None, tries=4):
    """esearch+efetch BioSample records for a batch of SAMN accessions."""
    term = " OR ".join(f"{a}[Accession]" for a in accessions)
    params = {"db": "biosample", "term": term, "retmax": str(len(accessions) * 2)}
    if api_key:
        params["api_key"] = api_key
    for attempt in range(tries):
        r = requests.get(f"{EUTILS}/esearch.fcgi", params=params, timeout=180)
        if r.status_code == 200:
            break
        time.sleep(2 * (attempt + 1))
    else:
        raise RuntimeError(f"esearch failed: {r.status_code}")
    uids = ET.fromstring(r.content).findall(".//Id")
    if not uids:
        return None
    fp = {"db": "biosample", "id": _post_ids(u.text for u in uids), "retmode": "xml"}
    if api_key:
        fp["api_key"] = api_key
    for attempt in range(tries):
        r = requests.post(f"{EUTILS}/efetch.fcgi", data=fp, timeout=300)
        if r.status_code == 200:
            return r.content
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"efetch failed: {r.status_code}")


def parse_antibiograms(xml_bytes):
    """-> {biosample_accession: [ {antibiotic, value, sign, unit, method, ...}, ... ]}"""
    if not xml_bytes:
        return {}
    root = ET.fromstring(xml_bytes)
    out = {}
    for sample in root.iter("BioSample"):
        acc = sample.get("accession")
        rows = []
        for table in sample.iter("Table"):
            cls = (table.get("class") or "").lower()
            if "antibiogram" not in cls:
                continue
            headers = [
                COL_ALIASES.get((c.text or "").strip().lower(), (c.text or "").strip().lower())
                for c in table.findall("./Header/Cell")
            ]
            for row in table.findall("./Body/Row"):
                cells = [(c.text or "").strip() for c in row.findall("./Cell")]
                if len(cells) != len(headers):
                    continue
                rows.append(dict(zip(headers, cells)))
        if rows:
            out[acc] = rows
    return out


def fetch_antibiograms(accessions, batch=100, api_key=None, pause=0.4):
    out = {}
    accessions = list(accessions)
    for i in range(0, len(accessions), batch):
        chunk = accessions[i : i + batch]
        xml = fetch_biosample_xml(chunk, api_key=api_key)
        out.update(parse_antibiograms(xml))
        time.sleep(pause)
    return out
