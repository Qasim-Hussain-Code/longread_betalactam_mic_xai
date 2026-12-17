# talks to the BV-BRC solr api
import time
import requests

API = "https://www.bv-brc.org/api"

# BV-BRC spells these its own way
TARGET_DRUGS = {
    "piperacillin/tazobactam": "TZP",
    "amoxicillin/clavulanic acid": "AMC",
    "cefepime": "FEP",
    "ceftazidime": "CAZ",
    "ertapenem": "ETP",
    "meropenem": "MEM",
}

SPECIES = {562: "Escherichia coli", 573: "Klebsiella pneumoniae"}


def _get(table, query, tries=4):
    url = f"{API}/{table}/?{query}&http_accept=application/json"
    for attempt in range(tries):
        r = requests.get(url, timeout=300)
        if r.status_code == 200:
            return r.json()
        # solr throws 500s when it is busy
        if attempt == tries - 1:
            raise RuntimeError(f"{r.status_code} on {table}: {r.text[:300]}")
        time.sleep(3 * (attempt + 1))


def count(table, query):
    url = f"{API}/{table}/?{query}&limit(1)&http_accept=application/json"
    r = requests.get(url, headers={"Range": "items=0-0"}, timeout=300)
    r.raise_for_status()
    return int(r.headers["content-range"].split("/")[-1])


def fetch_all(table, query, select=None, page=5000, cap=None):
    # pages through a result set, solr caps each page at 25k
    out = []
    start = 0
    sel = f"&select({','.join(select)})" if select else ""
    while True:
        chunk = _get(table, f"{query}{sel}&limit({page},{start})")
        if not chunk:
            break
        out += chunk
        start += page
        if len(chunk) < page:
            break
        if cap and len(out) >= cap:
            break
    return out


def in_clause(field, values):
    vals = ",".join(str(v) for v in values)
    return f"in({field},({vals}))"


def fetch_by_ids(table, field, ids, select=None, chunk=150):
    # long id lists blow the url length limit, so batch them
    out = []
    ids = list(ids)
    for i in range(0, len(ids), chunk):
        batch = ids[i : i + chunk]
        out += fetch_all(table, in_clause(field, batch), select=select)
    return out
