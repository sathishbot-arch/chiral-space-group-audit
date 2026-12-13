#!/usr/bin/env python3
"""
fetch_original_data.py - download the two raw inputs that the revision still needs.

  1. Per-space-group counts of protein-containing X-ray entries in the PDB
     (RCSB Search API, facet on symmetry.space_group_name_H_M)
        -> ../01_input/pdb_per_group_counts.csv      (symbol,count)
  2. Unit-cell a and c of the 16 apatite refinements of Wilson et al. (1999)
     (COD 9002213-9002228)
        -> ../01_input/enamel_cells_raw.csv

Run on your own computer (needs internet):
    pip install requests gemmi
    python fetch_original_data.py
Then:
    python chiral_validation.py
    python build_workbook.py

Both files are already in 01_input (downloaded on 30 Nov 2026: 206,458 entries,
91 symbols, total MATCH with the manuscript; see 03_output/fetch_log.txt).
Run this script again only to refresh the data; the PDB grows every week, so
new counts will not match the numbers in the paper.

The script prints its total and compares it with the manuscript (206,458 entries).
The protein filter is rcsb_entry_info.polymer_entity_count_protein > 0 together with
exptl.method = "X-RAY DIFFRACTION"; this is the query described in Section 2.2.
"""
import csv, re, sys, time
from pathlib import Path
import requests

IN = Path(__file__).resolve().parents[1] / "01_input"
RCSB = "https://search.rcsb.org/rcsbsearch/v2/query"
COD = "https://www.crystallography.net/cod/{}.cif"

# ---------------------------------------------------------------- 1. PDB
FILTER = {
    "type": "group", "logical_operator": "and",
    "nodes": [
        {"type": "terminal", "service": "text",
         "parameters": {"attribute": "exptl.method", "operator": "exact_match",
                        "value": "X-RAY DIFFRACTION"}},
        {"type": "terminal", "service": "text",
         "parameters": {"attribute": "rcsb_entry_info.polymer_entity_count_protein",
                        "operator": "greater", "value": 0}},
    ],
}
FACET_BASE = {"name": "sg", "aggregation_type": "terms",
              "attribute": "symmetry.space_group_name_H_M"}

# The Search API schema is strict. Your first run showed that it rejects
# "max_number_of_buckets" and that "return_counts" suppresses facets.
# Try these shapes, most complete first.
VARIANTS = [
    {"facets": [dict(FACET_BASE, min_interval_population=1, max_num_intervals=1000)],
     "paginate": {"start": 0, "rows": 1}},
    {"facets": [dict(FACET_BASE, max_num_intervals=1000)], "paginate": {"start": 0, "rows": 1}},
    {"facets": [dict(FACET_BASE)], "paginate": {"start": 0, "rows": 1}},
    {"facets": [dict(FACET_BASE)]},
]
LOG = Path(__file__).resolve().parents[1] / "03_output" / "fetch_log.txt"


def log(msg):
    print(msg)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(msg + "\n")


def fetch_pdb():
    for i, opts in enumerate(VARIANTS, 1):
        q = {"query": FILTER, "return_type": "entry", "request_options": opts}
        r = requests.post(RCSB, json=q, timeout=120)
        if r.status_code != 200:
            log(f"PDB request variant {i}: HTTP {r.status_code}\nREQUEST: {q}\nRESPONSE: {r.text}\n")
            continue
        js = r.json()
        facets = js.get("facets") or []
        if not facets:
            log(f"PDB request variant {i}: no facets in response; keys = {list(js)}")
            continue
        buckets = facets[0].get("terms") or facets[0].get("buckets") or []
        rows = [(b.get("label") or b.get("key"), b.get("population") or b.get("count")) for b in buckets]
        total = js.get("total_count")
        out = IN / "pdb_per_group_counts.csv"
        with open(out, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f); w.writerow(["symbol", "count"]); w.writerows(rows)
        s = sum(c for _, c in rows)
        log(f"PDB (variant {i}): total_count = {total}; {len(rows)} space-group symbols; "
            f"{s:,} entries with a symbol -> {out.name}")
        if total and s < 0.99 * total:
            log("     WARNING: the symbols cover less than 99% of entries - the facet list may be truncated.")
        log("     manuscript total: 206,458 (30 Nov 2026). "
            + ("MATCH" if total == 206458 else "DIFFERENT - check the filter; the PDB also grows every week"))
        return True
    log("PDB: every request variant was rejected. Send 03_output/fetch_log.txt to Claude, "
        "or use the filter from your original chiral_pdb_fullscan.py.")
    return False


# ---------------------------------------------------------------- 2. COD
GROUPS = {i: ("synthetic" if i <= 9002216 else "enamel") for i in range(9002213, 9002229)}


def num(cif, tag):
    m = re.search(rf"^{re.escape(tag)}\s+([-0-9.]+)", cif, re.M)
    return float(m.group(1)) if m else None


def fetch_cod():
    rows = []
    for cid, grp in GROUPS.items():
        r = requests.get(COD.format(cid), timeout=60)
        if r.status_code != 200:
            log(f"COD {cid}: HTTP {r.status_code}"); continue
        cif = r.text
        sg = re.search(r"^_symmetry_space_group_name_H-M\s+'?([^'\n]+)'?|^_space_group_name_H-M_alt\s+'?([^'\n]+)'?", cif, re.M)
        sg = (sg.group(1) or sg.group(2)).strip() if sg else ""
        rows.append([cid, grp, num(cif, "_cell_length_a"), num(cif, "_cell_length_c"), sg, "downloaded from COD"])
        time.sleep(0.5)
    out = IN / "enamel_cells_raw.csv"
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["cod_id", "group", "a_A", "c_A", "space_group", "note"]); w.writerows(rows)
    log(f"COD: {len(rows)} of 16 CIFs read -> {out.name}")
    for r_ in rows:
        log("     " + str(r_[:5]))


if __name__ == "__main__":
    LOG.parent.mkdir(exist_ok=True)
    LOG.write_text("", encoding="utf-8")
    if (IN / "enamel_cells_raw.csv").exists():
        log("COD: enamel_cells_raw.csv already present - skipped (delete it to download again)")
    else:
        fetch_cod()      # independent of the PDB step, so run it first
    try:
        fetch_pdb()
    except Exception as e:
        log(f"PDB step failed: {e!r}")
