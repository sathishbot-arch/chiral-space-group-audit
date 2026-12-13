#!/usr/bin/env python3
"""
classify_non_sohncke_pdb.py - list and pre-classify the PDB protein X-ray entries
that are NOT in a Sohncke space group (review comment M9).

The manuscript counts 69 such entries (66 centrosymmetric + 3 non-centrosymmetric
non-Sohncke) plus 2 entries with the invalid symbol "C 4 21 2" (30 Nov 2026).
This script downloads their identifiers and metadata and proposes a class for each:

    racemic or quasi-racemic   an entity of type polypeptide(D), or "racemic",
                               "racemate", "mirror-image", "D-protein" in title/keywords
    short or achiral peptide   longest protein chain shorter than 20 residues
    nucleic-acid-dominated     more nucleic-acid than protein entities
    check by hand              none of the above: possible annotation error

The proposal is only a starting point. chiral_validation.py reads the table,
refines the classes from the titles and writes Supplementary Table S2
(03_output/non_sohncke_pdb_entries.csv).

Run on your own computer (needs internet):
    pip install requests
    python classify_non_sohncke_pdb.py
Then:
    python chiral_validation.py
    python build_workbook.py
Writes:
    ../01_input/non_sohncke_pdb_entries_raw.csv
    ../03_output/classify_non_sohncke_log.txt

Run by the author on 13 Dec 2026: 71 identifiers, the same number as in the
manuscript (66 + 3 + 2); the first search variant (with the release-date filter)
and the GraphQL request both worked. The table of that run is in 01_input.
"""
import csv, json, re
from pathlib import Path
import requests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "03_output"; OUT.mkdir(exist_ok=True)
IN = ROOT / "01_input"
LOG = OUT / "classify_non_sohncke_log.txt"
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
GRAPHQL = "https://data.rcsb.org/graphql"
SNAPSHOT = "2026-11-30"          # date of the counts in Table 1
EXPECTED = 71                    # 66 + 3 + 2 entries with the invalid symbol

# symbols exactly as they appear in 01_input/pdb_per_group_counts.csv
SYMBOLS = {"P -1": "Centrosymmetric", "P 1 21/c 1": "Centrosymmetric", "C 1 2/c 1": "Centrosymmetric",
           "P 1 21/n 1": "Centrosymmetric", "I 41/a": "Centrosymmetric", "H -3": "Centrosymmetric",
           "P -3": "Centrosymmetric", "P b c a": "Centrosymmetric",
           "I -4 2 d": "Noncentro_nonSohncke", "I -4 c 2": "Noncentro_nonSohncke", "P 3 1 c": "Noncentro_nonSohncke",
           "C 4 21 2": "Invalid symbol"}


def log(msg):
    print(msg)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(msg + "\n")


def term(attribute, operator, value):
    return {"type": "terminal", "service": "text",
            "parameters": {"attribute": attribute, "operator": operator, "value": value}}


def search_ids():
    """Try the query with the release-date filter first, then without it (the PDB has grown since the snapshot)."""
    base = [term("exptl.method", "exact_match", "X-RAY DIFFRACTION"),
            term("rcsb_entry_info.polymer_entity_count_protein", "greater", 0),
            term("symmetry.space_group_name_H_M", "in", list(SYMBOLS))]
    variants = [("with release date <= " + SNAPSHOT, base + [term("rcsb_accession_info.initial_release_date", "less_or_equal", SNAPSHOT)]),
                ("with release date <= " + SNAPSHOT + "T23:59:59Z", base + [term("rcsb_accession_info.initial_release_date", "less_or_equal", SNAPSHOT + "T23:59:59Z")]),
                ("without a date filter", base)]
    for label, nodes in variants:
        q = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes},
             "return_type": "entry", "request_options": {"return_all_hits": True}}
        r = requests.post(SEARCH, json=q, timeout=120)
        if r.status_code == 204:
            log(f"search ({label}): no hits"); continue
        if r.status_code != 200:
            log(f"search ({label}): HTTP {r.status_code}\nREQUEST: {json.dumps(q)}\nRESPONSE: {r.text[:1000]}")
            continue
        js = r.json()
        ids = [h["identifier"] for h in js.get("result_set", [])]
        log(f"search ({label}): total_count = {js.get('total_count')}; {len(ids)} identifiers "
            f"(manuscript: {EXPECTED}). " + ("MATCH" if len(ids) == EXPECTED else "DIFFERENT - entries released after the snapshot are marked in the table"))
        return ids
    return []


QUERY = """query($ids: [String!]!) { entries(entry_ids: $ids) {
  rcsb_id
  struct { title }
  struct_keywords { pdbx_keywords text }
  symmetry { space_group_name_H_M }
  rcsb_accession_info { initial_release_date }
  rcsb_entry_info { resolution_combined polymer_entity_count_protein polymer_entity_count_nucleic_acid }
  polymer_entities {
    entity_poly { type rcsb_entity_polymer_type rcsb_sample_sequence_length }
    rcsb_polymer_entity { pdbx_description }
  } } }"""

RACEMIC = re.compile(r"racem|quasi-?racem|mirror[- ]image|\bD-protein|\bD-enantiomer|D-amino|\bD-form\b|D-peptide", re.I)


def propose(e):
    ents = e.get("polymer_entities") or []
    types = [(x.get("entity_poly") or {}).get("type") or "" for x in ents]
    text = " ".join([(e.get("struct") or {}).get("title") or "",
                     (e.get("struct_keywords") or {}).get("pdbx_keywords") or "",
                     (e.get("struct_keywords") or {}).get("text") or ""])
    info = e.get("rcsb_entry_info") or {}
    prot_len = [(x.get("entity_poly") or {}).get("rcsb_sample_sequence_length") or 0 for x in ents
                if ((x.get("entity_poly") or {}).get("rcsb_entity_polymer_type") == "Protein")]
    if any("polypeptide(D)" in t for t in types) or RACEMIC.search(text):
        return "racemic or quasi-racemic"
    if (info.get("polymer_entity_count_nucleic_acid") or 0) > (info.get("polymer_entity_count_protein") or 0):
        return "nucleic-acid-dominated"
    if prot_len and max(prot_len) < 20:
        return "short or achiral peptide"
    return "check by hand"


def main():
    LOG.write_text("", encoding="utf-8")
    ids = search_ids()
    if not ids:
        log("No identifiers - nothing written."); return
    r = requests.post(GRAPHQL, json={"query": QUERY, "variables": {"ids": ids}}, timeout=120)
    if r.status_code != 200 or "errors" in r.json():
        log(f"graphql: HTTP {r.status_code}\nRESPONSE: {r.text[:1500]}")
        out = OUT / "non_sohncke_pdb_ids.txt"
        out.write_text("\n".join(ids) + "\n", encoding="utf-8")
        log(f"The identifiers were saved to {out.name}; the metadata request failed, so no table was written."); return
    rows = []
    for e in r.json()["data"]["entries"]:
        sym = (e.get("symmetry") or {}).get("space_group_name_H_M")
        ents = e.get("polymer_entities") or []
        res = (e.get("rcsb_entry_info") or {}).get("resolution_combined") or [None]
        rows.append(dict(
            pdb_id=e["rcsb_id"], space_group=sym, space_group_class=SYMBOLS.get(sym, "?"),
            release_date=((e.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10],
            resolution_A=res[0], title=(e.get("struct") or {}).get("title"),
            keywords=(e.get("struct_keywords") or {}).get("pdbx_keywords"),
            entity_types="; ".join(sorted({(x.get("entity_poly") or {}).get("type") or "" for x in ents})),
            entity_descriptions="; ".join((x.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "" for x in ents)[:300],
            longest_protein_chain=max([(x.get("entity_poly") or {}).get("rcsb_sample_sequence_length") or 0 for x in ents] or [0]),
            released_after_snapshot="yes" if ((e.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10] > SNAPSHOT else "",
            proposed_class=propose(e), final_class="", checked_by="", comment=""))
    rows.sort(key=lambda d: (d["space_group_class"], d["space_group"] or "", d["pdb_id"]))
    out = IN / "non_sohncke_pdb_entries_raw.csv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    log(f"-> {out.name} ({len(rows)} entries)")
    for cls in sorted({d["proposed_class"] for d in rows}):
        log(f"   {cls}: {sum(d['proposed_class'] == cls for d in rows)}")
    log("Next: python chiral_validation.py ; python build_workbook.py  (the classified table becomes sheet NonSohncke_PDB). "
        "Entries can be opened at https://www.rcsb.org/structure/<pdb_id>.")


if __name__ == "__main__":
    main()
