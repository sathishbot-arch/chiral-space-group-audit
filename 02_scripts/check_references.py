#!/usr/bin/env python3
"""
check_references.py - verify at Crossref the references that PubMed does not index
(16 from the first revision + 17 added in revision R2), and look up calcium carbonate
hemihydrate (CCHH) and bassanite structures in COD.

Revision R2 note: the same Crossref check was run on 12 Dec 2026 while the manuscript
was revised; its result is in 01_input/references_check.csv (column "registry").

Run on your own computer (needs internet):
    pip install requests
    python check_references.py

Writes:
    ../03_output/reference_doi_check.csv   one row per reference, field-by-field MATCH / MISMATCH
    ../03_output/cod_hemihydrate_search.csv COD entries found for CCHH and bassanite (space group, citation)
    ../03_output/check_references_log.txt  everything printed, including raw server errors

Sources: Crossref REST API (https://api.crossref.org) - the registry behind doi.org;
         Crystallography Open Database search (https://www.crystallography.net/cod/).
"""
import csv, json, re, time
from pathlib import Path
import requests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "03_output"; OUT.mkdir(exist_ok=True)
LOG = OUT / "check_references_log.txt"
HDR = {"User-Agent": "chiral-templating-reference-check/1.0 (mailto:author@example.org)"}

# Expected fields exactly as cited in the manuscript
REFS = [
    ("Avnir2024", "Avnir", 2024, "14", "995", "10.3390/min14100995"),
    ("Downs2003", "Downs", 2003, "88", "247", None),
    ("Drummond2025", "Drummond", 2025, "110", "232", "10.2138/am-2024-9381"),
    ("Eremin2026", "Eremin", 2026, "81", "1", "10.3103/S0145875226700018"),
    ("Falini1996", "Falini", 1996, "271", "67", "10.1126/science.271.5245.67"),
    ("Flack2003", "Flack", 2003, "86", "905", "10.1002/hlca.200390109"),
    ("Fukada1957", "Fukada", 1957, "12", "1158", "10.1143/JPSJ.12.1158"),
    ("Kalinin2005", "Kalinin", 2005, "87", "053901", "10.1063/1.2006984"),
    ("Lowenstam1989", "Lowenstam", 1989, None, None, "10.1093/oso/9780195049770.001.0001"),
    ("Nespolo2021", "Nespolo", 2021, "54", "1594", "10.1107/S1600576721009109"),
    ("Padmaja1990", "Padmaja", 1990, "46", "725", "10.1107/S0108767390004512"),
    ("Paquette1990", "Paquette", 1990, "75", "1151", None),
    ("Urusov2009", "Urusov", 2009, "50", "22", "10.1007/s10947-009-0186-9"),
    ("Weiner2011", "Weiner", 2011, "41", "21", "10.1146/annurev-matsci-062910-095803"),
    ("Wilson1999", "Wilson", 1999, "84", "1406", "10.2138/am-1999-0919"),
    ("Wojdyr2022", "Wojdyr", 2022, "7", "4200", "10.21105/joss.04200"),
    # references added in revision R2 (12 Dec 2026)
    ("R2_Ballirano2001", "Ballirano", 2001, "13", "985", "10.1127/0935-1221/2001/0013/0985"),
    ("R2_Tiemann2002", "Tiemann", 2002, None, "1266", "10.1039/b111524c"),
    ("R2_VanDriessche2012", "Van Driessche", 2012, "336", "69", "10.1126/science.1215648"),
    ("R2_Swainson2008", "Swainson", 2008, "93", "1014", "10.2138/am.2008.2825"),
    ("R2_Effenberger1981", "Effenberger", 1981, "112", "899", "10.1007/BF00905061"),
    ("R2_Aufort2020", "Aufort", 2020, "20", "8028", "10.1021/acs.cgd.0c01282"),
    ("R2_Chevre2026", "Chèvre", 2026, "26", "1291", "10.1021/acs.cgd.5c01459"),
    ("R2_Kleinman1962", "Kleinman", 1962, "126", "1977", "10.1103/PhysRev.126.1977"),
    ("R2_Haupert2012", "Haupert", 2012, "68", "1513", "10.1107/S0907444912037638"),
    ("R2_Michel2007", "Michel", 2007, "316", "1726", "10.1126/science.1142525"),
    ("R2_Manceau2011", "Manceau", 2011, "96", "521", "10.2138/am.2011.3583"),
    ("R2_Mann1990", "Mann", 1990, "343", "258", "10.1038/343258a0"),
    ("R2_Brook1980", "Brook", 1980, "15", "261", "10.1080/00071618000650251"),
    ("R2_Brook1981", "Brook", 1981, "16", "267", "10.1080/00071618100650281"),
    ("R2_Schroter1975", "Schröter", 1975, "122", "213", "10.1007/BF00385269"),
    ("R2_WeinerDove2003", "Weiner", 2003, "54", "1", "10.2113/0540001"),
    ("R2_Dowker1999", "Dowker", 1999, "63", "791", "10.1180/002646199548934"),
]
BIBLIO = {  # free-text searches for references cited without a DOI
    "Downs2003": "Downs Hall-Wallace 2003 The American Mineralogist crystal structure database American Mineralogist 88 247",
    "Paquette1990": "Paquette Reeder 1990 single-crystal X-ray structure refinements of two biogenic magnesian calcite crystals American Mineralogist 75 1151",
}


def log(msg):
    print(msg)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(msg + "\n")


def year_of(m):
    for k in ("published-print", "published-online", "issued", "published"):
        dp = (m.get(k) or {}).get("date-parts")
        if dp and dp[0] and dp[0][0]:
            return dp[0][0]
    return None


def fields(m):
    au = m.get("author") or m.get("editor") or []
    return dict(
        doi=m.get("DOI"),
        title=(m.get("title") or [""])[0],
        first_author=(au[0].get("family") if au else ""),
        journal=(m.get("container-title") or [""])[0],
        year=year_of(m),
        volume=m.get("volume"),
        first_page=((m.get("page") or m.get("article-number") or "").split("-")[0]),
        type=m.get("type"),
    )


def get_doi(doi):
    r = requests.get(f"https://api.crossref.org/works/{doi}", headers=HDR, timeout=60)
    if r.status_code == 404:
        return None, "DOI NOT REGISTERED in Crossref"
    if r.status_code != 200:
        return None, f"HTTP {r.status_code}: {r.text[:300]}"
    return fields(r.json()["message"]), ""


def search_biblio(q):
    r = requests.get("https://api.crossref.org/works", params={"query.bibliographic": q, "rows": 3},
                     headers=HDR, timeout=60)
    if r.status_code != 200:
        return None, f"HTTP {r.status_code}"
    items = r.json()["message"].get("items") or []
    return (fields(items[0]) if items else None), ("" if items else "no hit")


def cmp(exp, got):
    if exp is None:
        return "n/a"
    if got in (None, ""):
        return "MISSING"
    e, g = str(exp).lower().lstrip("0"), str(got).lower().lstrip("0")
    return "MATCH" if e == g else "MISMATCH"


def check_refs():
    rows = []
    for rid, au, yr, vol, pg, doi in REFS:
        if doi:
            f, err = get_doi(doi)
        else:
            f, err = search_biblio(BIBLIO[rid])
        if f is None:
            rows.append(dict(ref_id=rid, doi_cited=doi or "", verdict="FAIL", note=err))
            log(f"{rid:15s} FAIL  {err}")
            continue
        c = dict(author=cmp(au.lower(), (f["first_author"] or "").lower()), year=cmp(yr, f["year"]),
                 volume=cmp(vol, f["volume"]), first_page=cmp(pg, f["first_page"]))
        bad = [k for k, v in c.items() if v in ("MISMATCH", "MISSING")]
        verdict = "VERIFIED" if not bad else "CHECK: " + ", ".join(bad)
        if not doi:
            verdict += " (found by search; DOI shown is the best match)"
        rows.append(dict(ref_id=rid, doi_cited=doi or "", doi_crossref=f["doi"], verdict=verdict,
                         crossref_first_author=f["first_author"], crossref_year=f["year"],
                         crossref_journal=f["journal"], crossref_volume=f["volume"],
                         crossref_first_page=f["first_page"], crossref_title=f["title"],
                         author_check=c["author"], year_check=c["year"], volume_check=c["volume"],
                         page_check=c["first_page"], note=err))
        log(f"{rid:15s} {verdict:40s} {f['first_author']} {f['year']} {f['journal']} {f['volume']}:{f['first_page']} | {f['title'][:70]}")
        time.sleep(0.3)
    keys = ["ref_id", "verdict", "doi_cited", "doi_crossref", "crossref_first_author", "crossref_year",
            "crossref_journal", "crossref_volume", "crossref_first_page", "crossref_title",
            "author_check", "year_check", "volume_check", "page_check", "note"]
    rows = [{k: r.get(k, "") for k in keys} for r in rows]
    with open(OUT / "reference_doi_check.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    log(f"-> reference_doi_check.csv ({sum(r['verdict'].startswith('VERIFIED') for r in rows)} of {len(rows)} verified)")


def cod_search():
    """Look for CCHH and bassanite in COD; record space group and citation of each entry."""
    found = []
    queries = [("CCHH", {"text": "hemihydrate", "el1": "Ca", "el2": "C", "nel": "4"}),
               ("CCHH", {"text": "calcium carbonate hemihydrate"}),
               ("bassanite", {"mineral": "bassanite"}),
               ("bassanite", {"text": "bassanite"})]
    for label, params in queries:
        p = dict(params, format="json")
        try:
            r = requests.get("https://www.crystallography.net/cod/result", params=p, headers=HDR, timeout=90)
        except Exception as e:
            log(f"COD {label} {params}: {e!r}"); continue
        if r.status_code != 200:
            log(f"COD {label} {params}: HTTP {r.status_code} {r.text[:200]}"); continue
        try:
            js = r.json()
        except ValueError:
            log(f"COD {label} {params}: not JSON - first 300 chars: {r.text[:300]!r}"); continue
        log(f"COD {label} {params}: {len(js)} entries")
        for e in js:
            found.append(dict(phase_searched=label, cod_id=e.get("file"), formula=e.get("formula"),
                              mineral=e.get("mineral"), space_group=e.get("sg"), sg_number=e.get("sgNumber"),
                              a=e.get("a"), b=e.get("b"), c=e.get("c"), beta=e.get("beta"),
                              year=e.get("year"), journal=e.get("journal"), doi=e.get("doi"),
                              authors=e.get("authors"), title=(e.get("title") or "")[:200]))
        time.sleep(0.5)
    seen, uniq = set(), []
    for f in found:
        if f["cod_id"] not in seen:
            seen.add(f["cod_id"]); uniq.append(f)
    if uniq:
        with open(OUT / "cod_hemihydrate_search.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(uniq[0])); w.writeheader(); w.writerows(uniq)
    log(f"-> cod_hemihydrate_search.csv ({len(uniq)} unique COD entries)")
    for f in uniq:
        log(f"   {f['phase_searched']:9s} COD {f['cod_id']} {f['formula']} SG={f['space_group']} ({f['sg_number']}) {f['year']} {f['journal']} doi={f['doi']}")


if __name__ == "__main__":
    LOG.write_text("", encoding="utf-8")
    log("=== Crossref check of references not indexed in PubMed ===")
    try:
        check_refs()
    except Exception as e:
        log(f"Reference check failed: {e!r}")
    log("\n=== COD search: calcium carbonate hemihydrate and bassanite ===")
    try:
        cod_search()
    except Exception as e:
        log(f"COD search failed: {e!r}")
