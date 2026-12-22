#!/usr/bin/env python3
"""Build Supplementary Workbook S1 (Excel) from ../01_input and ../03_output. Version 1.3.0, 22 Dec 2026.

Run after chiral_validation.py:   python build_workbook.py            (working copy, all sheets)
                                  python build_workbook.py --public   (leaves out the author's working sheets)
The working sheets (Author_ToDo, Revision_Log_R1, Revision_Log_R2) are read from CSV files in
01_input, so they can be edited without touching this script. They are skipped when those
files are absent or when --public is given.
"""
import sys
from pathlib import Path
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
from openpyxl.formatting.rule import CellIsRule
from openpyxl.comments import Comment

ROOT = Path(__file__).resolve().parents[1]
IN, OUT = ROOT / "01_input", ROOT / "03_output"
DEST = ROOT / "Supplementary_Workbook_S1_Chiral_Templating.xlsx"
WORKING = ["author_todo.csv", "revision_log_R3.csv", "revision_log_R2.csv", "revision_log_R1.csv"]
PUBLIC = "--public" in sys.argv or not all((IN / f).exists() for f in WORKING)

F = "Arial"
BLUE = Font(name=F, color="0000FF", size=10)
BLACK = Font(name=F, size=10)
GREEN = Font(name=F, color="008000", size=10)
BOLD = Font(name=F, bold=True, size=10)
HEAD = Font(name=F, bold=True, color="FFFFFF", size=10)
TITLE = Font(name=F, bold=True, size=14)
HFILL = PatternFill("solid", fgColor="1F4E78")
YELLOW = PatternFill("solid", fgColor="FFFF00")
PASS = PatternFill("solid", fgColor="C6EFCE")
FAIL = PatternFill("solid", fgColor="FFC7CE")
WARN = PatternFill("solid", fgColor="FFEB9C")
thin = Side(style="thin", color="BFBFBF")
BOX = Border(left=thin, right=thin, top=thin, bottom=thin)
WRAP = Alignment(wrap_text=True, vertical="top")

wb = Workbook()


def header(ws, row, cols):
    for j, c in enumerate(cols, 1):
        cell = ws.cell(row=row, column=j, value=c)
        cell.font = HEAD; cell.fill = HFILL; cell.alignment = WRAP; cell.border = BOX


def widths(ws, w):
    for j, x in enumerate(w, 1):
        ws.column_dimensions[get_column_letter(j)].width = x


def plain(v):
    """Convert pandas/numpy scalars to plain Python values that openpyxl can write."""
    if v is None or v is pd.NA or (isinstance(v, float) and pd.isna(v)):
        return None
    if hasattr(v, "item"):
        v = v.item()
    return v


def df_sheet(name, df, w=None, font=BLACK, title=None, note=None):
    ws = wb.create_sheet(name)
    r = 1
    if title:
        ws.cell(row=1, column=1, value=title).font = TITLE; r = 2
    if note:
        ws.cell(row=r, column=1, value=note).font = Font(name=F, italic=True, size=9); r += 1
    header(ws, r, list(df.columns))
    for i, row in enumerate(df.itertuples(index=False), r + 1):
        for j, v in enumerate(row, 1):
            c = ws.cell(row=i, column=j, value=plain(v)); c.font = font; c.border = BOX; c.alignment = WRAP
    ws.freeze_panes = ws.cell(row=r + 1, column=1)
    if w:
        widths(ws, w)
    return ws, r


def col(df, name):
    return get_column_letter(list(df.columns).index(name) + 1)


# ------------------------------------------------------------------ README
ws = wb.active; ws.title = "README"
lines = [
    ("Supplementary Workbook S1 - Chiral molecules, achiral space groups: protein crystals and biominerals compared (Kamaraj, Sánchez-Olmos, Sánchez-Cárdenas & Jenivi)", TITLE),
    ("Statistics, reference check and symmetry-property audit. Version 1.3.0, 22 December 2026; it matches the manuscript prepared for Acta Crystallographica Section B.", BLACK),
    ("", BLACK),
    ("Colour code", BOLD),
    ("Blue text = input value taken from the manuscript or a database (edit these in 01_input, then rerun the scripts).", BLUE),
    ("Black text = formula or value computed by chiral_validation.py.", BLACK),
    ("Green text = formula that links to another sheet.", GREEN),
    ("Yellow fill = something that needs attention (in References_Check: a reference that was not confirmed or was removed).", BLACK),
    ("", BLACK),
    ("Sheets", BOLD),
    ("Author_ToDo - what only the author can still do before submission, in priority order.", BLACK),
    ("Revision_Log_R2 - every change of this revision, keyed to the comments of the review report (M1-M9, minor 1-23).", BLACK),
    ("Revision_Log_R1 - the changes of the first revision (30 November 2026), kept for the record.", BLACK),
    ("References_Check - every reference of the manuscript (71) with the registry that confirmed it, the final check of 22 December 2026 and what each cited claim was checked against; one reference removed after an erratum is kept and marked.", BLACK),
    ("Consistency_Checks - live arithmetic checks on the manuscript's numbers and the script-level checks (PASS/FAIL).", BLACK),
    ("Stats_Live - proportions with live Wilson and Clopper-Pearson 95% CIs and Cohen's h (change k or n and everything updates).", BLACK),
    ("Hypothesis_Tests - Fisher, exact binomial and exact Mann-Whitney tests; Holm adjustment over the three exploratory tests.", BLACK),
    ("Biominerals_Systematic - every entry of the published list of biogenic minerals (Weiner & Dove 2003, Table 1) with its decision, space group, class and source; the 42 classified phases are the full list.", BLACK),
    ("Mineral_Background, Background_Compared, RRUFF_Crosscheck - class counts for all IMA-approved mineral species (RRUFF IMA Mineral List, 13 Dec 2026), the comparison with biominerals, and the RRUFF records of each biomineral phase.", BLACK),
    ("List_By_Group, Bayes_Sohncke - classes of the full list by mineral group; Jeffreys posterior of the Sohncke share.", BLACK),
    ("Sensitivity - biomineral counts under alternative treatments of disputed phases (S0-S7: core set; E0-E7: full list) and four background rates.", BLACK),
    ("Power - sample sizes and power for the mineral tests.", BLACK),
    ("Biominerals - the 23 curated crystalline phases with space group, point group, sources and symmetry-allowed properties; live counts.", BLACK),
    ("Property_Map - Table 4 of the manuscript (proteins vs biominerals), with SHG under general and under Kleinman symmetry.", BLACK),
    ("PDB_Input, COD_Input, Enamel_Input, Enamel_Raw_COD - the input data.", BLACK),
    ("Original_Outputs, COD_By_Class - what the files of the first analysis (06_original_scripts, 30 Nov 2026) give: cluster ties, download times, and COD entries by origin and class counted from the labelled table.", BLACK),
    ("PDB_PerGroup, PDB_PointGroups - PDB protein X-ray entries per space group and per point group (RCSB, 30 Nov 2026).", BLACK),
    ("NonSohncke_PDB - the 69 PDB entries outside the Sohncke groups and the 2 with an unparsed symbol, classified from their deposition metadata (cited in the paper as Supplementary Workbook S1, sheet NonSohncke_PDB).", BLACK),
    ("SpaceGroups_230 - every space group with its class and symmetry-allowed properties (gemmi 0.7.5).", BLACK),
    ("", BLACK),
    ("How to reproduce", BOLD),
    ("1. Open a terminal in the 02_scripts folder.", BLACK),
    ("2. pip install -r ../requirements.txt     (pandas scipy statsmodels gemmi matplotlib openpyxl requests)", BLACK),
    ("3. python chiral_validation.py   (reads 01_input, writes every table and Figures 1-4 to 03_output)", BLACK),
    ("4. python build_workbook.py      (rebuilds this workbook)", BLACK),
    ("Optional, needs internet: python fetch_original_data.py (refresh the PDB and COD inputs); python classify_non_sohncke_pdb.py; python check_references.py.", BLACK),
    ("", BLACK),
    ("What was and was not verified", BOLD),
    ("On 22 December 2026 all 69 DOIs were resolved at Crossref and compared on authors, year, volume and pages, with retraction and correction notices; the two journal articles without a DOI were confirmed from the publisher or society page. Each cited claim was compared with the paper (full text, abstract, or title and database record, as stated in References_Check). No number in this workbook was typed by hand except the inputs in blue, each of which names its source.", BLACK),
]
if PUBLIC:
    lines = [(t.replace(" (Author_ToDo 2)", ""), f) for t, f in lines if not t.startswith(("Author_ToDo", "Revision_Log"))]
for i, (t, f) in enumerate(lines, 1):
    c = ws.cell(row=i, column=1, value=t); c.font = f; c.alignment = Alignment(wrap_text=True, vertical="top")
ws.cell(row=8, column=1).fill = YELLOW
widths(ws, [150])

# ------------------------------------------------------------------ Author to-do, revision logs (from CSV)
if not PUBLIC:
    todo = pd.read_csv(IN / "author_todo.csv").fillna("")
    ws, r = df_sheet("Author_ToDo", todo, [5, 10, 95, 75], title="Before submission: actions only the author can complete")
    for i in range(r + 1, r + 1 + len(todo)):
        p = ws.cell(row=i, column=2)
        p.fill = FAIL if p.value == "HIGH" else WARN if p.value == "MEDIUM" else PASS
    log3 = pd.read_csv(IN / "revision_log_R3.csv").fillna("")
    df_sheet("Revision_Log_R3", log3, [26, 34, 48, 62, 62], title="Third revision (13 Dec 2026, version for Acta Cryst. B): what changed")
    log2 = pd.read_csv(IN / "revision_log_R2.csv").fillna("")
    ws, r = df_sheet("Revision_Log_R2", log2, [12, 34, 48, 62, 62],
                     title="Revision R2 (12 Dec 2026): changes keyed to the review report; all are tracked in the Word file")
    for i in range(r + 1, r + 1 + len(log2)):
        c = ws.cell(row=i, column=5)
        if any(k in str(c.value) for k in ("NOT DONE", "PARTLY")):
            c.fill = YELLOW
    log1 = pd.read_csv(IN / "revision_log_R1.csv").fillna("")
    df_sheet("Revision_Log_R1", log1, [20, 45, 60, 60], title="First revision (30 Nov 2026): change log, kept for the record")

# ------------------------------------------------------------------ References
refs = pd.read_csv(IN / "references_check.csv", dtype=str).fillna("")
ws, r = df_sheet("References_Check", refs, [22, 60, 34, 30, 10, 10, 34, 55, 28, 60, 12, 38, 22, 60],
                 title="Reference and DOI verification (PubMed 30 Nov 2026; Crossref 12 Dec 2026; final check of all references and the claims they support, 22 Dec 2026)")
sc_ = list(refs.columns).index("status") + 1
for i in range(r + 1, r + 1 + len(refs)):
    c = ws.cell(row=i, column=sc_)
    c.fill = PASS if "VERIFIED" in str(c.value) else YELLOW
n0 = r + 1; n1 = r + len(refs); L = get_column_letter(sc_)
ws.cell(row=n1 + 2, column=1, value="Summary").font = BOLD
for k, (lab, crit) in enumerate([("First-revision references verified in PubMed", "VERIFIED (PubMed)"),
                                  ("First-revision references verified at Crossref", "VERIFIED (Crossref)"),
                                  ("References added in the first revision (PubMed-verified)", "NEW - VERIFIED*"),
                                  ("References added in R2 (Crossref-verified)", "NEW R2*"),
                                  ("References with no DOI in Crossref", "NO DOI*")]):
    ws.cell(row=n1 + 3 + k, column=1, value=lab).font = BLACK
    ws.cell(row=n1 + 3 + k, column=2, value=f'=COUNTIF({L}{n0}:{L}{n1},"{crit}")').font = BLACK
ws.cell(row=n1 + 8, column=1, value="All references in the manuscript").font = BLACK
ws.cell(row=n1 + 8, column=2, value=f'=COUNTA(A{n0}:A{n1})-COUNTIF({L}{n0}:{L}{n1},"REMOVED*")').font = BLACK
ws.cell(row=n1 + 9, column=1, value="Removed after the final check (erratum)").font = BLACK
ws.cell(row=n1 + 9, column=2, value=f'=COUNTIF({L}{n0}:{L}{n1},"REMOVED*")').font = BLACK

# ------------------------------------------------------------------ inputs
pdb = pd.read_csv(IN / "pdb_counts_reported.csv")
ws_pdb, rp = df_sheet("PDB_Input", pdb, [14, 26, 16, 12, 50], font=BLUE, title="PDB counts as reported in the manuscript (inputs)")
cod = pd.read_csv(IN / "cod_origin_counts.csv")
ws_cod, rc = df_sheet("COD_Input", cod, [26, 10, 10, 10, 22, 16, 16, 60, 14, 70], font=BLUE, title="COD entries by origin (Table 3; inputs). no_space_group: entries without a space group in COD")
en = pd.read_csv(IN / "enamel_cell_summary.csv")
df_sheet("Enamel_Input", en, [8, 12, 6, 12, 10, 10, 12, 18, 55], font=BLUE,
         title="Enamel vs synthetic apatite cell summary as reported in the first manuscript (superseded by Enamel_Raw_COD)")
df_sheet("Enamel_Raw_COD", pd.read_csv(IN / "enamel_cells_raw.csv"), [10, 12, 10, 10, 12, 30], font=BLUE,
         title="Cell parameters of the 16 apatite refinements (Wilson et al., 1999), downloaded from COD on 30 Nov 2026")


def pdb_ref(item, dataset="all_entries"):
    idx = pdb[(pdb.item == item) & (pdb.dataset == dataset)].index[0]
    return f"PDB_Input!$D${rp + 1 + idx}"


def cod_ref(origin, c):
    idx = cod[cod.origin == origin].index[0]
    return f"COD_Input!${col(cod, c)}${rc + 1 + idx}"


# ------------------------------------------------------------------ Biominerals with live counts
bm = pd.read_csv(OUT / "biominerals_with_symmetry_properties.csv")
cols = ["phase", "formula", "sg_symbol_as_reported", "sg_number", "point_group", "crystal_system", "cls", "enantiomorphic",
        "polar_pyroelectric", "piezoelectric_allowed", "shg_allowed", "shg_kleinman_allowed", "optical_activity_allowed",
        "example_occurrence", "structure_reference", "occurrence_reference", "verification_note"]
PROPS = ["enantiomorphic", "polar_pyroelectric", "piezoelectric_allowed", "shg_allowed", "shg_kleinman_allowed", "optical_activity_allowed"]
bmv = bm[cols].copy()
for c in PROPS:
    bmv[c] = bmv[c].map({True: "Yes", False: "No"})
ws_bm, rb = df_sheet("Biominerals", bmv, [28, 20, 14, 8, 8, 12, 22, 10, 10, 10, 10, 10, 10, 40, 32, 32, 70],
                     title=f"Crystalline biominerals with an agreed space group (n = {len(bmv)}) and symmetry-allowed properties")
b0, b1 = rb + 1, rb + len(bmv)
s = b1 + 2
ws_bm.cell(row=s, column=1, value="Live counts (formulas)").font = BOLD
def cnt(c, val): return f'=COUNTIF({col(bmv, c)}{b0}:{col(bmv, c)}{b1},"{val}")'
labels = [("Phases", f"=COUNTA(A{b0}:A{b1})"),
          ("Sohncke", cnt("cls", "Sohncke")),
          ("Non-centro, non-Sohncke", cnt("cls", "Noncentro_nonSohncke")),
          ("Centrosymmetric", cnt("cls", "Centrosymmetric")),
          ("Enantiomorphic space group", cnt("enantiomorphic", "Yes")),
          ("Polar (pyroelectric-allowed)", cnt("polar_pyroelectric", "Yes")),
          ("Piezoelectric-allowed", cnt("piezoelectric_allowed", "Yes")),
          ("SHG-allowed (general symmetry)", cnt("shg_allowed", "Yes")),
          ("SHG-allowed (Kleinman symmetry)", cnt("shg_kleinman_allowed", "Yes")),
          ("Optical activity allowed", cnt("optical_activity_allowed", "Yes"))]
BMROW = {}
for k, (lab, fml) in enumerate(labels):
    ws_bm.cell(row=s + 1 + k, column=1, value=lab).font = BLACK
    ws_bm.cell(row=s + 1 + k, column=2, value=fml).font = BLACK
    BMROW[lab] = f"Biominerals!$B${s + 1 + k}"

# ------------------------------------------------------------------ Stats_Live
ws = wb.create_sheet("Stats_Live")
ws.cell(row=1, column=1, value="Proportions with live 95% confidence intervals").font = TITLE
ws.cell(row=2, column=1, value="z (two-sided 95%)").font = BLACK
ws.cell(row=2, column=2, value="=NORMSINV(0.975)").font = BLACK
header(ws, 4, ["Quantity", "k", "n", "Share", "Wilson low", "Wilson high", "Clopper-Pearson low", "Clopper-Pearson high",
               "Manuscript value (R2)", "Source of k and n"])
P3 = f"{pdb_ref('Sohncke')}+{pdb_ref('Centrosymmetric')}+{pdb_ref('Noncentro_nonSohncke')}"
D3 = f"{pdb_ref('Sohncke','dedup_30pct')}+{pdb_ref('Centrosymmetric','dedup_30pct')}+{pdb_ref('Noncentro_nonSohncke','dedup_30pct')}"
N = f"={BMROW['Phases']}"
items = [
    ("PDB all entries: Sohncke", f"={pdb_ref('Sohncke')}", f"={P3}", "99.97% (99.958-99.974)", "PDB_Input"),
    ("PDB 30% clusters: Sohncke", f"={pdb_ref('Sohncke','dedup_30pct')}", f"={D3}", "99.96% (99.93-99.98)", "PDB_Input"),
    ("Biominerals: Sohncke", f"={BMROW['Sohncke']}", N, "8.7% (2.4-26.8)", "Biominerals"),
    ("Biominerals: centrosymmetric", f"={BMROW['Centrosymmetric']}", N, "73.9% (53.5-87.5)", "Biominerals"),
    ("Biominerals: non-centro, non-Sohncke", f"={BMROW['Non-centro, non-Sohncke']}", N, "17.4% (7.0-37.1)", "Biominerals"),
    ("Biominerals: no inversion centre", f"={BMROW['Sohncke']}+{BMROW['Non-centro, non-Sohncke']}", N, "26.1% (12.5-46.5)", "Biominerals"),
    ("Biominerals: polar", f"={BMROW['Polar (pyroelectric-allowed)']}", N, "26.1% (12.5-46.5)", "Biominerals"),
    ("Biominerals: piezoelectric-allowed", f"={BMROW['Piezoelectric-allowed']}", N, "26.1% (12.5-46.5)", "Biominerals"),
    ("Biominerals: SHG-allowed (Kleinman)", f"={BMROW['SHG-allowed (Kleinman symmetry)']}", N, "26.1% (12.5-46.5)", "Biominerals"),
    ("Biominerals: optical activity allowed", f"={BMROW['Optical activity allowed']}", N, "17.4% (7.0-37.1)", "Biominerals"),
    ("PDB: centrosymmetric", f"={pdb_ref('Centrosymmetric')}", f"={P3}", "0.032% (0.025-0.041)", "PDB_Input"),
    ("PDB: non-centro, non-Sohncke", f"={pdb_ref('Noncentro_nonSohncke')}", f"={P3}", "0.001% (0.0005-0.004)", "PDB_Input"),
    ("COD biogenic: non-centrosymmetric", f"={cod_ref('Biogenic','sohncke')}+{cod_ref('Biogenic','noncentro_nonsohncke')}", f"={cod_ref('Biogenic','entries')}-{cod_ref('Biogenic','no_space_group')}", "0 of 14 (0-21.5)", "COD_Input"),
    ("COD geogenic: non-centrosymmetric", f"={cod_ref('Geogenic_or_unspecified','sohncke')}+{cod_ref('Geogenic_or_unspecified','noncentro_nonsohncke')}", f"={cod_ref('Geogenic_or_unspecified','entries')}-{cod_ref('Geogenic_or_unspecified','no_space_group')}", "11 of 245 with a space group", "COD_Input"),
    ("COD synthetic: non-centrosymmetric", f"={cod_ref('Synthetic','sohncke')}+{cod_ref('Synthetic','noncentro_nonsohncke')}", f"={cod_ref('Synthetic','entries')}-{cod_ref('Synthetic','no_space_group')}", "16 of 93", "COD_Input"),
]
for i, (qn, k, n, mv, src) in enumerate(items, 5):
    ws.cell(row=i, column=1, value=qn).font = BLACK
    ws.cell(row=i, column=2, value=k).font = GREEN
    ws.cell(row=i, column=3, value=n).font = GREEN
    ws.cell(row=i, column=4, value=f"=B{i}/C{i}")
    ws.cell(row=i, column=5, value=f"=MAX(0,(D{i}+$B$2^2/(2*C{i})-$B$2*SQRT(D{i}*(1-D{i})/C{i}+$B$2^2/(4*C{i}^2)))/(1+$B$2^2/C{i}))")
    ws.cell(row=i, column=6, value=f"=(D{i}+$B$2^2/(2*C{i})+$B$2*SQRT(D{i}*(1-D{i})/C{i}+$B$2^2/(4*C{i}^2)))/(1+$B$2^2/C{i})")
    ws.cell(row=i, column=7, value=f"=IF(B{i}=0,0,BETAINV(0.025,B{i},C{i}-B{i}+1))")
    ws.cell(row=i, column=8, value=f"=IF(B{i}=C{i},1,BETAINV(0.975,B{i}+1,C{i}-B{i}))")
    ws.cell(row=i, column=9, value=mv).font = BLUE
    ws.cell(row=i, column=10, value=src).font = BLACK
    for j in range(4, 9):
        ws.cell(row=i, column=j).number_format = "0.0000%" if i in (15, 16) else "0.000%"; ws.cell(row=i, column=j).font = BLACK
    for j in range(1, 11):
        ws.cell(row=i, column=j).border = BOX
last = 4 + len(items)
r0 = last + 2
ws.cell(row=r0, column=1, value="Effect sizes (Cohen's h)").font = BOLD
header(ws, r0 + 1, ["Comparison", "p1", "p2", "Cohen's h", "Manuscript value (R2)"])
eff = [("Proteins (30% clusters) vs biominerals, Sohncke", "=D6", "=D7", "2.50"),
       ("Biominerals vs 10% background (Avnir, 2024)", "=D7", 0.10, "-0.04")]
for i, (qn, p1, p2, mv) in enumerate(eff, r0 + 2):
    ws.cell(row=i, column=1, value=qn).font = BLACK
    ws.cell(row=i, column=2, value=p1).font = BLACK
    c = ws.cell(row=i, column=3, value=p2); c.font = BLUE if isinstance(p2, float) else BLACK
    ws.cell(row=i, column=4, value=f"=2*ASIN(SQRT(B{i}))-2*ASIN(SQRT(C{i}))").number_format = "0.00"
    ws.cell(row=i, column=5, value=mv).font = BLUE
    for j in (2, 3):
        ws.cell(row=i, column=j).number_format = "0.000%"
ws.cell(row=r0 + 3, column=3).comment = Comment(
    "Background Sohncke share for all mineral species, about 10% (Avnir, 2024, Minerals 14, 995). The DOI resolves at Crossref; "
    "the value was quoted in the review report and not re-read in the paper. Change it here to see the effect on h.", "Claude")
widths(ws, [44, 10, 10, 11, 12, 12, 16, 16, 24, 14])
ws.freeze_panes = "B5"

# ------------------------------------------------------------------ Consistency checks (live)
ws = wb.create_sheet("Consistency_Checks")
ws.cell(row=1, column=1, value="Live consistency checks on the manuscript's own numbers").font = TITLE
header(ws, 3, ["Check", "Expected", "Computed", "Result", "Note"])
cs = [("PDB classes sum to total", 206458, f"={P3}+{pdb_ref('Unparsed')}", ""),
      ("Centrosymmetric breakdown sums to class total", f"={pdb_ref('Centrosymmetric')}",
       "=" + "+".join(pdb_ref(x) for x in ["P-1", "P21/c", "C2/c", "P21/n", "I41/a", "R-3:H", "P-3", "Pbca"]), ""),
      ("Crystal systems sum to parsed entries", f"={P3}",
       "=" + "+".join(pdb_ref(x) for x in ["Orthorhombic", "Monoclinic", "Tetragonal", "Trigonal", "Hexagonal", "Triclinic", "Cubic"]), "Unparsed entries excluded"),
      ("Triclinic minus P-1 equals P1", f"={pdb_ref('P1')}", f"={pdb_ref('Triclinic')}-{pdb_ref('P-1')}", "Cross-check of two independent tables"),
      ("Dedup classes sum to 23,658", 23658, f"={D3}", ""),
      ("Biominerals with agreed space group (R2: 23)", 23, f"={BMROW['Phases']}", "27 rows - 3 amorphous - vaterite. First submission said 22 (miscount), first revision 21"),
      ("Centrosymmetric biominerals (R2: 17)", 17, f"={BMROW['Centrosymmetric']}", "16 in the first revision + calcium carbonate hemihydrate"),
      ("Sohncke biominerals (R2: 2)", 2, f"={BMROW['Sohncke']}", "Monohydrocalcite and bassanite"),
      ("Polar biominerals (R2: 6)", 6, f"={BMROW['Polar (pyroelectric-allowed)']}", "4 polar achiral phases + monohydrocalcite (P31) + bassanite (I2)"),
      ("COD biogenic classes sum to entries", f"={cod_ref('Biogenic','entries')}", f"={cod_ref('Biogenic','sohncke')}+{cod_ref('Biogenic','noncentro_nonsohncke')}+{cod_ref('Biogenic','centrosymmetric')}+{cod_ref('Biogenic','no_space_group')}", "classes plus entries without a space group"),
      ("COD geogenic classes sum to entries", f"={cod_ref('Geogenic_or_unspecified','entries')}", f"={cod_ref('Geogenic_or_unspecified','sohncke')}+{cod_ref('Geogenic_or_unspecified','noncentro_nonsohncke')}+{cod_ref('Geogenic_or_unspecified','centrosymmetric')}+{cod_ref('Geogenic_or_unspecified','no_space_group')}", "classes plus entries without a space group"),
      ("COD synthetic classes sum to entries", f"={cod_ref('Synthetic','entries')}", f"={cod_ref('Synthetic','sohncke')}+{cod_ref('Synthetic','noncentro_nonsohncke')}+{cod_ref('Synthetic','centrosymmetric')}+{cod_ref('Synthetic','no_space_group')}", "classes plus entries without a space group"),
      ("COD total entries = 353", 353, f"={cod_ref('Biogenic','entries')}+{cod_ref('Geogenic_or_unspecified','entries')}+{cod_ref('Synthetic','entries')}", ""),
      ]
for i, (lab, e, c, note) in enumerate(cs, 4):
    ws.cell(row=i, column=1, value=lab).font = BLACK
    ce = ws.cell(row=i, column=2, value=e); ce.font = BLUE if isinstance(e, int) else GREEN
    ws.cell(row=i, column=3, value=c).font = GREEN
    ws.cell(row=i, column=4, value=f'=IF(B{i}=C{i},"PASS","FAIL")').font = BOLD
    ws.cell(row=i, column=5, value=note).font = BLACK
    for j in range(1, 6):
        ws.cell(row=i, column=j).border = BOX
    ws.cell(row=i, column=2).number_format = "#,##0"; ws.cell(row=i, column=3).number_format = "#,##0"
end = 3 + len(cs)
ws.conditional_formatting.add(f"D4:D{end}", CellIsRule(operator="equal", formula=['"PASS"'], fill=PASS))
ws.conditional_formatting.add(f"D4:D{end}", CellIsRule(operator="equal", formula=['"FAIL"'], fill=FAIL))
ws.cell(row=end + 2, column=1, value="Script-level checks (chiral_validation.py, incl. gemmi counts of the 230 space groups and the review report's numbers)").font = BOLD
sc = pd.read_csv(OUT / "consistency_checks.csv")
header(ws, end + 3, list(sc.columns))
for i, row in enumerate(sc.itertuples(index=False), end + 4):
    for j, v in enumerate(row, 1):
        c = ws.cell(row=i, column=j, value=plain(v)); c.font = BLACK; c.border = BOX
    ws.cell(row=i, column=4).fill = PASS if row.result == "PASS" else FAIL
widths(ws, [70, 26, 26, 10, 70])

# ------------------------------------------------------------------ script outputs
ht = pd.read_csv(OUT / "hypothesis_tests.csv")
ws, r = df_sheet("Hypothesis_Tests", ht, [62, 13, 26, 14, 20, 70, 12, 12], title="Hypothesis tests (computed by chiral_validation.py)",
                 note="Exact p values. family = exploratory: Holm-adjusted together (three tests). family = descriptive: reported to size a contrast, not adjusted.")
for i in range(r + 1, r + 1 + len(ht)):
    for j in (col(ht, "p_value"), col(ht, "p_holm")):
        c = ws[f"{j}{i}"]
        if isinstance(c.value, (int, float)):
            c.number_format = "0.00E+00" if c.value < 1e-3 else "0.0000"
sens = pd.read_csv(OUT / "sensitivity_scenarios.csv")
ws, r = df_sheet("Sensitivity", sens, [52, 9, 9, 12, 12, 10, 10, 10, 10, 8, 11, 11, 11, 11, 60],
                 title="Sensitivity of biomineral counts to disputed phases and to the assumed background rate",
                 note="binomial_p_vs_Xpct: exact two-sided binomial test of the Sohncke count against an assumed background of X% Sohncke species among all minerals.")
for i in range(r + 1, r + 1 + len(sens)):
    for c in ("sohncke_share", "sohncke_wilson_lo", "sohncke_wilson_hi", "noninversion_share"):
        ws[f"{col(sens, c)}{i}"].number_format = "0.0%"
    for c in [x for x in sens.columns if x.startswith("binomial_p")]:
        ws[f"{col(sens, c)}{i}"].number_format = "0.000"
pw = pd.read_csv(OUT / "power_analysis.csv")
ws, r = df_sheet("Power", pw, [80, 22, 10, 10], title="Power and sample size (alpha = 0.05, two-sided)")
for i in range(r + 1, r + 1 + len(pw)):
    ws.cell(row=i, column=3).number_format = "0.00"; ws.cell(row=i, column=4).number_format = "0.00"

# ------------------------------------------------------------------ property map (Table 4)
t4 = pd.read_csv(OUT / "table4_property_map.csv")
ws, r = df_sheet("Property_Map", t4, [42, 40, 12, 10, 10, 10, 10, 10, 10, 10, 70],
                 title="Table 4 - symmetry-allowed properties of protein crystals (PDB entries) and curated biominerals (phases)",
                 note="Written by chiral_validation.py. Kleinman symmetry removes point groups 422 and 622 from the SHG-allowed set (432 is already excluded).")
for i in range(r + 1, r + 1 + len(t4)):
    for c in ("pdb_share", "biomineral_share", "biomineral_wilson_lo", "biomineral_wilson_hi"):
        ws[f"{col(t4, c)}{i}"].number_format = "0.0%"
    ws[f"{col(t4, 'pdb_entries')}{i}"].number_format = "#,##0"; ws[f"{col(t4, 'pdb_n')}{i}"].number_format = "#,##0"

# ------------------------------------------------------------------ PDB per group / per point group / non-Sohncke entries
t = pd.read_csv(OUT / "pdb_per_group_with_properties.csv").sort_values("count", ascending=False)
df_sheet("PDB_PerGroup", t, [8, 14, 8, 14, 22, 12, 10, 10, 10, 10, 10, 14, 10],
         title="PDB protein-containing X-ray entries per space group (RCSB, 30 Nov 2026) with symmetry-allowed properties")
df_sheet("PDB_PointGroups", pd.read_csv(OUT / "pdb_point_group_counts.csv"), [14, 12],
         title="PDB protein-containing X-ray entries per point group")
ns_file = OUT / "non_sohncke_pdb_entries.csv"
if ns_file.exists():
    nsd = pd.read_csv(ns_file).fillna("")
    ws, r = df_sheet("NonSohncke_PDB", nsd, [8, 12, 22, 44, 40, 30, 12, 10, 10, 26, 22, 70, 40, 34, 40, 90],
                     title="PDB protein X-ray entries outside the Sohncke groups, classified from deposition metadata (Supplementary Table S2)",
                     note="class_from_metadata is assigned by chiral_validation.py from the deposited title, keywords and entity types. class_final adds the follow-up of three entries (01_input/non_sohncke_pdb_manual_review.csv); yellow cells are inferred, not stated by the depositors.")
    for i in range(r + 1, r + 1 + len(nsd)):
        c = ws[f"{col(nsd, 'class_final')}{i}"]
        if "inferred" in str(c.value).lower() or "no statement" in str(c.value).lower():
            c.fill = YELLOW
    n0, n1 = r + 1, r + len(nsd); L = col(nsd, "class_final")
    ws.cell(row=n1 + 2, column=1, value="Counts").font = BOLD
    for k, lab in enumerate(sorted(nsd.class_final.unique())):
        ws.cell(row=n1 + 3 + k, column=3, value=lab).font = BLACK
        ws.cell(row=n1 + 3 + k, column=4, value=f'=COUNTIF({L}{n0}:{L}{n1},"{lab}")').font = BLACK
else:
    ws = wb.create_sheet("NonSohncke_PDB")
    ws.cell(row=1, column=1, value="PDB protein X-ray entries outside the Sohncke groups (review comment M9)").font = TITLE
    c = ws.cell(row=3, column=1, value="Not yet built. Run 02_scripts/classify_non_sohncke_pdb.py on a computer with internet access, "
                                       "then chiral_validation.py and build_workbook.py.")
    c.fill = YELLOW; c.alignment = WRAP; c.font = BLACK
    widths(ws, [120])
sg = pd.read_csv(OUT / "space_groups_230_properties.csv")
df_sheet("SpaceGroups_230", sg, [8, 16, 8, 14, 22, 12, 12, 12, 10, 12, 12], title="All 230 space groups: class and symmetry-allowed properties (gemmi 0.7.5)")

# ------------------------------------------------------------------ systematic list (revision R3)
sysd = pd.read_csv(IN / "biominerals_systematic.csv")
sysc = pd.read_csv(OUT / "biominerals_systematic_with_properties.csv")[["phase", "cls", "point_group", "polar_pyroelectric", "piezoelectric_allowed", "optical_activity_allowed", "in_core_set", "rruff_modal_sg_number", "rruff_records"]]
sysd = sysd.merge(sysc, on="phase", how="left").drop(columns=["core_phase"])
sysd = sysd[["list_row", "list_source", "heading_in_list", "name_as_printed", "phase", "decision", "reason", "sg_symbol", "sg_number", "cls", "point_group",
             "polar_pyroelectric", "piezoelectric_allowed", "optical_activity_allowed", "in_core_set", "rruff_modal_sg_number", "rruff_records", "structure_source"]].fillna("")
ws, r = df_sheet("Biominerals_Systematic", sysd, [7, 26, 24, 34, 30, 12, 60, 14, 8, 22, 9, 9, 9, 9, 9, 10, 34, 90],
                 title="Full biomineral list: every entry of Weiner & Dove (2003), Table 1, plus the two phases recognised later (input 01_input/biominerals_systematic.csv; classes by chiral_validation.py)")
for row in ws.iter_rows(min_row=3):
    if str(row[5].value) == "classified" and str(row[9].value) == "Sohncke":
        for c in row[:10]: c.fill = WARN
df_sheet("List_By_Group", pd.read_csv(OUT / "biominerals_systematic_by_group.csv"), [32, 10, 22, 16, 9], title="Full list: space-group classes by group heading of the published list")
bgc = pd.read_csv(IN / "rruff_ima_species_class_counts.csv"); bgc["share_of_species"] = (bgc.species / bgc.species_with_space_group).round(4)
ws, r = df_sheet("Mineral_Background", bgc[["record_filter", "rule", "cls", "species", "species_with_space_group", "share_of_species", "records_used", "source"]], [18, 26, 32, 10, 14, 12, 12, 90],
                 title="All IMA-approved mineral species with a space group: classes counted from the RRUFF IMA Mineral List (inputs; see 02_scripts/rruff_ima_aggregate_in_browser.js)")
cv = pd.read_csv(IN / "rruff_ima_coverage.csv")
ws.cell(row=r + len(bgc) + 3, column=1, value="Coverage").font = BOLD
for i, row in enumerate(cv.itertuples(index=False), r + len(bgc) + 4):
    ws.cell(row=i, column=2, value=row[0]).font = BLACK; ws.cell(row=i, column=4, value=int(row[1])).font = BLACK
df_sheet("Background_Compared", pd.read_csv(OUT / "background_all_minerals.csv").round(4), [34, 14, 16, 14, 14, 22, 22], title="Biominerals (full list) against all minerals")
df_sheet("RRUFF_Crosscheck", pd.read_csv(IN / "rruff_biomineral_crosscheck.csv"), [20, 60, 10, 14, 90], title="Cell-parameter records of each biomineral phase in the RRUFF IMA Mineral List, by space-group number")
df_sheet("Bayes_Sohncke", pd.read_csv(OUT / "bayes_sohncke_share.csv").round(4), [22, 9, 6, 16, 12, 12, 22, 20, 20, 20, 24, 16, 24],
         title="Sohncke share of biominerals: posterior under a Jeffreys Beta(0.5, 0.5) prior")

for nm_, f_, w_, t_ in [("Original_Outputs", "original_outputs_check.csv", [44, 90], "Facts read from the files of the first analysis (06_original_scripts); the PASS/FAIL comparisons are in Consistency_Checks"),
                        ("COD_By_Class", "cod_origin_by_class_from_labelled_entries.csv", [26, 10, 10, 10, 22, 16, 16], "COD entries by origin and class, counted from cod_biomineral_entries_labelled.csv (theoretical entries removed)")]:
    if (OUT / f_).exists():
        df_sheet(nm_, pd.read_csv(OUT / f_), w_, title=t_)

wb.save(DEST)
print("saved", DEST.name, "with", len(wb.sheetnames), "sheets")
