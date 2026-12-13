#!/usr/bin/env python3
"""
chiral_validation.py - statistics, symmetry-property audit and Figures 1-4 for
"Chiral molecules, achiral space groups: a symmetry audit of protein crystals
and biominerals" (Kamaraj). Revision R3, 13 December 2026.

Reads every number from ../01_input and writes every result to ../03_output.
Nothing is typed in by hand inside the analysis: if an input changes, rerun.

Usage:  python chiral_validation.py            (from the 02_scripts folder)
Needs:  python>=3.10, numpy, scipy, statsmodels, pandas, gemmi>=0.7, matplotlib

Changes in R3 (13 Dec 2026)
  M7     every row of the published list of biogenic minerals (Weiner & Dove,
         2003, Table 1) gets a decision in 01_input/biominerals_systematic.csv;
         the 40 phases with a space group are the main biomineral set and the
         23 curated phases are a subset ("core set") used as a sensitivity case.
  M9     three entries without a statement in their metadata were followed up
         (01_input/non_sohncke_pdb_manual_review.csv).
  stats  Jeffreys posterior for the Sohncke share; selection check (core set
         against the rest of the list); scenarios E0-E8; power for n = 40.

Changes in R2 (after the review report of 12 Dec 2026)
  M1/M2  bassanite (I2) and calcium carbonate hemihydrate (P21/c) are rows of
         01_input/biominerals_curated.csv -> 23 phases with a space group.
  M3     monohydrocalcite is counted in its ordered structure P31 (No. 144);
         the P3121 subcell is a sensitivity scenario.
  M4     piezoelectricity and SHG are separate columns; SHG is also given under
         Kleinman symmetry (point groups 422 and 622 then have no SHG, like 432).
  M8     entry-level COD tests are labelled descriptive (12 of 14 biogenic
         entries come from one study); a study-level count is reported.
  M9     the PDB entries outside the Sohncke groups are classified from their
         deposition metadata (01_input/non_sohncke_pdb_entries_raw.csv).
  minor  the Holm family holds only the exploratory mineral tests;
         Figures 1-4 are all drawn here (labels, intervals, panel letters).
"""
from __future__ import annotations
import json, math, itertools, platform, sys
from pathlib import Path
import numpy as np, pandas as pd
import scipy
from scipy import stats
import statsmodels
from statsmodels.stats.proportion import proportion_confint
from statsmodels.stats.multitest import multipletests
import gemmi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Patch

ROOT = Path(__file__).resolve().parents[1]
IN, OUT = ROOT / "01_input", ROOT / "03_output"
OUT.mkdir(exist_ok=True)
ALPHA = 0.05
BACKGROUND = 0.10            # Sohncke share of all mineral species (Avnir, 2024)
rows_stats: list[dict] = []
rows_checks: list[dict] = []
FIG_HOOK = globals().get("FIG_HOOK")   # optional callback(fig, file_name, width_in) used for layout checks

# ----------------------------------------------------------------------------
# Symmetry-property rules (point-group level; standard tensor-symmetry results)
# ----------------------------------------------------------------------------
POLAR = {"1", "2", "m", "mm2", "4", "4mm", "3", "3m", "6", "6mm"}          # pyroelectric-allowed
GYROTROPIC = {"1", "2", "3", "4", "6", "222", "32", "422", "622", "23", "432",
              "m", "mm2", "-4", "-42m"}                                    # optical activity allowed
CHIRAL_PG = {"1", "2", "3", "4", "6", "222", "32", "422", "622", "23", "432"}
KLEINMAN_SILENT = {"422", "622"}   # d14 = -d25 is the only SHG term; Kleinman symmetry forces it to zero


def sg_props(number: int) -> dict:
    sg = gemmi.find_spacegroup_by_number(int(number))
    pg = sg.point_group_hm().replace(" ", "")
    centro = sg.is_centrosymmetric()
    sohncke = sg.is_sohncke()
    piezo = (not centro) and pg != "432"   # third-rank polar tensor vanishes in 432
    return dict(sg_number=sg.number, sg_hm=sg.hm, point_group=pg,
                crystal_system=sg.crystal_system_str(),
                cls=("Sohncke" if sohncke else "Centrosymmetric" if centro
                     else "Noncentro_nonSohncke"),
                enantiomorphic=sg.is_enantiomorphic(),
                polar_pyroelectric=pg in POLAR,
                piezoelectric_allowed=piezo,
                shg_allowed=piezo,                                   # general symmetry: same tensor form as piezoelectricity
                shg_kleinman_allowed=piezo and pg not in KLEINMAN_SILENT,   # non-resonant limit (Kleinman, 1962)
                optical_activity_allowed=pg in GYROTROPIC)


def wilson(k, n):
    lo, hi = proportion_confint(k, n, alpha=ALPHA, method="wilson")
    return max(0.0, lo), min(1.0, hi)


def cp(k, n):
    lo, hi = proportion_confint(k, n, alpha=ALPHA, method="beta")
    return lo, hi


def cohen_h(p1, p2):
    return 2 * math.asin(math.sqrt(p1)) - 2 * math.asin(math.sqrt(p2))


def add_prop(label, k, n, note=""):
    wl, wh = wilson(k, n); cl, ch = cp(k, n)
    rows_stats.append(dict(analysis="proportion", label=label, k=k, n=n,
                           estimate=k / n, wilson_lo=wl, wilson_hi=wh,
                           clopper_pearson_lo=cl, clopper_pearson_hi=ch, note=note))


def check(name, expected, observed, note=""):
    ok = (abs(expected - observed) < 1e-9) if isinstance(expected, (int, float)) else expected == observed
    rows_checks.append(dict(check=name, expected=expected, observed=observed,
                            result="PASS" if ok else "FAIL", note=note))

# ----------------------------------------------------------------------------
# 0. 230 space groups: class counts (gemmi) -> reference table
# ----------------------------------------------------------------------------
sg_table = pd.DataFrame([sg_props(n) for n in range(1, 231)])
sg_table.to_csv(OUT / "space_groups_230_properties.csv", index=False)
cnt = sg_table.cls.value_counts().to_dict()
check("Sohncke groups = 65", 65, cnt.get("Sohncke", 0))
check("Centrosymmetric groups = 92", 92, cnt.get("Centrosymmetric", 0))
check("Non-centro non-Sohncke groups = 73", 73, cnt.get("Noncentro_nonSohncke", 0))
check("Enantiomorphic groups = 22", 22, int(sg_table.enantiomorphic.sum()))
check("Point groups 422, 622 and 432 are Sohncke but 432 is not piezoelectric-allowed", 0,
      int(sg_table.loc[sg_table.point_group == "432", "piezoelectric_allowed"].sum()))

# ----------------------------------------------------------------------------
# 1. PDB: internal consistency and proportions
# ----------------------------------------------------------------------------
pdb = pd.read_csv(IN / "pdb_counts_reported.csv")
A = pdb[pdb.dataset == "all_entries"].set_index("item")["count"]
D = pdb[pdb.dataset == "dedup_30pct"].set_index("item")["count"]
total = int(A[["Sohncke", "Centrosymmetric", "Noncentro_nonSohncke", "Unparsed"]].sum())
parsed = total - int(A["Unparsed"])
check("PDB classes sum to 206,458", 206458, total)
cs = pdb[(pdb.dataset == "all_entries") & (pdb.type == "centro_group")]["count"].sum()
check("Centrosymmetric breakdown sums to 66", int(A["Centrosymmetric"]), int(cs))
xs = pdb[(pdb.dataset == "all_entries") & (pdb.type == "crystal_system")]["count"].sum()
check("Crystal systems sum to parsed entries (206,456)", parsed, int(xs),
      "Crystal-system table excludes the 2 unparsed entries")
check("Triclinic - P-1 = P1 count", int(A["P1"]), int(A["Triclinic"] - A["P-1"]),
      "Cross-check between two independent tables in the manuscript")
for g in ["P212121", "P21", "C2", "C2221", "P21212", "P1"]:
    rows_stats.append(dict(analysis="share", label=f"PDB {g}", k=int(A[g]), n=total,
                           estimate=A[g] / total))
add_prop("PDB all entries: Sohncke (unparsed excluded)", int(A["Sohncke"]), parsed)
add_prop("PDB all entries: centrosymmetric", int(A["Centrosymmetric"]), parsed)
add_prop("PDB all entries: non-centro non-Sohncke", int(A["Noncentro_nonSohncke"]), parsed)
add_prop("PDB all entries: any improper symmetry", int(A["Centrosymmetric"] + A["Noncentro_nonSohncke"]), parsed)
nd = int(D.sum())
check("Dedup classes sum to 23,658", 23658, nd)
add_prop("PDB 30% clusters: Sohncke", int(D["Sohncke"]), nd)

# Exact property counts from per-space-group PDB counts (fetch_original_data.py)
per_group = IN / "pdb_per_group_counts.csv"
if not per_group.exists():
    sys.exit("01_input/pdb_per_group_counts.csv is missing - run fetch_original_data.py first")
pg = pd.read_csv(per_group)              # columns: symbol,count
props, skipped = [], []
for s, c in zip(pg.symbol, pg["count"]):
    try:
        g = gemmi.find_spacegroup_by_name(str(s))
    except Exception:
        g = None
    if g is None:
        skipped.append((s, int(c)))
        print(f"  skipped unparsable symbol: {s!r} ({c} entries)")
        continue
    p = sg_props(g.number); p["symbol_in_pdb"] = s; p["count"] = int(c); props.append(p)
pp = pd.DataFrame(props)
pp.to_csv(OUT / "pdb_per_group_with_properties.csv", index=False)
n_exact = int(pp["count"].sum())
check("Per-group file: parsed entries = 206,456", parsed, n_exact, "Unparsable symbol(s) excluded, as in Table 1")
check("Per-group file: unparsed entries = 2 (C 4 21 2)", int(A["Unparsed"]), sum(c for _, c in skipped))
for cls_ in ["Sohncke", "Centrosymmetric", "Noncentro_nonSohncke"]:
    check(f"Per-group file reproduces Table 1: {cls_}", int(A[cls_]), int(pp.loc[pp.cls == cls_, "count"].sum()))
for sys_ in ["Orthorhombic", "Monoclinic", "Tetragonal", "Trigonal", "Hexagonal", "Triclinic", "Cubic"]:
    got = int(pp.loc[pp.crystal_system.str.lower() == sys_.lower(), "count"].sum())
    check(f"Per-group file reproduces crystal system: {sys_}", int(A[sys_]), got,
          "Trigonal/hexagonal split depends on how R groups are assigned" if sys_ in ("Trigonal", "Hexagonal") else "")
check("Per-group file reproduces enantiomorphic Sohncke total", int(A["Enantiomorphic_Sohncke"]), int(pp.loc[pp.enantiomorphic, "count"].sum()))
by_pg = pp.groupby("point_group")["count"].sum().sort_values(ascending=False)
by_pg.rename("entries").to_csv(OUT / "pdb_point_group_counts.csv")
check("PDB entries in point group 422 (review report: 19,488)", 19488, int(by_pg.get("422", 0)))
check("PDB entries in point group 622 (review report: 8,494)", 8494, int(by_pg.get("622", 0)))
check("PDB entries in point group 432 (manuscript: 1,648)", 1648, int(by_pg.get("432", 0)))
PROP_COLS = ["optical_activity_allowed", "piezoelectric_allowed", "shg_allowed", "shg_kleinman_allowed",
             "polar_pyroelectric", "enantiomorphic"]
EXACT = {}
for col in PROP_COLS:
    EXACT[col] = int(pp.loc[pp[col], "count"].sum())
    add_prop(f"PDB EXACT {col}", EXACT[col], n_exact)
check("PDB SHG-allowed under Kleinman symmetry (review report: 176,760)", 176760, EXACT["shg_kleinman_allowed"])
check("Piezo-allowed = Sohncke + 3 non-Sohncke non-centro - 432", int(A["Sohncke"]) + int(A["Noncentro_nonSohncke"]) - int(by_pg.get("432", 0)),
      EXACT["piezoelectric_allowed"], "All three non-Sohncke non-centrosymmetric entries are piezoelectric-allowed")

# ----------------------------------------------------------------------------
# 1b. PDB entries outside the Sohncke groups, classified from their deposition
#     metadata (table downloaded by classify_non_sohncke_pdb.py)
# ----------------------------------------------------------------------------
NS_COUNTS = {}; NS_FINAL = {}
ns_raw = IN / "non_sohncke_pdb_entries_raw.csv"
if ns_raw.exists():
    ns = pd.read_csv(ns_raw).fillna("")
    T_RACEMIC = r"racem|\brac-|heterochiral"
    T_DESIGN = r"symmetric peptide design|mixed chirality|designed macrocycle"
    def ns_class(r):
        if r.space_group_class == "Invalid symbol":
            return "Sohncke group in a non-standard setting"
        if pd.Series([r.title]).str.contains(T_RACEMIC, case=False, regex=True).iloc[0]:
            return "Racemic, quasi-racemic or heterochiral (title)"
        if pd.Series([r.title]).str.contains(T_DESIGN, case=False, regex=True).iloc[0]:
            return "Designed peptide with internal symmetry or mixed chirality"
        if str(r.proposed_class).startswith("racemic"):
            return "Racemic (keywords)"
        if int(r.longest_protein_chain) < 20:
            return "Short peptide, no statement"
        return "No statement: inspect"
    ns["class_from_metadata"] = [ns_class(r) for r in ns.itertuples()]
    ns["basis"] = "deposited title, keywords and entity types; entry not opened"
    mr = IN / "non_sohncke_pdb_manual_review.csv"   # entries followed up by hand (primary citation, companion entries)
    if mr.exists():
        rev = pd.read_csv(mr).fillna("").set_index("pdb_id")
        hit = ns.pdb_id.isin(rev.index)
        ns.loc[hit, "final_class"] = ns.loc[hit, "pdb_id"].map(rev.final_class)
        ns.loc[hit, "checked_by"] = ns.loc[hit, "pdb_id"].map(rev.checked_by)
        ns.loc[hit, "comment"] = ns.loc[hit, "pdb_id"].map(rev.basis + " Source: " + rev.source + ", doi " + rev.doi)
    ns["class_final"] = np.where(ns.final_class.astype(str).str.len() > 0, ns.final_class, ns.class_from_metadata)
    keep = ["pdb_id", "space_group", "space_group_class", "class_from_metadata", "class_final", "basis", "release_date", "resolution_A",
            "longest_protein_chain", "entity_types", "keywords", "title", "entity_descriptions", "final_class", "checked_by", "comment"]
    ns = ns[keep].sort_values(["space_group_class", "class_from_metadata", "space_group", "pdb_id"])
    ns.to_csv(OUT / "non_sohncke_pdb_entries.csv", index=False)
    NS_COUNTS = ns.class_from_metadata.value_counts().to_dict()
    ns_cls = ns.space_group_class.value_counts().to_dict()
    check("Non-Sohncke table: centrosymmetric entries = 66", int(A["Centrosymmetric"]), int(ns_cls.get("Centrosymmetric", 0)))
    check("Non-Sohncke table: non-centro non-Sohncke entries = 3", int(A["Noncentro_nonSohncke"]), int(ns_cls.get("Noncentro_nonSohncke", 0)))
    check("Non-Sohncke table: entries with the unparsed symbol = 2", int(A["Unparsed"]), int(ns_cls.get("Invalid symbol", 0)))
    per_sym = pg.set_index("symbol")["count"]
    check("Non-Sohncke table: per-symbol counts equal the per-space-group file", True,
          all(int(per_sym.get(sym, -1)) == int(n) for sym, n in ns.space_group.value_counts().items()))
    check("Non-Sohncke table: all entries released by the snapshot date (30 Nov 2026)", True, bool((ns.release_date <= "2026-11-30").all()))
    n_nonS = int((ns.space_group_class != "Invalid symbol").sum())
    for lab, k in NS_COUNTS.items():
        if lab != "Sohncke group in a non-standard setting":
            rows_stats.append(dict(analysis="share", label=f"PDB non-Sohncke entries: {lab}", k=int(k), n=n_nonS, estimate=k / n_nonS))
    NS_FINAL = ns.loc[ns.space_group_class != "Invalid symbol", "class_final"].value_counts().to_dict()
    for lab, k in NS_FINAL.items():
        rows_stats.append(dict(analysis="share", label=f"PDB non-Sohncke entries, after follow-up: {lab}", k=int(k), n=n_nonS, estimate=k / n_nonS))
    check("Non-Sohncke table: no entry is left without an explanation after the follow-up", 0,
          int(ns.class_final.isin(["No statement: inspect", "Short peptide, no statement"]).sum()),
          "5X3N and 6JV8 are inferred, not stated: see the comment column")

# ----------------------------------------------------------------------------
# 2. Biominerals: recount from the table itself
# ----------------------------------------------------------------------------
bm = pd.read_csv(IN / "biominerals_curated.csv")
cr = bm[bm.status.isin(["crystalline", "crystalline_model"])].copy()
props = pd.DataFrame([sg_props(n) for n in cr.sg_number])
cr = pd.concat([cr.reset_index(drop=True), props.drop(columns=["sg_number"])], axis=1)
cr.to_csv(OUT / "biominerals_with_symmetry_properties.csv", index=False)
n_bm = len(cr)
k_s = int((cr.cls == "Sohncke").sum()); k_c = int((cr.cls == "Centrosymmetric").sum())
k_n = int((cr.cls == "Noncentro_nonSohncke").sum())
check("Table 2 rows = 27 phases (25 + bassanite + calcium carbonate hemihydrate)", 27, len(bm))
check("Crystalline phases with agreed space group = 23", 23, n_bm,
      "27 rows - 3 amorphous - 1 vaterite. History: 22 as first submitted (miscount), 21 after the first revision, 23 with the two phases added in R2")
check("Centrosymmetric phases = 17", 17, k_c, "16 after the first revision + calcium carbonate hemihydrate")
check("Sohncke phases = 2 (monohydrocalcite, bassanite)", 2, k_s)
check("Sohncke phases are monohydrocalcite and bassanite", "Bassanite; Monohydrocalcite", "; ".join(sorted(cr.loc[cr.cls == "Sohncke", "phase"])))
add_prop("Biominerals: Sohncke", k_s, n_bm)
add_prop("Biominerals: centrosymmetric", k_c, n_bm)
add_prop("Biominerals: non-centro non-Sohncke (all polar)", k_n, n_bm)
add_prop("Biominerals: lacking inversion centre", k_s + k_n, n_bm)
BM_PROP = {}
for col in ["optical_activity_allowed", "piezoelectric_allowed", "shg_allowed", "shg_kleinman_allowed", "polar_pyroelectric", "enantiomorphic"]:
    BM_PROP[col] = int(cr[col].sum())
    add_prop(f"Biominerals: {col}", BM_PROP[col], n_bm,
             "; ".join(cr.loc[cr[col], "phase"]))
# earlier denominators, for transparency
add_prop("AS FIRST SUBMITTED (n=22): Sohncke", 1, 22, "Original numbers - superseded")
add_prop("FIRST REVISION (n=21): Sohncke", 1, 21, "Before bassanite and CCHH were added - superseded")

# ----------------------------------------------------------------------------
# 2b. Systematic list: every row of the published list of biogenic minerals
#     (Weiner & Dove, 2003, Table 1) with a decision, plus the two phases
#     recognised later.  The 23 phases above are the "core set" inside it.
# ----------------------------------------------------------------------------
sy = pd.read_csv(IN / "biominerals_systematic.csv")
sy["core_phase"] = sy.core_phase.fillna("")
sc = sy[sy.decision == "classified"].copy()
sprops = pd.DataFrame([sg_props(n) for n in sc.sg_number])
sc = pd.concat([sc.reset_index(drop=True), sprops.drop(columns=["sg_number"])], axis=1)
sc["in_core_set"] = sc.core_phase.ne("")
sc.to_csv(OUT / "biominerals_systematic_with_properties.csv", index=False)
in_list = sy.list_row.notna()
DEC = sy[in_list].decision.value_counts().to_dict()
check("Published list (Weiner & Dove 2003, Table 1) has 56 rows", 56, int(in_list.sum()))
check("Published list: decisions add up to 56 rows", 56, int(sum(DEC.values())), str(DEC))
check("Published list: 38 rows classified", 38, int(DEC.get("classified", 0)))
core_sg = cr.set_index("phase").sg_number.astype(int)
check("Systematic and curated tables give the same space group for every core phase", True,
      all(int(core_sg[r.core_phase]) == int(r.sg_number) for r in sc[sc.in_core_set].itertuples()))
n_ex = len(sc)
e_s = int((sc.cls == "Sohncke").sum()); e_c = int((sc.cls == "Centrosymmetric").sum()); e_n = int((sc.cls == "Noncentro_nonSohncke").sum())
check("Full list: phases with a space group = 40 (38 from the list + bassanite + CCHH)", 40, n_ex)
check("Full list: the 23 core phases are all included", 23, int(sc.in_core_set.sum()))
check("Full list: Sohncke phases are monohydrocalcite and bassanite", "Bassanite; Monohydrocalcite", "; ".join(sorted(sc.loc[sc.cls == "Sohncke", "phase"])))
check("Full list: classes sum to 40", n_ex, e_s + e_c + e_n)
add_prop("Full list (n=40): Sohncke", e_s, n_ex, "; ".join(sc.loc[sc.cls == "Sohncke", "phase"]))
add_prop("Full list (n=40): centrosymmetric", e_c, n_ex)
add_prop("Full list (n=40): non-centro non-Sohncke", e_n, n_ex, "; ".join(sc.loc[sc.cls == "Noncentro_nonSohncke", "phase"]))
add_prop("Full list (n=40): lacking inversion centre", e_s + e_n, n_ex)
EX_PROP = {}
for col in ["optical_activity_allowed", "piezoelectric_allowed", "shg_allowed", "shg_kleinman_allowed", "polar_pyroelectric", "enantiomorphic"]:
    EX_PROP[col] = int(sc[col].sum())
    add_prop(f"Full list (n=40): {col}", EX_PROP[col], n_ex, "; ".join(sc.loc[sc[col], "phase"]))
pub = sc[sc.list_row.notna()]; rest = sc[~sc.in_core_set]
add_prop(f"Published list only (n={len(pub)}): Sohncke", int((pub.cls == "Sohncke").sum()), len(pub))
add_prop(f"Phases outside the core set (n={len(rest)}): Sohncke", int((rest.cls == "Sohncke").sum()), len(rest))
add_prop(f"Phases outside the core set (n={len(rest)}): lacking inversion centre", int((rest.cls != "Centrosymmetric").sum()), len(rest),
         "; ".join(rest.loc[rest.cls != "Centrosymmetric", "phase"]))
grp = sc.assign(heading=sc.heading_in_list.fillna("").replace("", "added after 2003"))
by_grp = pd.crosstab(grp.heading, grp.cls).reindex(columns=["Sohncke", "Noncentro_nonSohncke", "Centrosymmetric"], fill_value=0)
by_grp["phases"] = by_grp.sum(axis=1)
by_grp.to_csv(OUT / "biominerals_systematic_by_group.csv")
# Bayesian summary of the Sohncke share (Jeffreys prior, Beta(0.5, 0.5)); background rates treated as fixed values
bay = []
for lab, k, n in [("Full list", e_s, n_ex), ("Core set", k_s, n_bm), ("Published list only", int((pub.cls == "Sohncke").sum()), len(pub))]:
    post = stats.beta(k + 0.5, n - k + 0.5)
    bay.append(dict(set=lab, sohncke=k, n=n, posterior_median=post.median(), cred_lo_95=post.ppf(0.025), cred_hi_95=post.ppf(0.975),
                    upper_bound_95_one_sided=post.ppf(0.95), prob_share_above_5pct=post.sf(0.05), prob_share_above_10pct=post.sf(0.10),
                    prob_share_above_20pct=post.sf(0.20), prior="Jeffreys Beta(0.5, 0.5)"))
pd.DataFrame(bay).to_csv(OUT / "bayes_sohncke_share.csv", index=False)

# ----------------------------------------------------------------------------
# 3. Hypothesis tests.  family = 'exploratory' (Holm-adjusted together) or
#    'descriptive' (reported to size a contrast; not part of the Holm family)
# ----------------------------------------------------------------------------
tests = []
# 3a proteins (dedup) vs biominerals, Sohncke share - descriptive (expected from first principles)
t = [[int(D["Sohncke"]), nd - int(D["Sohncke"])], [k_s, n_bm - k_s]]
_, p = stats.fisher_exact(t)
tests.append(dict(test="Fisher exact: Sohncke share, proteins (30% clusters) vs biominerals", family="descriptive",
                  table=str(t), p_value=p,
                  effect=f"Cohen h = {cohen_h(D['Sohncke']/nd, k_s/n_bm):.2f}",
                  note="Expected from first principles; shown to size the contrast only"))
# 3b biominerals vs ~10% of all mineral species (Avnir 2024)
b = stats.binomtest(k_s, n_bm, BACKGROUND, alternative="two-sided")
tests.append(dict(test="Exact binomial: Sohncke share of the core set (23 phases) vs 10% background", family="descriptive",
                  table=f"{k_s}/{n_bm} vs p0={BACKGROUND:.2f}", p_value=b.pvalue,
                  effect=f"Cohen h = {cohen_h(k_s/n_bm, BACKGROUND):.2f}",
                  note="Subset of the full list; main test of revision R2, kept as a sensitivity case"))
b = stats.binomtest(e_s, n_ex, BACKGROUND, alternative="two-sided")
tests.append(dict(test="Exact binomial: Sohncke share of the full list (40 phases) vs 10% background", family="exploratory",
                  table=f"{e_s}/{n_ex} vs p0={BACKGROUND:.2f}", p_value=b.pvalue,
                  effect=f"Cohen h = {cohen_h(e_s/n_ex, BACKGROUND):.2f}",
                  note="Background: about 600 Sohncke species, roughly 10% of minerals (Avnir, 2024)"))
t = [[int(D["Sohncke"]), nd - int(D["Sohncke"])], [e_s, n_ex - e_s]]
_, p = stats.fisher_exact(t)
tests.append(dict(test="Fisher exact: Sohncke share, proteins (30% clusters) vs full biomineral list", family="descriptive",
                  table=str(t), p_value=p, effect=f"Cohen h = {cohen_h(D['Sohncke']/nd, e_s/n_ex):.2f}",
                  note="Expected from first principles; shown to size the contrast only"))
core_, rest_ = sc[sc.in_core_set], sc[~sc.in_core_set]
for lab, f in [("Sohncke phases", lambda d: int((d.cls == "Sohncke").sum())), ("phases lacking an inversion centre", lambda d: int((d.cls != "Centrosymmetric").sum()))]:
    t = [[f(core_), len(core_) - f(core_)], [f(rest_), len(rest_) - f(rest_)]]
    odds, p = stats.fisher_exact(t)
    tests.append(dict(test=f"Fisher exact: {lab}, core set vs the other phases of the full list", family="descriptive",
                      table=str(t), p_value=p, effect=f"Cohen h = {cohen_h(t[0][0]/len(core_), t[1][0]/len(rest_)):.2f}",
                      note="Selection check: do the well-studied phases differ from the rest of the list?"))
# 3c COD biogenic vs geogenic / synthetic: non-centrosymmetric entries - descriptive (pseudo-replication)
cod = pd.read_csv(IN / "cod_origin_counts.csv").set_index("origin")
def nc(o): return int(cod.loc[o, "sohncke"] + cod.loc[o, "noncentro_nonsohncke"])
n_bio_studies = int(cod.loc["Biogenic", "independent_studies"])
for other in ["Geogenic_or_unspecified", "Synthetic"]:
    t = [[nc("Biogenic"), int(cod.loc["Biogenic", "entries"]) - nc("Biogenic")],
         [nc(other), int(cod.loc[other, "entries"]) - nc(other)]]
    _, p = stats.fisher_exact(t)
    tests.append(dict(test=f"Fisher exact: non-centro entries, biogenic vs {other}", family="descriptive",
                      table=str(t), p_value=p,
                      note=f"Entry level; the 14 biogenic entries come from {n_bio_studies} studies, so entries are not independent"))
for o in cod.index:
    check(f"COD {o}: classes sum to entries", int(cod.loc[o, "entries"]),
          int(cod.loc[o, ["sohncke", "noncentro_nonsohncke", "centrosymmetric"]].sum()))
check("COD total entries = 353", 353, int(cod["entries"].sum()))
add_prop("COD biogenic: non-centrosymmetric entries", nc("Biogenic"), int(cod.loc["Biogenic", "entries"]))
add_prop("COD geogenic or unspecified: non-centrosymmetric entries", nc("Geogenic_or_unspecified"), int(cod.loc["Geogenic_or_unspecified", "entries"]))
add_prop("COD synthetic: non-centrosymmetric entries", nc("Synthetic"), int(cod.loc["Synthetic", "entries"]))
add_prop("COD biogenic, STUDY level: studies with a non-centrosymmetric biogenic entry", 0, n_bio_studies,
         str(cod.loc["Biogenic", "independent_studies_note"]))

# 3d Mann-Whitney for enamel vs synthetic apatite (Wilson et al., 1999): exact, from the 16 COD cells
raw = IN / "enamel_cells_raw.csv"
if not raw.exists():
    sys.exit("01_input/enamel_cells_raw.csv is missing - run fetch_original_data.py first")
cells = pd.read_csv(raw)
enamel_summary = []
for ax in ["a", "c"]:
    e = cells.loc[cells.group == "enamel", f"{ax}_A"]; s = cells.loc[cells.group == "synthetic", f"{ax}_A"]
    res = stats.mannwhitneyu(e, s, alternative="two-sided", method="exact")
    d = 2 * res.statistic / (len(e) * len(s)) - 1
    tests.append(dict(test=f"Mann-Whitney exact ({ax} axis, enamel vs synthetic apatite)", family="exploratory",
                      table=f"n={len(e)},{len(s)}; U={res.statistic:.0f}",
                      p_value=res.pvalue, effect=f"Cliff delta = {d:.2f}",
                      note="Re-analysis of Wilson et al. (1999) cells stored in COD 9002213-9002228"))
    for grp, v in [("enamel", e), ("synthetic", s)]:
        enamel_summary.append(dict(axis=ax, group=grp, n=len(v), median_A=float(np.median(v)), min_A=float(v.min()), max_A=float(v.max())))
pd.DataFrame(enamel_summary).to_csv(OUT / "enamel_cell_summary_from_raw.csv", index=False)
# the lowest enamel a value is the only one inside the synthetic range: repeat without it
e = cells.loc[cells.group == "enamel"].sort_values("a_A")
low = e.iloc[0]
s = cells.loc[cells.group == "synthetic", "a_A"]
check("Lowest enamel a axis is COD 9002219 (9.4343 A) and lies below the synthetic maximum", True,
      bool(int(low.cod_id) == 9002219 and low.a_A < s.max()))
res = stats.mannwhitneyu(e.a_A.iloc[1:], s, alternative="two-sided", method="exact")
tests.append(dict(test=f"Mann-Whitney exact (a axis) without the lowest enamel value (COD {int(low.cod_id)})", family="descriptive",
                  table=f"n={len(e)-1},{len(s)}; U={res.statistic:.0f}", p_value=res.pvalue,
                  effect=f"Cliff delta = {2*res.statistic/((len(e)-1)*len(s))-1:.2f}",
                  note="Sensitivity check: complete separation of the two groups once this value is left out"))

tdf = pd.DataFrame(tests)
tdf["p_holm"] = np.nan; tdf["significant_after_holm"] = ""
m = tdf.family == "exploratory"
rej, p_holm, _, _ = multipletests(tdf.loc[m, "p_value"], alpha=ALPHA, method="holm")
tdf.loc[m, "p_holm"] = p_holm; tdf.loc[m, "significant_after_holm"] = [str(bool(x)) for x in rej]
tdf.to_csv(OUT / "hypothesis_tests.csv", index=False)

# ----------------------------------------------------------------------------
# 4. Sensitivity analysis of the biomineral counts (and of the background rate)
# ----------------------------------------------------------------------------
scen = []
def scenario(name, s, nc_, c, polar, note):
    n = s + nc_ + c; lo, hi = wilson(s, n)
    row = dict(scenario=name, n_phases=n, sohncke=s, noncentro_nonsohncke=nc_, centrosymmetric=c,
               sohncke_share=s / n, sohncke_wilson_lo=lo, sohncke_wilson_hi=hi,
               noninversion_share=(s + nc_) / n, polar_phases=polar,
               binomial_p_vs_10pct=stats.binomtest(s, n, 0.10).pvalue)
    for p0 in (0.05, 0.15, 0.20):
        row[f"binomial_p_vs_{int(p0*100)}pct"] = stats.binomtest(s, n, p0).pvalue
    row["note"] = note
    scen.append(row)
pol = BM_PROP["polar_pyroelectric"]
scenario("S0 Baseline (Table 2, revision R2)", k_s, k_n, k_c, pol, "23 phases; monohydrocalcite P31, bassanite I2, CCHH P21/c")
scenario("S1 + vaterite as P6522 (Chakoumakos et al. 2016)", k_s + 1, k_n, k_c, pol, "Best-fit model for biogenic sturgeon otolith vaterite; point group 622 is not polar")
scenario("S2 ferrihydrite excluded (model-dependent)", k_s, k_n - 1, k_c, pol - 1, "Single-phase P63mc model of Michel et al. (2007) is disputed")
scenario("S3 monohydrocalcite as the P3121 subcell (Effenberger 1981)", k_s, k_n, k_c, pol - 1, "Class unchanged; point group 32 is not polar")
scenario("S4 bassanite and CCHH left out (list of the first revision)", k_s - 1, k_n, k_c - 1, pol - 1, "21 phases; polar count shown with monohydrocalcite as P31")
scenario("S5 CCHH as Pbcn (Aufort & Demichelis 2020)", k_s, k_n, k_c, pol, "Still centrosymmetric; counts unchanged")
scenario("S6 gypsum excluded (biological occurrence uncertain)", k_s, k_n, k_c - 1, pol, "Desmid crystals are mostly baryte (Brook et al. 1980)")
scenario("S7 upper end: S1 + S2", k_s + 1, k_n - 1, k_c, pol - 1, "Highest Sohncke share among the scenarios")
epol = EX_PROP["polar_pyroelectric"]
scenario("E0 Full list (40 phases)", e_s, e_n, e_c, epol, "38 phases of the published list + bassanite + CCHH")
scenario("E1 + vaterite as P6522 (Chakoumakos et al. 2016)", e_s + 1, e_n, e_c, epol, "Point group 622 is not polar")
scenario("E2 ferrihydrite excluded (model-dependent)", e_s, e_n - 1, e_c, epol - 1, "Single-phase P63mc model of Michel et al. (2007) is disputed")
scenario("E3 + earlandite counted as centrosymmetric", e_s, e_n, e_c + 1, epol, "Space group not read in a primary source; secondary sources give P-1")
scenario("E4 + calcium tartrate and calcium malate counted as Sohncke", e_s + 2, e_n, e_c, epol, "Chiral anions: an enantiopure salt must be Sohncke. Phases not specified in the list; polar count not assessed")
scenario("E5 published list only (bassanite and CCHH left out)", e_s - 1, e_n, e_c - 1, epol - 1, "38 phases")
scenario("E6 organic crystals left out", e_s, e_n, e_c - int((sc.heading_in_list == "Organic crystals").sum()), epol, "Whewellite, weddellite, glushinskite, lindbergite and uricite are all centrosymmetric")
scenario("E7 upper end: E1 + E4", e_s + 3, e_n, e_c, epol, "Highest Sohncke share among the full-list scenarios")
scenario("E8 lower end: E5 + E3", e_s - 1, e_n, e_c, epol - 1, "Lowest Sohncke share among the full-list scenarios")
check("Organic crystals classified in the full list = 5, all centrosymmetric", True,
      bool((sc.heading_in_list == "Organic crystals").sum() == 5 and (sc.loc[sc.heading_in_list == "Organic crystals", "cls"] == "Centrosymmetric").all()))
pd.DataFrame(scen).to_csv(OUT / "sensitivity_scenarios.csv", index=False)

# ----------------------------------------------------------------------------
# 5. Power and minimum detectable effect
# ----------------------------------------------------------------------------
pw = []
def n_two_sample(p1, p2, a=ALPHA, power=0.8):
    za, zb = stats.norm.ppf(1 - a / 2), stats.norm.ppf(power); pb = (p1 + p2) / 2
    return math.ceil((za * math.sqrt(2 * pb * (1 - pb)) + zb * math.sqrt(p1*(1-p1) + p2*(1-p2)))**2 / (p1 - p2)**2)
def n_one_sample_exact(p0, p1, a=ALPHA, power=0.8):
    for n in range(5, 2000):
        ks = np.arange(n + 1)
        pv = np.array([stats.binomtest(int(k), n, p0).pvalue for k in ks])
        rej = ks[pv <= a]
        if stats.binom.pmf(rej, n, p1).sum() >= power:
            return n
    return None
def exact_power(n, p0, p1, a=ALPHA):
    ks = np.arange(n + 1)
    pv = np.array([stats.binomtest(int(k), n, p0).pvalue for k in ks])
    return float(stats.binom.pmf(ks[pv <= a], n, p1).sum())
pw.append(dict(question="Two groups of phases, 10% vs 20% Sohncke (normal approx.)", n_required_per_group=n_two_sample(0.10, 0.20)))
pw.append(dict(question="One group vs known 10% background, detect 20% (exact binomial)", n_required_per_group=n_one_sample_exact(0.10, 0.20)))
pw.append(dict(question="One group vs known 10% background, detect 0% vs 10% (exact binomial)", n_required_per_group=n_one_sample_exact(0.10, 0.0001)))
pw.append(dict(question=f"p value for 0 Sohncke phases of {n_bm} vs 10% background (exact binomial)", p_value=stats.binomtest(0, n_bm, 0.10).pvalue))
for p1 in [0.25, 0.30, 0.35, 0.40]:
    pw.append(dict(question=f"Power with n={n_bm} phases vs 10% background if true share = {p1:.2f}",
                   power=exact_power(n_bm, 0.10, p1)))
pw.append(dict(question=f"p value for 0 Sohncke phases of {n_ex} vs 10% background (exact binomial)", p_value=stats.binomtest(0, n_ex, 0.10).pvalue))
for p1 in [0.20, 0.25, 0.30, 0.35]:
    pw.append(dict(question=f"Power with n={n_ex} phases vs 10% background if true share = {p1:.2f}", power=exact_power(n_ex, 0.10, p1)))
for p1 in [0.01, 0.02]:
    pw.append(dict(question=f"Power with n={n_ex} phases vs 10% background if true share = {p1:.2f}", power=exact_power(n_ex, 0.10, p1)))
pd.DataFrame(pw).to_csv(OUT / "power_analysis.csv", index=False)

# ----------------------------------------------------------------------------
# 6. Tables
# ----------------------------------------------------------------------------
stats_df = pd.DataFrame(rows_stats)
stats_df.to_csv(OUT / "proportions_and_CIs.csv", index=False)
pd.DataFrame(rows_checks).to_csv(OUT / "consistency_checks.csv", index=False)
S = stats_df.set_index("label")

# Table 4 of the manuscript, written once so that text, workbook and figure agree
T4 = [("Sohncke space group (chiral crystal structure)", "1, 2, 3, 4, 6, 222, 32, 422, 622, 23, 432", int(A["Sohncke"]), e_s, "cls"),
      ("Optical activity", "11 chiral classes + m, mm2, -4, -42m", EXACT["optical_activity_allowed"], EX_PROP["optical_activity_allowed"], "optical_activity_allowed"),
      ("Piezoelectricity", "all non-centrosymmetric classes except 432", EXACT["piezoelectric_allowed"], EX_PROP["piezoelectric_allowed"], "piezoelectric_allowed"),
      ("SHG, general symmetry", "same classes as piezoelectricity", EXACT["shg_allowed"], EX_PROP["shg_allowed"], "shg_allowed"),
      ("SHG, Kleinman symmetry", "as above, also excluding 422 and 622", EXACT["shg_kleinman_allowed"], EX_PROP["shg_kleinman_allowed"], "shg_kleinman_allowed"),
      ("Pyroelectricity (polar)", "1, 2, m, mm2, 3, 3m, 4, 4mm, 6, 6mm", EXACT["polar_pyroelectric"], EX_PROP["polar_pyroelectric"], "polar_pyroelectric")]
t4 = []
for name, pgs, kp, kb, col in T4:
    wl, wh = wilson(kb, n_ex)
    phases = "; ".join(sc.loc[(sc.cls == "Sohncke") if col == "cls" else sc[col], "phase"])
    k_core = int(((cr.cls == "Sohncke") if col == "cls" else cr[col]).sum())
    t4.append(dict(property=name, allowed_point_groups=pgs, pdb_entries=kp, pdb_n=parsed, pdb_share=kp / parsed,
                   biomineral_phases=kb, biomineral_n=n_ex, biomineral_share=kb / n_ex,
                   biomineral_wilson_lo=wl, biomineral_wilson_hi=wh, which_phases=phases,
                   core_set_phases=k_core, core_set_n=n_bm))
t4 = pd.DataFrame(t4)
t4.to_csv(OUT / "table4_property_map.csv", index=False)

# ----------------------------------------------------------------------------
# 7. Figures (600 dpi PNG; widths set for a 183 mm page, smallest text 7 pt)
# ----------------------------------------------------------------------------
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
                     "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titleweight": "normal",
                     "axes.titlelocation": "left", "legend.frameon": False, "xtick.direction": "out",
                     "ytick.direction": "out", "savefig.dpi": 600, "savefig.bbox": "tight",
                     "pdf.fonttype": 42, "ps.fonttype": 42})
C = {"Sohncke": "#1b9e77", "Noncentro_nonSohncke": "#d95f02", "Centrosymmetric": "#7570b3"}
HATCH = {"Sohncke": "", "Noncentro_nonSohncke": "////", "Centrosymmetric": ""}
PROT, BIOM = "#1b9e77", "#d95f02"
PAGE_W = 7.2


def finish(fig, name):
    fig.savefig(OUT / name)
    if FIG_HOOK:
        FIG_HOOK(fig, name, PAGE_W)
    plt.close(fig)


# Methods: Fig1_symmetry_classes_600dpi.png
# 1. Each row is one data set; entries (PDB, COD) or phases (biominerals) are sorted into three classes with gemmi.
#    The full biomineral list is the published list classified by fixed rules; the core set is the curated subset inside it.
# 2. Bar segments are the class shares in percent; the two PDB entries with an unparsable symbol are left out.
# 3. The numbers on the right repeat the three shares in the order Sohncke / non-centrosymmetric non-Sohncke / centrosymmetric.
# 4. Black whiskers are Wilson 95% intervals of the Sohncke share, drawn only for rows with fewer than 100 items.
def figure1():
    bars = [("PDB proteins, all entries", parsed, A["Sohncke"], A["Noncentro_nonSohncke"], A["Centrosymmetric"]),
            ("PDB proteins, 30% clusters", nd, D["Sohncke"], D["Noncentro_nonSohncke"], D["Centrosymmetric"]),
            ("Biominerals, full list", n_ex, e_s, e_n, e_c),
            ("Biominerals, core set", n_bm, k_s, k_n, k_c)]
    for o, lab in [("Biogenic", "COD, biogenic"), ("Geogenic_or_unspecified", "COD, geogenic or unspecified"),
                   ("Synthetic", "COD, synthetic")]:
        r = cod.loc[o]
        bars.append((lab, int(r.entries), r.sohncke, r.noncentro_nonsohncke, r.centrosymmetric))
    fig = plt.figure(figsize=(PAGE_W, 3.9))
    ax = fig.add_axes([0.25, 0.27, 0.44, 0.66])
    for i, (lab, tot, s, n_, c) in enumerate(bars[::-1]):
        left = 0
        for v, key in [(s, "Sohncke"), (n_, "Noncentro_nonSohncke"), (c, "Centrosymmetric")]:
            ax.barh(i, 100 * v / tot, left=left, color=C[key], edgecolor="white", linewidth=0.6, hatch=HATCH[key], height=0.62)
            left += 100 * v / tot
        if tot < 100:
            lo, hi = wilson(int(s), int(tot))
            ax.errorbar(100 * s / tot, i, xerr=[[max(0.0, 100 * (s / tot - lo))], [max(0.0, 100 * (hi - s / tot))]], color="black",
                        capsize=3, lw=1.1, zorder=5)
        txt = (f"{100*s/tot:.2f} / {100*n_/tot:.3f} / {100*c/tot:.3f}" if tot > 1000
               else f"{100*s/tot:.1f} / {100*n_/tot:.1f} / {100*c/tot:.1f}")
        ax.text(103, i, txt, va="center", fontsize=8)
    ax.text(103, len(bars) - 0.42, "Sohncke / NC / centro (%)", va="bottom", fontsize=8, color="#444444")
    ax.set_yticks(range(len(bars)))
    ax.set_yticklabels([f"{b[0]}\nn = {b[1]:,}" for b in bars[::-1]], fontsize=8, linespacing=1.1)
    ax.set_xlim(0, 100); ax.set_ylim(-0.6, len(bars) - 0.1)
    ax.set_xlabel("Share of entries or phases (%)")
    handles = [Patch(facecolor=C[k], hatch=HATCH[k], edgecolor="white") for k in C]
    handles.append(plt.Line2D([0], [0], color="black", lw=1.1, marker="|", markersize=6))
    ax.legend(handles, ["Sohncke", "Non-centrosymmetric, non-Sohncke (NC)", "Centrosymmetric", "95% CI of Sohncke share (n < 100)"],
              loc="upper center", bbox_to_anchor=(0.55, -0.2), ncol=2, fontsize=8, columnspacing=1.5)
    return fig


# Methods: Fig2_enamel_vs_synthetic_HAp_cells_600dpi.png
# 1. Points are the a and c cell lengths of the 16 apatite refinements of Wilson et al. (1999), read from the COD CIF files.
# 2. Groups are the four synthetic apatites and the twelve human enamel samples of that study; all are in P63/m.
# 3. Horizontal ticks are group medians; points are spread sideways at random so that they do not hide each other.
# 4. Each panel title gives the exact two-sided Mann-Whitney p value for enamel against synthetic.
# 5. The lowest enamel a value (COD 9002219) is labelled because it is the only one inside the synthetic range.
def figure2():
    fig, axes = plt.subplots(1, 2, figsize=(PAGE_W, 3.1))
    rng = np.random.default_rng(1)
    groups = [("synthetic", "#7570b3", "o", "Synthetic apatite"), ("enamel", "#1b9e77", "s", "Human enamel")]
    for ax_, axis, letter in zip(axes, ["a", "c"], ["a", "b"]):
        for x, (g, col, mk, lab) in enumerate(groups):
            sub = cells.loc[cells.group == g]
            v = sub[f"{axis}_A"].to_numpy()
            jit = rng.uniform(-0.09, 0.09, len(v))
            ax_.scatter(x + jit, v, s=20, color=col, marker=mk, zorder=3, linewidths=0)
            ax_.hlines(np.median(v), x - 0.24, x + 0.24, color="black", lw=1.4, zorder=4)
            if axis == "a" and g == "enamel":
                j = int(np.argmin(v))
                ax_.annotate(f"COD {int(sub.cod_id.iloc[j])}", (x + jit[j], v[j]), xytext=(x + 0.3, v[j] - 0.006),
                             fontsize=8, va="center", arrowprops=dict(arrowstyle="-", lw=0.6, color="#444444", shrinkB=3))
        e_ = cells.loc[cells.group == "enamel", f"{axis}_A"]; s_ = cells.loc[cells.group == "synthetic", f"{axis}_A"]
        p_ = stats.mannwhitneyu(e_, s_, alternative="two-sided", method="exact").pvalue
        verdict = "longer in enamel" if (p_ < ALPHA and np.median(e_) > np.median(s_)) else "shorter in enamel" if p_ < ALPHA else "no clear difference"
        ax_.set_title(f"${axis}$ axis: {verdict} (exact p = {p_:.3f})" if p_ < 0.01 else f"${axis}$ axis: {verdict} (exact p = {p_:.2f})")
        ax_.set_xticks([0, 1])
        ax_.set_xticklabels([f"{lab}\nn = {int((cells.group == g).sum())}" for g, _, _, lab in groups], fontsize=8)
        ax_.set_ylabel(f"${axis}$ (Å)"); ax_.set_xlim(-0.6, 1.9 if axis == "a" else 1.6)
        ax_.margins(y=0.12)
        ax_.text(-0.2, 1.04, letter, transform=ax_.transAxes, fontweight="bold", fontsize=10, va="bottom")
    fig.subplots_adjust(wspace=0.42)
    return fig


# Methods: Fig3_symmetry_ladder_600dpi.png
# 1. Schematic, not a data plot: rows are levels of structure, from the building block to the crystal shape.
# 2. The two middle columns state how chirality appears at that level in protein crystals and in biominerals.
# 3. Numbers in the space-group row are the counts computed above (PDB Sohncke share; centrosymmetric biomineral phases).
# 4. The last column names the source for each row.
def figure3():
    rows = [("Building block", "Chiral\n(L-amino acids)", "Achiral ions\n(Ca²⁺, CO₃²⁻, PO₄³⁻)", "Chemistry"),
            ("Crystal structure\n(space group)", f"Sohncke groups only\n({100*A['Sohncke']/parsed:.2f}% of entries)",
             f"Mostly centrosymmetric\n({k_c} of {n_bm} phases)", "This work"),
            ("Symmetry-allowed\nproperties", f"Piezoelectricity allowed\n({100*EXACT['piezoelectric_allowed']/parsed:.1f}% of entries)",
             f"Forbidden in\n{k_c} of {n_bm} phases", "This work"),
            ("Strain, defects,\ninclusions", "Solvent channels,\ndisorder", "Occluded proteins,\nanisotropic distortion", "Pokroy et al.;\nBerman et al."),
            ("Surfaces and steps", "Chiral contact\nsurfaces", "Chiral steps on\nachiral calcite", "Orme et al.;\nHazen & Sholl"),
            ("Crystal shape\nand hierarchy", "Chiral by default", "Handed calcite and\nvaterite forms", "Orme et al.;\nJiang et al.")]
    fig, ax = plt.subplots(figsize=(PAGE_W, 4.0))
    ax.set_xlim(0, 11.3); ax.set_ylim(0, len(rows) + 0.75); ax.axis("off")
    xs = [4.45, 7.25, 10.0]; w = 2.55; h = 0.74
    for x, head in zip(xs, ["Protein crystals", "Biominerals", "Evidence"]):
        ax.text(x, len(rows) + 0.35, head, ha="center", va="center", fontsize=9, fontweight="bold")
    for i, (lab, prot, biom, ev) in enumerate(rows):
        y = len(rows) - 0.5 - i
        ax.text(0.05, y, lab, ha="left", va="center", fontsize=9, fontweight="bold")
        for x, txt, face in zip(xs, [prot, biom, ev], ["#dff2ec", "#fbe6d4", "#ededed"]):
            ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                                        facecolor=face, edgecolor="#7a7a7a", linewidth=0.7))
            ax.text(x, y, txt, ha="center", va="center", fontsize=8)
    return fig


# Methods: Fig4_symmetry_allowed_properties_600dpi.png
# 1. For each space group the point group decides whether a property may be non-zero (rules in Section 2.5 of the paper).
# 2. Green bars: share of parsed PDB protein X-ray entries whose space group allows the property (per-space-group counts).
# 3. Orange bars: share of the crystalline phases of the full biomineral list that allow it; whiskers are Wilson 95% intervals.
# 4. SHG is shown under Kleinman symmetry, which also removes point groups 422 and 622; piezoelectricity is not affected.
# 5. Rows follow the order of Table 4 (the general-symmetry SHG row of Table 4 equals the piezoelectricity row and is not repeated).
def figure4():
    d = t4[t4.property != "SHG, general symmetry"].reset_index(drop=True)
    labels = ["Sohncke space group", "Optical activity", "Piezoelectricity", "SHG (Kleinman symmetry)", "Pyroelectricity (polar)"]
    fig = plt.figure(figsize=(PAGE_W, 3.5))
    ax = fig.add_axes([0.25, 0.27, 0.70, 0.68])
    y = np.arange(len(d))[::-1]
    ax.barh(y + 0.2, 100 * d.pdb_share, height=0.38, color=PROT, label=f"Protein crystals (PDB entries, n = {parsed:,})")
    ax.barh(y - 0.2, 100 * d.biomineral_share, height=0.38, color=BIOM, hatch="////", edgecolor="white", linewidth=0,
            label=f"Biominerals (phases, n = {n_ex})")
    ax.errorbar(100 * d.biomineral_share, y - 0.2,
                xerr=[100 * (d.biomineral_share - d.biomineral_wilson_lo), 100 * (d.biomineral_wilson_hi - d.biomineral_share)],
                fmt="none", color="black", capsize=2.5, lw=1.0, label="Wilson 95% CI (biominerals)")
    for yy, v in zip(y, d.pdb_share):
        ax.text(100 * v + 1.2, yy + 0.2, f"{100*v:.2f}%" if v > 0.995 else f"{100*v:.1f}%", va="center", fontsize=8)
    for yy, v, hi in zip(y, d.biomineral_share, d.biomineral_wilson_hi):
        ax.text(100 * hi + 1.2, yy - 0.2, f"{100*v:.1f}%", va="center", fontsize=8)
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlim(0, 112); ax.set_xticks(range(0, 101, 20)); ax.set_xlabel("Share allowed by symmetry (%)")
    ax.spines["bottom"].set_bounds(0, 100)
    ax.legend(loc="upper center", bbox_to_anchor=(0.36, -0.17), ncol=3, fontsize=8, columnspacing=1.0, handlelength=1.4)
    return fig


for name, fn in [("Fig1_symmetry_classes_600dpi.png", figure1), ("Fig2_enamel_vs_synthetic_HAp_cells_600dpi.png", figure2),
                 ("Fig3_symmetry_ladder_600dpi.png", figure3), ("Fig4_symmetry_allowed_properties_600dpi.png", figure4)]:
    finish(fn(), name)

# ----------------------------------------------------------------------------
# 8. Run summary and software versions
# ----------------------------------------------------------------------------
summary = dict(revision="R3", full_list=dict(n=n_ex, sohncke=e_s, noncentro_nonsohncke=e_n, centro=e_c, property_counts=EX_PROP,
                                             list_decisions=DEC),
               pdb_non_sohncke_entries_after_follow_up=NS_FINAL,
               n_biominerals=n_bm, sohncke=k_s, noncentro_nonsohncke=k_n, centro=k_c,
               sohncke_phases=list(cr.loc[cr.cls == "Sohncke", "phase"]),
               biomineral_property_counts=BM_PROP,
               pdb_total=total, pdb_parsed=parsed, pdb_property_counts=EXACT,
               pdb_point_group_422=int(by_pg.get("422", 0)), pdb_point_group_622=int(by_pg.get("622", 0)),
               pdb_point_group_432=int(by_pg.get("432", 0)),
               pdb_non_sohncke_entries_by_class=NS_COUNTS,
               checks_total=len(rows_checks),
               checks_failed=[c["check"] for c in rows_checks if c["result"] == "FAIL"])
json.dump(summary, open(OUT / "run_summary.json", "w"), indent=2, default=int)
versions = dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
                statsmodels=statsmodels.__version__, gemmi=gemmi.__version__, matplotlib=matplotlib.__version__)
json.dump(versions, open(OUT / "software_versions.json", "w"), indent=2)
print(json.dumps(summary, indent=2, default=int))
print("software:", versions)
print("Figures 1-4 written to", OUT.name)
