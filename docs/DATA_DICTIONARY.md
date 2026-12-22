# Data dictionary

All tables are UTF-8 CSV files with a header row. Cell lengths are in ångström (Å). Shares are fractions between 0 and 1 unless the column name says percent.

Space-group classes used throughout (`cls`, `space_group_class`):

| Value | Meaning |
|---|---|
| `Sohncke` | One of the 65 space groups with rotations, screw rotations and translations only. A crystal structure in such a group is chiral. |
| `Noncentro_nonSohncke` | No inversion centre, but at least one mirror, glide or rotoinversion (73 groups). |
| `Centrosymmetric` | Contains an inversion centre (92 groups). |

Property flags (`True`/`False`, decided by the point group):

| Column | Allowed when the point group is |
|---|---|
| `enantiomorphic` | the space group is one of the 22 that form 11 enantiomorphic pairs |
| `polar_pyroelectric` | 1, 2, m, mm2, 3, 3m, 4, 4mm, 6, 6mm |
| `piezoelectric_allowed` | non-centrosymmetric and not 432 |
| `shg_allowed` | same as `piezoelectric_allowed` (general symmetry) |
| `shg_kleinman_allowed` | as above, and not 422 or 622 (Kleinman symmetry) |
| `optical_activity_allowed` | one of the 11 chiral classes, or m, mm2, -4, -42m |

## 01_input

### pdb_counts_reported.csv
Counts of protein-containing X-ray entries in the PDB as reported in the paper (RCSB Search API, 30 November 2026).

| Column | Description |
|---|---|
| `dataset` | `all_entries` (206,458 entries) or `dedup_30pct` (one entry per 30% sequence cluster, 23,658 entries) |
| `item` | Class, space group or crystal system the count refers to |
| `type` | `class`, `centro_group`, `noncentro_group`, `top_group`, `subclass` or `crystal_system` |
| `count` | Number of entries |
| `source` | Where in the paper the number appears |

### pdb_per_group_counts.csv
One row per space-group symbol exactly as stored in the PDB (91 symbols). Written by `fetch_original_data.py` on 30 November 2026.

| Column | Description |
|---|---|
| `symbol` | Hermann–Mauguin symbol as stored in the PDB (`symmetry.space_group_name_H_M`) |
| `count` | Number of protein-containing X-ray entries with that symbol |

`pdb_per_group_counts_TEMPLATE.csv` shows the expected format only.

### non_sohncke_pdb_entries_raw.csv
Protein-containing X-ray entries of the PDB whose space group is not a Sohncke group (69 entries) or whose symbol cannot be parsed (2 entries), released by 30 November 2026. Written by `classify_non_sohncke_pdb.py` on 13 December 2026.

| Column | Description |
|---|---|
| `pdb_id` | PDB identifier |
| `space_group`, `space_group_class` | Symbol as stored in the PDB and its class (`Invalid symbol` for `C 4 21 2`) |
| `release_date`, `resolution_A` | Initial release date and resolution |
| `title`, `keywords` | Title and keyword class of the deposition |
| `entity_types`, `entity_descriptions` | Polymer types (`polypeptide(L)`, `polypeptide(D)`) and names of the polymer entities |
| `longest_protein_chain` | Length of the longest protein entity in residues |
| `released_after_snapshot` | `yes` if released after 30 November 2026 (none in this file) |
| `proposed_class` | First classification by the download script |
| `final_class`, `checked_by`, `comment` | Empty; for a hand check |

### biominerals_curated.csv
The curated biomineral list (27 phases; Table 2 of the paper).

| Column | Description |
|---|---|
| `phase` | Mineral or phase name |
| `formula` | Chemical formula |
| `sg_symbol_as_reported` | Space-group symbol as given in the source; `amorphous` or `disputed` where there is none |
| `sg_number` | Space-group number (1–230); empty for amorphous and unresolved phases |
| `status` | `crystalline`, `crystalline_model` (space group depends on a structural model), `amorphous` or `unresolved` |
| `example_occurrence` | Where the phase occurs in organisms |
| `structure_reference` | Source of the space group |
| `occurrence_reference` | Source of the biological occurrence |
| `verification_note` | How the row was checked, alternatives, and open points |

Only rows with status `crystalline` or `crystalline_model` enter the counts (23 phases).

### biomineral_candidates_TO_VERIFY.csv
Phases suggested for a fuller list. None is verified and none enters the analysis.

### cod_origin_counts.csv
Entries of the Crystallography Open Database for the curated phases, by origin (Table 3).

| Column | Description |
|---|---|
| `origin` | `Biogenic`, `Geogenic_or_unspecified` or `Synthetic` (keyword rules in the paper, Section 2.4) |
| `phases` | Number of phases with at least one entry of that origin |
| `entries` | Number of entries, theoretical entries removed |
| `sohncke`, `noncentro_nonsohncke`, `centrosymmetric` | Entries per space-group class |
| `source` | Where in the paper the numbers appear |
| `independent_studies` | Number of separate studies behind the entries (counted for biogenic entries only) |
| `independent_studies_note` | Which studies |

### enamel_cells_raw.csv
Unit cells of the 16 apatite refinements of Wilson *et al.* (1999), read from the COD CIF files.

| Column | Description |
|---|---|
| `cod_id` | COD identifier (9002213–9002228) |
| `group` | `synthetic` (4 samples) or `enamel` (12 human enamel samples) |
| `a_A`, `c_A` | Cell lengths *a* and *c* in Å |
| `space_group` | Space group in the CIF |
| `note` | Provenance |

`enamel_cell_summary.csv` holds the medians and ranges as first reported; `enamel_cells_raw_TEMPLATE.csv` is an empty template.

### references_check.csv
One row per reference checked (72): the 71 references of the paper and one removed after an erratum.

| Column | Description |
|---|---|
| `ref_id` | Short key; `NEW_` and `R2_` mark references added in the first and second revision |
| `citation_in_manuscript`, `doi_in_manuscript` | As cited |
| `status` | `VERIFIED (PubMed)`, `VERIFIED (Crossref)`, `NEW ... VERIFIED`, `NO DOI FOUND (Crossref search)`, or `REMOVED (erratum 2025)` |
| `registry`, `pmid`, `doi_from_registry`, `title_from_registry` | What the registry returned |
| `authors_volume_pages_match` | Result of comparing the citation with the registry record |
| `note` | What was read of the source, and open points |
| `checked_on` | Date of the check |
| `final_check_2026-12-22` | Final check: Crossref record compared on authors, year, volume and pages, with retraction and correction notices |
| `claim_checked_against` | What the cited claim was compared with: `full text`, `abstract`, `title and record`, `citing paper`, `keywords and PDB record` or `erratum` |
| `claim_note` | What the source says on the point cited, and any change made to the manuscript |

## 03_output (written by `chiral_validation.py`)

| File | Content |
|---|---|
| `space_groups_230_properties.csv` | The 230 space groups with number, symbol, point group, crystal system, class and property flags |
| `pdb_per_group_with_properties.csv` | `pdb_per_group_counts.csv` joined to the class and property flags (`symbol_in_pdb`, `count` added) |
| `pdb_point_group_counts.csv` | PDB entries per point group |
| `biominerals_with_symmetry_properties.csv` | The 23 crystalline phases with class and property flags |
| `proportions_and_CIs.csv` | Every proportion in the paper: `k`, `n`, `estimate`, Wilson and Clopper–Pearson 95% limits |
| `hypothesis_tests.csv` | Tests with `family` (`exploratory` = Holm-adjusted together; `descriptive` = not adjusted), contingency `table`, `p_value`, `effect`, `p_holm`, `significant_after_holm` |
| `sensitivity_scenarios.csv` | Class counts, Sohncke share with Wilson limits, number of polar phases and exact binomial p values against backgrounds of 5, 10, 15 and 20% for eight scenarios |
| `power_analysis.csv` | Sample sizes and power for the mineral tests |
| `table4_property_map.csv` | Table 4 of the paper |
| `enamel_cell_summary_from_raw.csv` | Medians and ranges recomputed from the 16 cells |
| `consistency_checks.csv` | 94 checks: `check`, `expected`, `observed`, `result` (PASS/FAIL), `note` |
| `run_summary.json`, `run_log.txt`, `software_versions.json` | Summary of the last run and the library versions used |
| `fetch_log.txt` | Log of the PDB/COD download of 30 November 2026 |
| `Fig1_…png` to `Fig4_…png` | Figures 1–4 at 600 dpi |
| `non_sohncke_pdb_entries.csv` | The 71 PDB entries of `non_sohncke_pdb_entries_raw.csv` with `class_from_metadata` (assigned from the deposited title, keywords and entity types), `basis`, and empty columns `final_class`, `checked_by`, `comment` for a later hand check |

## Added in version 1.1.0

### `01_input/weiner_dove_2003_table1.csv`
The 56 entries of Table 1 of Weiner & Dove (2003), names and group headings as printed (`row`, `heading_in_table`, `name_as_printed`, `source`, `transcription_note`). Formulas were not transcribed.

### `01_input/biominerals_systematic.csv`
One row per list entry, plus bassanite and calcium carbonate hemihydrate. `decision` is `classified`, `merged`, `amorphous`, `excluded`, `unresolved` or `not_verified`; `reason` explains every decision other than a plain classification. `sg_symbol`, `sg_number` and `structure_source` are filled for classified rows. `core_phase` names the row of `biominerals_curated.csv` for the 23 phases of the core set.

### `01_input/non_sohncke_pdb_manual_review.csv`
Follow-up of the three PDB entries whose metadata carry no statement (`pdb_id`, `final_class`, `stated_in_entry`, `basis`, `source`, `doi`, `checked_on`, `checked_by`). Two classes are inferences and are labelled as such.

### `03_output/biominerals_systematic_with_properties.csv`, `biominerals_systematic_by_group.csv`, `bayes_sohncke_share.csv`
Symmetry class and property flags of the 40 classified phases; class counts by group heading; Jeffreys posterior of the Sohncke share (median, 95% credible interval, posterior probabilities). `non_sohncke_pdb_entries.csv` has a new column `class_final` (metadata class, replaced by the follow-up class where there is one). In `sensitivity_scenarios.csv`, S0-S7 refer to the core set and E0-E8 to the full list.

## Added in version 1.2.0

### `01_input/rruff_ima_species_class_counts.csv`
Number of IMA-approved mineral species per space-group class, from the RRUFF IMA Mineral List (13 Dec 2026). `record_filter`: all records, or records at ambient pressure and temperature. `rule`: `majority of records` (class with most cell-parameter records; ties are their own row), `all records in one class`, `at least one record`. `species_with_space_group` is the denominator.

### `01_input/rruff_ima_coverage.csv`, `rruff_symbols_mapped_by_hand.csv`, `rruff_biomineral_crosscheck.csv`
How many listed species have records and space groups; the space-group symbols that the RRUFF page leaves without a number and the number used here; and, for each biomineral phase, its RRUFF records by space-group number with the most frequent one.

### `02_scripts/rruff_ima_aggregate_in_browser.js`
The snippet that produced these counts. It must be pasted into the browser console on the RRUFF page, because the page is served only to interactive visitors.

### `03_output/background_all_minerals.csv`
Biominerals (full list) against all minerals: Sohncke share and share without an inversion centre, with the lower and upper counting rules. `biominerals_systematic.csv` has a new column `rruff_name`, and `biominerals_systematic_with_properties.csv` the columns `rruff_modal_sg_number` and `rruff_records`. Scenarios of the full list are now E0-E7.

### `01_input/cod_origin_counts.csv` (changed)
New column `no_space_group`: entries that have no space group in COD (one: COD 1010760, pyrite, among the geogenic-or-unspecified entries). `centrosymmetric` for that row is 234; versions up to 1.1.0 gave 235. `source` now names the labelled table.

### `03_output/cod_origin_by_class_from_labelled_entries.csv`, `original_outputs_check.csv`
The Table 3 counts recomputed from `06_original_scripts/cod_biomineral_entries_labelled.csv` (`origin`, `phases`, `entries`, `sohncke`, `noncentro_nonsohncke`, `centrosymmetric`, `no_space_group`); and facts read from the original files (`item`, `value`): size and class counts of the cached PDB table, number of 30% clusters, clusters with a tie for best resolution, clusters with a member outside the Sohncke groups, how many of the listed non-Sohncke entries the cached table holds, first and last COD download time, number of labelled and theoretical COD entries, COD entries without a space group.

### `06_original_scripts/`
The scripts of the first analysis with inputs and outputs; described in `06_original_scripts/README.md`. `cod_biomineral_entries_labelled.csv` has one row per COD entry: `phase`, `cod` (COD identifier), `mineral` (COD mineral name), `sg` (space-group symbol as in COD), `sgnum`, `centro`, `sohncke` (from gemmi; empty when COD gives no space group), `origin` (`theoretical`, `synthetic`, `biogenic`, `geogenic_or_unspecified`), `a`, `b`, `c` (Å), `beta` (°), `celltemp` and `cellpressure` (as given by COD; K and kPa in the CIF standard), `title` (first 160 characters), `source` (COD `compoundsource`, first 80 characters), `year`, `doi`. `inputs/ss2_table_c30_4col.csv`: `id` (PDB identifier), `sg` (space-group symbol), `res` (resolution, Å), `c30` (RCSB 30% sequence-cluster identifier).
