# Original scripts of the first analysis (30 November 2026)

These are the scripts with which the numbers of the paper were first obtained, as they were run, with their inputs and saved outputs. The author supplied them on 13 December 2026. The scripts are unchanged; no comments or headers were added.

The analysis of the paper is reproduced by `02_scripts/chiral_validation.py`, which does not need this folder. When the folder is present, that script also checks every input table in `01_input/` against the files here (section 3e of the script; 35 of its 94 checks).

## Files

| File | What it does | Output kept here |
|---|---|---|
| `01_pdb_spacegroup_scan.py` | Asks the RCSB Search API for the number of protein-containing X-ray entries per space-group symbol (one facet query) and sorts the symbols into classes with gemmi | `supporting/01_output_2026-11-30_chiral_pdb_facets_raw.json` (the response as received), `supporting/01_output_2026-11-30_chiral_pdb_fullscan.json` (206,458 entries: 206,387 Sohncke, 66 centrosymmetric, 3 non-centrosymmetric non-Sohncke, 2 unparsed) |
| `02_cluster30_dedup.py` | Keeps the best-resolved entry of each RCSB 30% sequence cluster and classifies it | `supporting/02_output_chiral_pdb_dedup.json` (23,658 clusters: 23,649 Sohncke, 9 centrosymmetric) |
| `03_cod_labelling.py` | Labels COD entries of the biomineral phases as theoretical, synthetic, biogenic or geogenic/unspecified with keyword rules on title and source, and classifies the space group | `cod_biomineral_entries_labelled.csv` (366 entries; 13 theoretical, 93 synthetic, 14 biogenic, 246 geogenic or unspecified) |
| `inputs/ss2_table_c30_4col.csv` | Input of script 02: PDB identifier, space-group symbol, resolution and 30% cluster for 205,624 entries | |
| `inputs/cod_downloads/*.csv` | Input of script 03: the 22 COD search results as downloaded | |
| `supporting/cod_summary.py`, `.json` | Table 3 and the enamel cell comparison of the first manuscript (see "One error found" below) | |
| `supporting/chiral_stats.py`, `.json`, `chiral_figures.py`, `chiral_pdb_counts.py`, `.json` | Statistics, figures and an earlier spot check from the first manuscript; superseded by `02_scripts/chiral_validation.py` | |
| `supporting/01_rerun_2026-12-13_chiral_pdb_fullscan.json` | The author's rerun of script 01 on 13 December 2026: 206,701 entries, with the same 66 centrosymmetric and 3 non-centrosymmetric non-Sohncke entries | |
| `SHA256SUMS.txt` | Checksums of the files in this folder | |

## Rerun

Python 3 with pandas and gemmi; script 01 needs internet access, and `supporting/cod_summary.py` needs scipy.

```bash
python 01_pdb_spacegroup_scan.py                       # writes chiral_pdb_*.json; the PDB has grown, so the total will be larger
cp inputs/ss2_table_c30_4col.csv ss2_table_full.csv    # the script reads these four columns under this name
python 02_cluster30_dedup.py
cd inputs/cod_downloads && python ../../03_cod_labelling.py
```

## What was checked on 13 December 2026

- Script 02, unchanged, gives its saved output byte for byte from the four-column table.
- Script 03, unchanged, gives `cod_biomineral_entries_labelled.csv` byte for byte from the 22 downloads.
- `supporting/cod_summary.py` gives its saved JSON file from the labelled table.
- The saved facet response of script 01 equals `01_input/pdb_per_group_counts.csv` (91 symbols, 206,458 entries). Script 01 was not rerun for this check; the rerun file listed above is the author's.
- The COD downloads carry the time stamp of the COD server, 2026-12-01 01:06 to 01:10 (+02:00), which is 30 November 2026, 23:06 to 23:10 UTC. No downloaded entry carries COD's duplicate flag.

## One error found

`supporting/cod_summary.py` counts an entry without a space group as centrosymmetric, because it tests an empty value as if it were true. One entry is affected: COD 1010760 (pyrite, 1940), which has cell parameters but no space group in COD. The first manuscript therefore gave 235 centrosymmetric entries among the 246 geogenic-or-unspecified ones. The correct count is 234, plus one entry without a space group. The script is kept as it was run. The corrected counts are in `01_input/cod_origin_counts.csv` and `03_output/cod_origin_by_class_from_labelled_entries.csv`, and the paper uses them.

## Limits

- Script 02 has no rule for ties. In 952 of the 23,658 clusters two or more entries share the best resolution, and the one kept is set by the sort order. In none of these clusters do the tied entries fall in different symmetry classes, so the class counts do not depend on it.
- `ss2_table_c30_4col.csv` holds four of the 25 columns of a table built for a related study (`ss2_table_full.csv`, SHA-256 `f77099cc75ab35af0773e6cb2535636bd5af17585f856661678ff7f3de00f2ef`). The script that built that table is not included, and the file does not record the date on which the cluster identifiers were retrieved. The table holds 26 of the 69 PDB entries outside the Sohncke groups.
- The keyword rules of script 03 are the final ones. According to the author, an earlier draft contained the keyword "fish", which matched the locality "Big Fish River"; the keyword was removed before the final run and the draft was not saved. The 14 entries labelled biogenic were checked by reading their titles and sources; no separate record of that reading was kept.
- The rules are applied in the order theoretical, synthetic, biogenic. An entry that matches a synthetic keyword is labelled synthetic even if it also names a biological material. No entry is affected in these data.
- Script 01 writes the date "2026-11-30" into its output on whatever day it is run, so the rerun file of 13 December carries that date as well.
- `supporting/cod_summary.json` gives p = 0.006 for the *a*-axis comparison; this is the normal-approximation value. The paper reports the exact test (p = 0.002).
- The dates of writing given here are the author's; they cannot be read from the files.

## Licence

Scripts: MIT (see `LICENSE`). COD search results: public domain (Crystallography Open Database). The four-column table is derived from the Protein Data Bank archive, which is in the public domain (CC0 1.0).
