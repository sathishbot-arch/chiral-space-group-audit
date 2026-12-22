# Chiral molecules, achiral space groups

Data, code and results for the paper

> Kamaraj, S.-K., Sánchez-Olmos, L. A., Sánchez-Cárdenas, M. & Jenivi, A. *Chiral molecules, achiral space groups: protein crystals and biominerals compared.* (manuscript prepared for Acta Crystallographica Section B, 2026)

Repository: https://github.com/sathishbot-arch/chiral-space-group-audit

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25156384.svg)](https://doi.org/10.5281/zenodo.25156384)

Version 1.3.0 (title of the paper, final reference check, Figures 1–4 drawn and numbered as in the paper): DOI on its Zenodo record (reached through the all-versions DOI below)  
Version 1.2.0 (42 phases, mineral background, original scripts): https://doi.org/10.5281/zenodo.25164756  
Version 1.1.0 (40 biomineral phases, no mineral background): https://doi.org/10.5281/zenodo.25157738  
Version 1.0.0 (first release; 23 curated biomineral phases): https://doi.org/10.5281/zenodo.25156385  
All versions (always the latest): https://doi.org/10.5281/zenodo.25156384  
Paper DOI: to be added after publication

## What the study asks

Proteins and biominerals both crystallize in the presence of chiral biological molecules. Does that chirality show up in the space group of the crystal?

- **Proteins (positive control).** 206,387 of 206,456 protein-containing X-ray entries in the Protein Data Bank with a valid space-group symbol (99.97%; 30 November 2026) are in the 65 Sohncke space groups. Of the 69 that are not, 50 are described by their depositors as racemic, quasi-racemic or heterochiral crystals and 16 are designed peptides with internal symmetry or mixed chirality; the other three were followed up through their publications (one racemic structure, two racemic by inference).
- **Biominerals.** Every entry of the published list of biogenic minerals (Weiner & Dove, 2003, Table 1) was classified by explicit rules. Of the 42 crystalline phases with a space group, 34 are centrosymmetric, 6 are non-centrosymmetric but achiral and 2 are in Sohncke groups (4.8%; Wilson 95% CI 1.3–15.8%): monohydrocalcite (P3₁) and bassanite (I2), both hydrated, metastable phases. In the curated core set of 23 phases the Sohncke share is 2 of 23 (8.7%; 2.4–26.8%).
- **All minerals.** Of 5,639 IMA-approved mineral species with a space group (RRUFF IMA Mineral List, 13 December 2026), 478 are in Sohncke groups (8.5%) and 22.2% lack an inversion centre. Biominerals cannot be told apart from this background (exact binomial p = 0.58 and 0.71).
- **Symmetry-allowed properties.** Piezoelectricity is allowed in 99.2% of protein entries and second-harmonic generation under Kleinman symmetry in 85.6%, but in only 8 of 42 biominerals (19.0%).
- **Biogenic vs geological entries.** All 14 biogenic entries found in the Crystallography Open Database have the space group of their geological counterparts; enamel apatite has a longer *a* axis than synthetic apatite from the same study.

## Folder layout

| Folder / file | Content |
|---|---|
| `01_input/` | Input tables: PDB counts per class and per space group, the non-Sohncke PDB entries, the published list of biogenic minerals with a decision, space group and source for each entry, the curated table of the core set, COD counts by origin, the 16 apatite cells, the reference check |
| `02_scripts/chiral_validation.py` | All statistics, 94 consistency checks and Figures 1–4 |
| `02_scripts/build_workbook.py` | Builds `Supplementary_Workbook_S1_Chiral_Templating.xlsx` |
| `02_scripts/fetch_original_data.py` | Downloads the per-space-group PDB counts (RCSB Search API) and the 16 COD cells |
| `02_scripts/classify_non_sohncke_pdb.py` | Downloads the PDB protein entries outside the Sohncke groups with their metadata |
| `02_scripts/check_references.py` | Checks the reference list against Crossref |
| `03_output/` | Every result table (CSV), `run_summary.json`, `run_log.txt`, `software_versions.json`, Figures 1–4 (600 dpi PNG, one journal column wide, numbered as in the paper: Figure 3 = symmetry-allowed properties, Figure 4 = where chirality appears) |
| `Supplementary_Workbook_S1_Chiral_Templating.xlsx` | All tables in one Excel file, with live formulas for the confidence intervals |
| `06_original_scripts/` | The scripts of the first analysis (30 November 2026) as they were run, with their inputs and saved outputs: the full PDB scan, the 30% cluster step, the COD labelling with the 22 COD downloads and the labelled table of 366 entries. See the README in that folder |
| `docs/DATA_DICTIONARY.md` | Column-by-column description of every table |

## Reproduce the results

Python 3.10 or later.

```bash
git clone https://github.com/sathishbot-arch/chiral-space-group-audit.git
cd chiral-space-group-audit
python -m venv .venv
# Windows: .venv\Scripts\activate      macOS/Linux: source .venv/bin/activate
pip install -r requirements.txt
cd 02_scripts
python chiral_validation.py        # tables, checks and figures -> ../03_output
python build_workbook.py --public  # Excel workbook -> repository root
```

`chiral_validation.py` needs no internet access. It reads `01_input/` and, for 35 of its checks, compares these inputs with the files in `06_original_scripts/`. It ends by printing a summary; `"checks_failed": []` means that all 94 consistency checks passed. The run takes a few seconds.

The download scripts are optional. The PDB grows every week, so a fresh download will not give the counts of 30 November 2026 that the paper reports; the snapshot used in the paper is `01_input/pdb_per_group_counts.csv`, and the API response it comes from is kept in `06_original_scripts/supporting/`.

## Method in brief

1. Every space-group symbol is parsed with [gemmi](https://gemmi.readthedocs.io) and placed in one of three classes: Sohncke (65 groups), non-centrosymmetric non-Sohncke (73) or centrosymmetric (92).
2. The point group of each space group decides whether optical activity, piezoelectricity, second-harmonic generation (under general and under Kleinman symmetry) and pyroelectricity are allowed.
3. Proportions carry Wilson 95% confidence intervals (Clopper–Pearson as a check). Tests are exact (Fisher, binomial, Mann–Whitney); Holm adjustment covers the three exploratory tests on minerals.
4. A sensitivity analysis recounts the biomineral classes under seven alternative treatments of disputed phases and four assumed background rates.

## Data sources

- Protein Data Bank counts: RCSB PDB Search API, queried 30 November 2026 (Berman *et al.*, 2000; Rose *et al.*, 2021). PDB archive data are in the public domain (CC0 1.0).
- Cell parameters and entry counts for minerals: Crystallography Open Database (Gražulis *et al.*, 2012), public domain; enamel and synthetic apatite cells are COD 9002213–9002228 (Wilson *et al.*, 1999).
- Space groups of biominerals: mineral reference data and the sources listed per row in `01_input/biominerals_systematic.csv` and `01_input/biominerals_curated.csv`.

## Known limits

- The biomineral list follows one published list of 56 entries, which is not complete; 42 phases have a space group, and for 19 of them the space group comes from reference data for geological or synthetic material. The mineral background was counted in the browser from the RRUFF list (`02_scripts/rruff_ima_aggregate_in_browser.js`); the per-species table could not be archived.
- The space groups of bassanite, monohydrocalcite and calcium carbonate hemihydrate each have a competing description; none changes the class of a phase (see the sensitivity table).
- Only 14 database entries could be labelled biogenic, from two studies. The labels come from keyword rules (`06_original_scripts/03_cod_labelling.py`) and have not been checked by a second person.
- The background for all minerals is counted from the RRUFF list; the figure of about 10% given by Avnir (2024) is used only for comparison.

## How to cite

Please cite the paper and this repository (see `CITATION.cff`; GitHub shows a "Cite this repository" button).

## Licence

Code: MIT (`LICENSE`). Tables, figures and documentation: CC BY 4.0 (`LICENSE-DATA.md`).

## Use of AI tools

AI assistants (Grok; Claude, Anthropic) were used to help write and check the code, to verify references and to help draft text. The author checked all code and numbers and is responsible for the content.

## Contact

Sathish-Kumar Kamaraj, Instituto Politécnico Nacional (IPN), CICATA Altamira, Mexico. ORCID: https://orcid.org/0000-0001-5145-6962. E-mail: skamaraj@ipn.mx
