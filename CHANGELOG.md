# Changelog

## 1.3.0 - 22 December 2026 (https://doi.org/10.5281/zenodo.25547287)

Matches the manuscript prepared for Acta Crystallographica Section B. No input table, result
table or statistic changes; all 94 consistency checks pass.

- Title of the paper: "Chiral molecules, achiral space groups: protein crystals and biominerals
  compared" (Kamaraj, Sánchez-Olmos, Sánchez-Cárdenas & Jenivi), in the README, `CITATION.cff`,
  `.zenodo.json`, the scripts and the workbook.
- Reference check (`01_input/references_check.csv`): every reference checked again on
  22 December 2026 (all 69 DOIs at Crossref, with retraction and correction notices), with three
  new columns that record what each cited claim was checked against. Brittain et al. (2022) is
  marked `REMOVED (erratum 2025)`: its erratum (Biomed. Opt. Express 17, 511;
  https://doi.org/10.1364/BOE.587992) states that the structures imaged as otoconia were corpora
  amylacea, and the paper no longer cites it. The note for Chèvre et al. (2026) now records that
  its solid-state NMR data support the orthorhombic description of calcium carbonate hemihydrate.
- Figures: drawn one journal column wide (8.85 cm, 600 dpi, Arial-compatible lettering) and
  numbered as in the paper. `Fig3_symmetry_allowed_properties_600dpi.png` (was Figure 4) and
  `Fig4_symmetry_ladder_600dpi.png` (was Figure 3); the drawings are the same files as those
  submitted with the paper.
- Workbook: rebuilt with the new reference columns; the README of the workbook and of the
  repository describe the final check. README: the follow-up of the three PDB entries and the
  mineral background are described as in the paper.

## 1.2.0 - 13 December 2026 (https://doi.org/10.5281/zenodo.25164756)

- Mineral background: class counts for all IMA-approved mineral species with a space group
  (RRUFF IMA Mineral List, 13 December 2026; 5,639 species): 478 Sohncke (8.5%), 772
  non-centrosymmetric achiral, 4,307 centrosymmetric, 82 tied. New inputs
  `rruff_ima_species_class_counts.csv`, `rruff_ima_coverage.csv`,
  `rruff_symbols_mapped_by_hand.csv`; the counts were made in the browser with
  `02_scripts/rruff_ima_aggregate_in_browser.js`.
- Biominerals: earlandite (P-1) and guanine (No. 14) are now classified from their RRUFF
  records, so the full list has 42 phases (2 Sohncke, 6 non-centrosymmetric achiral, 34
  centrosymmetric). `rruff_biomineral_crosscheck.csv`: for all 40 phases that are mineral
  species the space group used agrees with the most frequent one in the RRUFF records.
- Statistics: the binomial tests now use the species-level background (Sohncke p = 0.58;
  no inversion centre p = 0.71); scenarios E0-E7; Figure 1 has a row for all minerals.
- Original scripts: the scripts of the first analysis (30 November 2026), their saved outputs,
  the 22 COD downloads and the labelled COD table are in `06_original_scripts/`.
  `chiral_validation.py` checks every input table against them (section 3e).
- Correction: among the geogenic-or-unspecified COD entries, 234 are centrosymmetric and one
  (COD 1010760, pyrite) has no space group; earlier versions counted 235 centrosymmetric.
  `cod_origin_counts.csv` has a new column `no_space_group`; shares and tests use the entries
  with a space group. No test result changes.
- Cluster step: the any-member count (20 of 23,658 clusters) and a worst-case bound (99.78%)
  are reported; ties in resolution (952 clusters) never change a class.
- Figure 3 gives the full-list counts; Figure 2 has two-line tick labels.
- 94 consistency checks, all passing.

## 1.1.0 - 13 December 2026

State of the analysis for the manuscript prepared for Acta Crystallographica Section B.

- Biominerals: every entry of the published list of biogenic minerals (Weiner & Dove, 2003,
  Table 1; 56 entries) has a decision in `01_input/biominerals_systematic.csv`. Forty phases
  have a space group (the full list); the 23 phases of version 1.0.0 are the core set inside it.
  Full list: 2 Sohncke, 6 non-centrosymmetric achiral, 32 centrosymmetric phases.
- PDB: the three entries without a statement in their metadata were followed up
  (`01_input/non_sohncke_pdb_manual_review.csv`); two are racemic by inference only.
- Statistics: Jeffreys posterior of the Sohncke share, selection check (core set against the
  rest of the list), scenarios E0-E8, power for 40 phases. Table 4 and Figures 1 and 4 use the full list.
- Space groups read in the papers: Swainson (2008) in full; Ballirano et al. (2001) first page.
- 53 consistency checks, all passing.

## 1.0.0 - first public release (13 December 2026)

State of the analysis after the second revision of the manuscript.

- Biomineral table: 27 phases, 23 with an agreed space group. Bassanite (I2) and
  calcium carbonate hemihydrate (P2₁/c) added; monohydrocalcite counted in its
  ordered structure P3₁; one source per row for structure and occurrence.
- Property audit: piezoelectricity and second-harmonic generation separated;
  SHG also evaluated under Kleinman symmetry (point groups 422 and 622 excluded).
- Statistics: Holm adjustment over the three exploratory mineral tests;
  entry-level database comparisons reported as descriptions; seven sensitivity
  scenarios and four assumed background rates.
- Figures 1-4 drawn by `chiral_validation.py`.
- The 69 PDB entries outside the Sohncke groups are classified from their
  deposition metadata (downloaded 13 December 2026).
- 43 consistency checks, all passing.

## Earlier, unpublished versions

- 30 November 2026: first revision (21 phases; exact tests; per-space-group PDB counts).
