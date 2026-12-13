# Changelog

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
