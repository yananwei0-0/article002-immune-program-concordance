# Changelog

## 1.0.0 — 2026-12-21

- First stable code and derived-results release. Start in `revision/`.
- Provide 23 frozen TSV files and scripts for five main and six supplementary
  figures, separate from the baseline workbook and legacy manuscript.
- Add composition adjustment, synchronized case resampling, paired-layer
  comparisons, matching, coverage, heterogeneity and RNA-standardization checks.
- Include the revised colorectal tissue selection, source-specific single-cell
  contrasts, APOLLO sensitivity analyses and spatial contrast reconstruction.
- Record the statistical comparison protocol and distinguish exact raster
  bytes from documented platform-specific decoded-pixel checks.
- Retain the numerical inputs and analysis code of commit `938d28e` unchanged.

## 1.0.0-rc3 — 2026-10-02

- Added the principal CPTAC, TCGA, APOLLO, single-cell/3CA, and spatial scientific-analysis code.
- Added a unified public-input stage runner and documented input layout.
- Added a 14-registry numerical parity gate; the retained historical real-source outputs pass 14/14 comparisons with the locked publication tables.
- Parameterized machine-local paths and added analysis-layer portability/secret validation.
- Updated the manuscript availability statement to describe the expanded reproducibility boundary accurately.

## 1.0.0-rc2 — 2026-10-02

- Made the audited repository public and added the permanent repository URL to the manuscript.
- Added the fixed GitHub Release identifier used for submission.
- Retained named-author and Zenodo DOI completion for the final author-controlled release.

## 1.0.0-rc1 — 2026-09-29

- Added the consolidated 22-table CSV export and manifest.
- Added a manuscript release candidate with populated main tables and supplementary index.
- Corrected the RNA–protein result to distinguish 77/77 positive estimates from 76/77 FDR-supported estimates.
- Removed the unsupported acetylation label from the workbook contents.
- Replaced unsupported prespecification wording with fixed, registered, or analysis-locked terminology.
- Corrected the single-cell source-registry and Figure S5 references.
- Fixed pandas 3 compatibility by copying pivoted arrays before in-place masking.
- Rebuilt all 10 figures under the exact locked environment.
- Added provenance, release metadata, checksums, and automated validation.
