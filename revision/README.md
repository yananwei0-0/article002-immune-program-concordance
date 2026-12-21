# Cross-omic correlations of tumor immune programs in ten CPTAC cancer cohorts

This directory contains the revised analysis and figure materials. Start from
the repository root. The two routes have different inputs and different claims.

## 1. Rebuild figures from the locked estimates

Use Python 3.12 in an isolated environment. These commands do not download
molecular data, refit models or change the input tables.

```sh
python3.12 -m venv .venv-figures
. .venv-figures/bin/activate
python -m pip install -r revision/figures/requirements.txt
python revision/figures/run_all_figures.py
python revision/figures/verify_figures.py --portable
```

Outputs: 11 PNG previews, 11 vector PDFs and 11 600-dpi TIFFs in
`revision/figures/Figures/`. They are generated locally, not tracked.
[Input tables](figures/Supplementary_Tables/) are UTF-8 TSVs. The
[reference manifest](figures/Reproduction_Manifest.json) locks the four
plotting scripts and all 23 input tables. No participant-level analysis is
performed by the plotter.

Without `--portable`, the verifier requires the reference Linux TIFF and PNG
file hashes. In both modes it checks the input hashes, TIFF dimensions and
resolution, single-page PDF text and rendered pixels (144 dpi), and absence of
embedded raster images. The portable test compares exact decoded RGBA hashes
against [listed reference renders](figures/Raster_references.json). It does not
use a similarity cutoff. With the same package versions on macOS all 11 PDFs
matched the rendering and text tests. PNG encoding differed. Only Figure 3 had
a decoded difference: 849 PNG pixels and 955 TIFF pixels, by at most one RGB
level out of 255; these two macOS hashes are separately identified. This is
not byte-for-byte reproduction of every image on every platform.

## Figure and table map

File stems below refer to [Supplementary_Tables](figures/Supplementary_Tables/).
Use the column names and identifiers, not the physical row order.

| Panel | Data | Interpretation |
|---|---|---|
| 1, S1 | S3: primary_correlations | 160 registered cancer/program/layer comparisons, 129 evaluable. Missing estimates are not zeros. |
| 2 | S10: partial_spearman, S12: purity_tertiles, S13: synchronized_bootstrap, S3 | Compare adjusted estimates to their own same-case baseline. |
| 3 | S3, S16: heterogeneity_sensitivity, S4a_FeatureSens | Gene-equal vs feature-row estimates: 129 jointly evaluable. Heterogeneity is descriptive. |
| 4 | S6b_TCGA_Summary, S17: apollo_sensitivity | Separate RNA context and APOLLO estimates. Select is_ifng_9=1 for the nine LUAD sensitivity estimates, not nine studies. |
| 5 | S18: single_cell_contrasts, S9b_Spatial_Sample_Level_Contrasts, S9_Spatial_BRCA | Source-specific paired contrasts, then four descriptive spatial samples. Do not add repeated denominator fields. |
| S2 | S5_ResidualContext | Residual context is distinct from adjusted cross-omic correlations. |
| S3 | S6a_TCGA_Full, S6c_TCGA_Anchors | RNA metrics and selected anchors, not independent cross-omic validation. |
| S4 | S6d_TCGA_Subtypes | Includes the small descriptive C5 group. |
| S5 | Figure_S5_Source_Resolved, Source_Alias | Group by cancer and source alias, not alias alone. |
| S6 | S4b_Threshold1, S3 | 158 evaluable at one gene; only 129 paired with the three-gene threshold. |

Additional tables: S10_Model_Summary; S11 matched_layers (protein minus
phosphoprotein correlation within the same cases); S14 matching_sensitivity
(case linkage and RNA standardization are separate analyses); S15
gene_coverage_sensitivity (within-pair and fixed common genes). S17 includes
the original S7 registry and sensitivity analyses. S18 replaces the older S8b
for source-specific results. Use the revised [support files](support/) for
the global descriptive summary, donor provenance, colorectal tumor-tissue
flow and spatial classification/counts, not the old single-cell tables.
[S1, S2, S4c and S4d](../tables/supplementary/) remain baseline references.
The additional CPTAC layer flow is in [support/](support/).

## 2. Replay statistics from prepared data

See [statistics/README.md](statistics/README.md) for inputs, checks, and scope.
The [original upstream analysis](../analysis/README.md) supplies the prepared
registries. The root workbook, ten old plots and root manuscript are not the
source for the revised figures. No identifiable clinical crosswalk or raw matrix
is included. See the [data access](../DATA_ACCESS.md) and [license](../LICENSE.md)
boundaries.

These are rank correlations, not measurement agreement or proof of regulation.
Composition variables are expression-derived proxies. Phosphoprotein abundance
is not phosphorylation activity. No independence across external resources is
inferred from matching cancer labels.
