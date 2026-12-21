# Statistical replay from prepared inputs

These are supplemental analyses, not a new primary endpoint. Start in the
repository root. Use an environment separate from the figure renderer.
The replay was tested with Python 3.14.6 and the packages in this directory.
Use the [baseline pipeline](../../analysis/README.md) and its own environment
to produce the inputs described in [INPUT_LAYOUT](../../analysis/INPUT_LAYOUT.md).
The supplemental scripts do not download participant data.

```sh
python3.14 -m venv .venv-replay
. .venv-replay/bin/activate
python -m pip install -r revision/statistics/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MPLBACKEND=Agg
```

Set these shell variables to absolute paths. Use a fresh output directory
outside the checkout. Only prepare the inputs for blocks you run.

- `RESULTS`: existing baseline results directory containing cptac/, scrna/,
  threeca/, scrna_combined/ and spatial/. The CPTAC input manifests must
  resolve to the local prepared matrices: update the path fields for your
  filesystem without changing the recorded SHA-256 values.
- `R02_OUT`: new private results directory. Logs, input manifests and
  per-case/per-donor intermediates may contain local paths and IDs. Do not
  publish this directory.
- `CLINICAL_META` and `HISTORICAL_LISTS`: the ten PDC clinical metadata files
  and LinkedOmics tumor lists for the matching block. See the naming maps in
  audit_cptac_case_level_flow.py and audit_cptac_standardization_rc4.py.
- `AP`: prepared proteogenomics directory; `CRC_H5AD`: original colorectal
  single-cell file for source 4d82bd8e-8827-410b-8fc7-685b7dd92585, SHA-256
  5dbbcceb50e651bafc7860573762c27bbc554c7b84300da4865ac09b0ce203a7.
  See [input manifests](../../analysis/input_manifests/) and [data sources](../../DATA_SOURCES.md).
  Source-specific access rules and input preparation remain applicable.

```sh
export R02_CPTAC="${RESULTS:?set RESULTS}/cptac"
export R02_OUT="${R02_OUT:?set R02_OUT}"
D=revision/statistics
G=tables/supplementary/S1_ProgramGenes.csv
```

## CPTAC

```sh
python "$D/adjust.py"
python "$D/paired.py"
python "$D/coverage.py"
python "$D/evidence.py"
python "$D/check_results.py" "$R02_OUT" --only cptac
```

Use n >= 20 with at least three distinct values on each side. The grid has
160 comparisons, of which 129 are evaluable. The S10 export keeps 645 fits,
not the 155 non-evaluable model placeholders. All 480 tertile rows remain.
M1 adjusts for purity; M2 for immune score; M3 for both; M4 for purity, T-cell
and myeloid estimates; M5 for all four. These proxies are not independent.
Use rho_same_cases as the reference for delta. The approximate two-sided
partial-correlation test uses n-k-2 degrees of freedom. BH is applied per
model across the two layers; q_all_models uses all 645 fits. M1 and M4
also have 9,999 reduced-model residual permutations. Percentile intervals
use 4,000 case resamples. paired.py resamples synchronously within each
cancer and keeps shared case draws across comparisons (seed 20261216).
The median of differences is not the difference of medians.

## Optional clinical linkage and RNA-only standardization

```sh
python "$D/audit_cptac_case_level_flow.py" \
  --selected-sample-map "$R02_CPTAC/cptac_selected_sample_map_v2.csv" \
  --clinical-meta-dir "${CLINICAL_META:?set CLINICAL_META}" --output-dir "$R02_OUT/flow"
python "$D/audit_cptac_standardization_rc4.py" --locked-analysis-root . \
  --input-manifest "$R02_CPTAC/cptac_input_files_v2.csv" \
  --selected-sample-map "$R02_CPTAC/cptac_selected_sample_map_v2.csv" \
  --baseline-registry "$R02_CPTAC/cptac_primary_concordance_registry_v2.csv" \
  --signature-table "$G" --case-flow "$R02_OUT/flow/CPTAC_CASE_LEVEL_FLOW.csv" \
  --linkedomics-dir "${HISTORICAL_LISTS:?set HISTORICAL_LISTS}" --output-dir "$R02_OUT/standardization"
python "$D/evidence.py" --standardization-dir "$R02_OUT/standardization"
python "$D/check_results.py" "$R02_OUT" --only matching
```

The stricter matching audit is at the case level, not proof of aliquot identity.
S14 separates four matching rules from three RNA standardization schemes.

## APOLLO, spatial summaries and single-cell tissue restriction

```sh
python "$D/audit_apollo_missingness.py" \
  --rna-archive "${AP:?set AP}/APOLLO_LUAD_RNA_quant_files_20181226.tar.gz" \
  --proteome "$AP/APOLLO1_Level3_Gprot_v061418_n87.csv" \
  --phosphoproteome "$AP/APOLLO1_Phospho_Level3_n87.csv" \
  --signature-table analysis/definitions/signature_gene_sets_v0_1.csv \
  --baseline-registry tables/supplementary/S7_APOLLO.csv --output-dir "$R02_OUT/apollo"
python "$D/audit_apollo_min_effective_genes.py" \
  --scores "$R02_OUT/apollo/apollo_scheme_program_scores.csv" --output-dir "$R02_OUT/apollo"
python "$D/check_results.py" "$R02_OUT" --only apollo

python "$D/spatial.py" --spatial-dir "$RESULTS/spatial" --output-dir "$R02_OUT"
python "$D/check_results.py" "$R02_OUT" --only spatial

python "$D/rerun_crc_tumor_tissue_rc4.py" --repo-root . --h5ad "${CRC_H5AD:?set CRC_H5AD}" \
  --signature-table "$G" --baseline-scrna-scores "$RESULTS/scrna/scrna_signature_scores_v0_7.csv" \
  --baseline-threeca-scores "$RESULTS/threeca/threeca_signature_scores_v0_8.csv" \
  --baseline-within-registry "$RESULTS/scrna_combined/public_scrna_within_source_wilcoxon_registry_v2.csv" \
  --output-dir "$R02_OUT/crc"
python "$D/check_results.py" "$R02_OUT" --only crc
```

APOLLO: S17 combines the original 24 registry entries with 48 LUAD scheme
and 48 coverage entries. The check compares the two new sets of 48.
Spatial: S9b reconstructs the contrasts from the prepared sample summaries,
not from a new spatial assay. CRC: tissue selection is recomputed from H5AD;
the other sources are retained from the prepared score files. Use 14 source
by cancer groups, not ten independent studies.

Run `python revision/statistics/check_results.py "$R02_OUT"` after all blocks.
This compares 14 groups of outputs against the included estimates by key,
including missing values, with rtol 1e-9 and atol 1e-12. It does not replace
the baseline pipeline, rerun TCGA, or validate publication claims. The
renderer always reads frozen TSV files, never private replay outputs.
