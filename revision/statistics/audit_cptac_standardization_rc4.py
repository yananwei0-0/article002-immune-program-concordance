#!/usr/bin/env python3
"""Audit CPTAC z-score fit sets and rerun only the locked rc3 primary registry."""

from __future__ import annotations

import argparse
import hashlib
import importlib
import json
import re
import sys
import warnings
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd


SCHEMES = [
    "rc3_all_header_selected",
    "rna_verified_non_tumor_excluded",
    "rna_final_matched_current_pdc_tumor_fit",
]

RNA_LAYER = "transcriptomics"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--locked-analysis-root", required=True)
    parser.add_argument("--input-manifest", required=True)
    parser.add_argument("--selected-sample-map", required=True)
    parser.add_argument("--baseline-registry", required=True)
    parser.add_argument("--signature-table", required=True)
    parser.add_argument("--case-flow", required=True)
    parser.add_argument("--linkedomics-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    return parser.parse_args()


def sha256_file(path: Path, chunk: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(chunk):
            digest.update(block)
    return digest.hexdigest()


def truth(value: object) -> bool:
    return str(value).strip().lower() in {"true", "yes", "1"}


def load_locked_runner(root: Path):
    code_dir = root / "analysis" / "code"
    src_dir = root / "analysis" / "src"
    sys.path.insert(0, str(src_dir))
    sys.path.insert(0, str(code_dir))
    return importlib.import_module("run_cptac_v2")


def load_historical_tumor_lists(root: Path) -> dict[str, set[str]]:
    prefix = {
        "brca": "BRCA",
        "ccrcc": "CCRCC",
        "coad": "COAD",
        "gbm": "GBM",
        "hnscc": "HNSCC",
        "lscc": "LSCC",
        "luad": "LUAD",
        "ov": "OV",
        "pdac": "PDAC",
        "ucec": "UCEC",
    }
    output: dict[str, set[str]] = {}
    for cancer, token in prefix.items():
        path = root / f"{token}_Tumor_CaseList.txt"
        cases = {
            line.strip().split("\t")[0]
            for line in path.read_text(encoding="utf-8", errors="replace").splitlines()
            if line.strip() and not line.strip().isdigit()
        }
        output[cancer] = cases
    return output


def classify_case_provenance(case_flow: pd.DataFrame, historical: dict[str, set[str]]) -> pd.DataFrame:
    out = case_flow.copy()
    out["historical_linkedomics_tumor_list"] = [
        str(row.case_id) in historical.get(str(row.cancer), set()) for row in out.itertuples(index=False)
    ]
    out["rna_explicit_tumor_suffix"] = out["rna_sample_id"].astype(str).str.contains(r"(?:_T|-T)$", regex=True)
    classes: list[str] = []
    for row in out.itertuples(index=False):
        if truth(row.pdc_tumor_yes):
            classes.append("verified_current_pdc_tumor")
        elif truth(row.pdc_normal_yes) and truth(row.pdc_meta_row):
            classes.append("verified_current_pdc_non_tumor")
        elif bool(row.historical_linkedomics_tumor_list):
            classes.append("historical_linkedomics_tumor_record")
        elif bool(row.rna_explicit_tumor_suffix):
            classes.append("rna_source_tumor_suffix_current_metadata_absent")
        elif truth(row.rna_selected) and not truth(row.pdc_meta_row):
            classes.append("current_version_absent_identity_unresolved")
        elif truth(row.pdc_meta_row):
            classes.append("current_pdc_non_tumor_or_unresolved")
        else:
            classes.append("other")
    out["identity_evidence_class"] = classes
    out["affirmatively_non_tumor"] = out["identity_evidence_class"].eq("verified_current_pdc_non_tumor")
    out["affirmatively_non_tumor_rna_selected"] = out["affirmatively_non_tumor"] & out["rna_selected"].map(truth)
    return out


def zscore_from_fit(values: np.ndarray, fit_mask: np.ndarray) -> np.ndarray:
    if fit_mask.sum() < 2:
        raise RuntimeError(f"z-score fit set has only {int(fit_mask.sum())} samples")
    fit = values[:, fit_mask]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        means = np.nanmean(fit, axis=1, keepdims=True)
        std = np.nanstd(fit, axis=1, ddof=1, keepdims=True)
    std[(std == 0) | ~np.isfinite(std)] = np.nan
    # Genes that are absent from an assay layer intentionally remain NaN.
    # Suppress only the expected element-wise warning from those NaN cells;
    # the fit-set size and zero-variance conditions are handled above.
    with np.errstate(invalid="ignore", divide="ignore"):
        return (values - means) / std


def scores_from_z(
    locked: Any,
    z: np.ndarray,
    samples: list[str],
    feature_ids: list[str],
    cancer: str,
    layer: str,
    program_maps: dict[str, dict[str, set[str]]],
) -> pd.DataFrame:
    stable_to_rows: dict[str, list[int]] = defaultdict(list)
    for idx, feature_id in enumerate(feature_ids):
        ensg = locked.stable_ensg(feature_id)
        if ensg:
            stable_to_rows[ensg].append(idx)
    rows: list[dict[str, object]] = []
    for program in locked.PROGRAMS:
        gene_arrays: list[np.ndarray] = []
        for gene in sorted(program_maps[program]):
            indices = sorted(
                {
                    idx
                    for ensg in program_maps[program][gene]
                    for idx in stable_to_rows.get(ensg, [])
                }
            )
            if not indices:
                continue
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                gene_arrays.append(np.nanmean(z[indices, :], axis=0))
        if not gene_arrays:
            continue
        gene_matrix = np.vstack(gene_arrays)
        gene_nonmissing = np.isfinite(gene_matrix).sum(axis=0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            score = np.nanmean(gene_matrix, axis=0)
        score[gene_nonmissing < locked.MIN_GENES] = np.nan
        for col, sample_id in enumerate(samples):
            rows.append(
                {
                    "cancer": cancer,
                    "layer": layer,
                    "program": program,
                    "program_label": locked.PROGRAM_LABELS[program],
                    "sample_id": sample_id,
                    "normalized_case_id": locked.normalize_case_id(sample_id),
                    "gene_equal_score": score[col],
                    "nonmissing_gene_count": int(gene_nonmissing[col]),
                }
            )
    return pd.DataFrame(rows)


def case_sets(selected: pd.DataFrame, provenance: pd.DataFrame) -> tuple[dict[tuple[str, str], set[str]], dict[str, set[str]], dict[str, set[str]]]:
    selected_sets = {
        (cancer, layer): set(group["normalized_case_id"].astype(str))
        for (cancer, layer), group in selected.groupby(["cancer", "layer"], sort=False)
    }
    final_matched: dict[str, set[str]] = {}
    current_tumor: dict[str, set[str]] = {}
    for cancer in sorted(selected["cancer"].unique()):
        rna = selected_sets[(cancer, "transcriptomics")]
        protein = selected_sets[(cancer, "proteomics")]
        phospho = selected_sets[(cancer, "phosphoproteomics")]
        final_matched[cancer] = (rna & protein) | (rna & phospho)
        current_tumor[cancer] = set(
            provenance.loc[
                provenance["cancer"].eq(cancer) & provenance["pdc_tumor_yes"].map(truth),
                "case_id",
            ].astype(str)
        )
    return selected_sets, final_matched, current_tumor


def build_layer_flow(selected_sets: dict[tuple[str, str], set[str]], final_matched: dict[str, set[str]], current_tumor: dict[str, set[str]]) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for cancer in sorted(final_matched):
        rna = selected_sets[(cancer, "transcriptomics")]
        protein = selected_sets[(cancer, "proteomics")]
        phospho = selected_sets[(cancer, "phosphoproteomics")]
        rp = rna & protein
        rpp = rna & phospho
        rows.append(
            {
                "cancer": cancer,
                "rna_selected_n": len(rna),
                "protein_selected_n": len(protein),
                "phosphoprotein_selected_n": len(phospho),
                "rna_protein_matched_n": len(rp),
                "rna_phosphoprotein_matched_n": len(rpp),
                "matched_layer_union_n": len(rp | rpp),
                "three_layer_intersection_n": len(rna & protein & phospho),
                "matched_union_equals_three_layer_intersection": (rp | rpp) == (rna & protein & phospho),
                "matched_union_current_pdc_tumor_n": len((rp | rpp) & current_tumor[cancer]),
                "matched_union_not_current_pdc_tumor_n": len((rp | rpp) - current_tumor[cancer]),
            }
        )
    frame = pd.DataFrame(rows)
    total = {"cancer": "ALL"}
    for col in frame.columns:
        if col.endswith("_n"):
            total[col] = int(frame[col].sum())
    total["matched_union_equals_three_layer_intersection"] = bool(
        frame["matched_union_equals_three_layer_intersection"].all()
    )
    frame = pd.concat([frame, pd.DataFrame([total])], ignore_index=True)
    return frame


def main() -> int:
    args = parse_args()
    output = Path(args.output_dir).resolve()
    output.mkdir(parents=True, exist_ok=True)
    locked_root = Path(args.locked_analysis_root).resolve()
    locked = load_locked_runner(locked_root)

    manifest = pd.read_csv(args.input_manifest, dtype=str).fillna("")
    selected = pd.read_csv(args.selected_sample_map, dtype=str).fillna("")
    baseline = pd.read_csv(args.baseline_registry)
    case_flow = pd.read_csv(args.case_flow, dtype=str).fillna("")
    historical = load_historical_tumor_lists(Path(args.linkedomics_dir).resolve())
    provenance = classify_case_provenance(case_flow, historical)
    provenance.to_csv(output / "CPTAC_CASE_PROVENANCE_RC4.csv", index=False)

    selected_sets, final_matched, current_tumor = case_sets(selected, provenance)
    layer_flow = build_layer_flow(selected_sets, final_matched, current_tumor)
    layer_flow.to_csv(output / "CPTAC_LAYER_CASE_FLOW_RC4.csv", index=False)

    _, program_maps, _ = locked.load_program_maps(Path(args.signature_table).resolve())
    non_tumor_by_cancer = {
        cancer: set(
            provenance.loc[
                provenance["cancer"].eq(cancer) & provenance["affirmatively_non_tumor_rna_selected"],
                "case_id",
            ].astype(str)
        )
        for cancer in selected["cancer"].unique()
    }

    score_frames: dict[str, list[pd.DataFrame]] = {scheme: [] for scheme in SCHEMES}
    fit_rows: list[dict[str, object]] = []
    input_checks: list[dict[str, object]] = []
    for item in manifest.itertuples(index=False):
        cancer, layer = str(item.cancer), str(item.layer)
        path = Path(str(item.path))
        if not path.exists():
            raise FileNotFoundError(path)
        observed_hash = sha256_file(path)
        hash_match = observed_hash == str(item.sha256)
        input_checks.append(
            {
                "cancer": cancer,
                "layer": layer,
                "path": str(path),
                "expected_sha256": str(item.sha256),
                "observed_sha256": observed_hash,
                "sha256_match": hash_match,
            }
        )
        if not hash_match:
            raise RuntimeError(f"Input hash mismatch: {path}")

        samples_all, feature_ids, values_all = locked.read_matrix(path)
        keep_indices, _ = locked.select_unique_samples(samples_all, layer, cancer)
        samples = [samples_all[i] for i in keep_indices]
        values = values_all[:, keep_indices]
        case_ids = np.asarray([locked.normalize_case_id(x) for x in samples], dtype=object)
        # The manuscript-defined rc4 sensitivity changes only the RNA reference
        # population. Protein and phosphoprotein matrices were already restricted
        # to eligible tumors by the locked rc3 pipeline and therefore retain their
        # locked all-selected fit sets in every sensitivity scheme.
        all_selected = set(case_ids)
        if layer == RNA_LAYER:
            fit_cases = {
                "rc3_all_header_selected": all_selected,
                "rna_verified_non_tumor_excluded": all_selected - non_tumor_by_cancer[cancer],
                "rna_final_matched_current_pdc_tumor_fit": final_matched[cancer] & current_tumor[cancer],
            }
        else:
            fit_cases = {scheme: all_selected for scheme in SCHEMES}
        for scheme in SCHEMES:
            mask = np.asarray([case_id in fit_cases[scheme] for case_id in case_ids], dtype=bool)
            z = zscore_from_fit(values, mask)
            scored = scores_from_z(locked, z, samples, feature_ids, cancer, layer, program_maps)
            scored["standardization_scheme"] = scheme
            score_frames[scheme].append(scored)
            excluded = sorted(set(case_ids) - fit_cases[scheme])
            fit_rows.append(
                {
                    "standardization_scheme": scheme,
                    "cancer": cancer,
                    "layer": layer,
                    "sensitivity_target_layer": RNA_LAYER,
                    "refit_applied": bool(layer == RNA_LAYER and scheme != "rc3_all_header_selected"),
                    "fit_set_definition": (
                        scheme
                        if layer == RNA_LAYER
                        else "locked_rc3_all_selected_eligible_tumors"
                    ),
                    "selected_sample_n": len(samples),
                    "zscore_fit_sample_n": int(mask.sum()),
                    "excluded_from_zscore_fit_n": len(excluded),
                    "excluded_case_ids": ";".join(excluded),
                    "affirmatively_non_tumor_excluded_n": len(set(excluded) & non_tumor_by_cancer[cancer]),
                    "unresolved_current_metadata_absent_excluded_n": int(
                        (
                            provenance["case_id"].isin(excluded)
                            & provenance["identity_evidence_class"].isin(
                                [
                                    "rna_source_tumor_suffix_current_metadata_absent",
                                    "current_version_absent_identity_unresolved",
                                ]
                            )
                        ).sum()
                    ),
                }
            )

    pd.DataFrame(input_checks).to_csv(output / "CPTAC_INPUT_HASH_CHECKS_RC4.csv", index=False)
    fit_registry = pd.DataFrame(fit_rows)
    fit_registry.to_csv(output / "CPTAC_STANDARDIZATION_FIT_SETS.csv", index=False)

    registries: list[pd.DataFrame] = []
    score_exports: list[pd.DataFrame] = []
    for scheme in SCHEMES:
        scores = pd.concat(score_frames[scheme], ignore_index=True)
        score_exports.append(scores)
        matched = locked.make_matched(scores, "gene_equal_score")
        registry = locked.build_registry(
            matched,
            f"cptac_rc4_{scheme}_10_cancers_x_8_programs_x_2_layers",
            calibrated_primary=True,
        )
        registry["standardization_scheme"] = scheme
        registries.append(registry)
    all_scores = pd.concat(score_exports, ignore_index=True)
    all_scores.to_csv(output / "CPTAC_PROGRAM_SCORES_RC4.csv.gz", index=False, compression="gzip")
    registry = pd.concat(registries, ignore_index=True)
    registry.to_csv(output / "CPTAC_STANDARDIZATION_REGISTRY_RC4.csv", index=False)

    keys = ["cancer", "program", "comparison_layer"]
    baseline_cols = keys + [
        "status",
        "complete_pair_n",
        "spearman_rho",
        "ci_lower",
        "ci_upper",
        "p_value",
        "q_value_bh",
    ]
    comparisons: list[pd.DataFrame] = []
    for scheme in SCHEMES:
        current = registry.loc[registry["standardization_scheme"].eq(scheme), baseline_cols].copy()
        merged = baseline[baseline_cols].merge(current, on=keys, suffixes=("_rc3", "_rc4"), validate="one_to_one")
        merged["standardization_scheme"] = scheme
        merged["rho_delta"] = merged["spearman_rho_rc4"] - merged["spearman_rho_rc3"]
        merged["abs_rho_delta"] = merged["rho_delta"].abs()
        both_finite = merged["spearman_rho_rc3"].notna() & merged["spearman_rho_rc4"].notna()
        merged["direction_changed"] = both_finite & (
            np.sign(merged["spearman_rho_rc3"]) != np.sign(merged["spearman_rho_rc4"])
        )
        merged["fdr_significance_changed"] = (merged["q_value_bh_rc3"] < 0.05) != (merged["q_value_bh_rc4"] < 0.05)
        merged["status_changed"] = merged["status_rc3"] != merged["status_rc4"]
        merged["complete_pair_n_changed"] = merged["complete_pair_n_rc3"] != merged["complete_pair_n_rc4"]
        comparisons.append(merged)
    comparison = pd.concat(comparisons, ignore_index=True)
    comparison.to_csv(output / "CPTAC_STANDARDIZATION_COMPARISON_RC4.csv", index=False)

    rc3_check = comparison[comparison["standardization_scheme"].eq("rc3_all_header_selected")]
    sensitivity = comparison[~comparison["standardization_scheme"].eq("rc3_all_header_selected")]
    sensitivity_fit_rows = fit_registry[
        ~fit_registry["standardization_scheme"].eq("rc3_all_header_selected")
    ]
    non_rna_fit_rows = sensitivity_fit_rows[~sensitivity_fit_rows["layer"].eq(RNA_LAYER)]
    unmatched = provenance[provenance["relation_class"].eq("rna_outside_pdc_meta")]
    ov_normal_ids = sorted(
        provenance.loc[provenance["affirmatively_non_tumor_rna_selected"], "case_id"].astype(str).tolist()
    )
    validation = {
        "schema": "ARTICLE002_CPTAC_STANDARDIZATION_AUDIT_V2_RNA_ONLY_REFIT",
        "input_hash_failure_n": int(sum(not row["sha256_match"] for row in input_checks)),
        "rc3_registry_row_n": int(len(rc3_check)),
        "rc3_finite_p_n": int(baseline["p_value"].notna().sum()),
        "rc3_reproduction_max_abs_rho_delta": float(rc3_check["abs_rho_delta"].max(skipna=True)),
        "rc3_reproduction_direction_change_n": int(rc3_check["direction_changed"].fillna(False).sum()),
        "rc3_reproduction_fdr_change_n": int(rc3_check["fdr_significance_changed"].fillna(False).sum()),
        "matched_union_case_n": int(layer_flow.loc[layer_flow["cancer"].eq("ALL"), "matched_layer_union_n"].iloc[0]),
        "three_layer_intersection_case_n": int(layer_flow.loc[layer_flow["cancer"].eq("ALL"), "three_layer_intersection_n"].iloc[0]),
        "matched_union_equals_three_layer_intersection": bool(layer_flow["matched_union_equals_three_layer_intersection"].fillna(True).all()),
        "affirmatively_non_tumor_case_ids": ov_normal_ids,
        "affirmatively_non_tumor_case_n": len(ov_normal_ids),
        "affirmatively_non_tumor_in_final_matched_n": int(
            sum(case in set().union(*final_matched.values()) for case in ov_normal_ids)
        ),
        "current_pdc_unmatched_rna_case_n": int(len(unmatched)),
        "unmatched_with_rna_tumor_suffix_n": int(unmatched["rna_explicit_tumor_suffix"].sum()),
        "unmatched_without_rna_tumor_suffix_n": int((~unmatched["rna_explicit_tumor_suffix"]).sum()),
        "unmatched_in_historical_linkedomics_tumor_list_n": int(unmatched["historical_linkedomics_tumor_list"].sum()),
        "sensitivity_direction_change_n": int(sensitivity["direction_changed"].fillna(False).sum()),
        "sensitivity_fdr_change_n": int(sensitivity["fdr_significance_changed"].fillna(False).sum()),
        "sensitivity_status_change_n": int(sensitivity["status_changed"].fillna(False).sum()),
        "sensitivity_max_abs_rho_delta": float(sensitivity["abs_rho_delta"].max(skipna=True)),
        "material_effect_threshold_for_audit": 0.05,
        "sensitivity_abs_rho_delta_ge_0_05_n": int((sensitivity["abs_rho_delta"] >= 0.05).sum()),
        "sensitivity_target_layer": RNA_LAYER,
        "sensitivity_refit_layer_values": sorted(
            sensitivity_fit_rows.loc[sensitivity_fit_rows["refit_applied"], "layer"].unique().tolist()
        ),
        "non_rna_sensitivity_fit_rows_n": int(len(non_rna_fit_rows)),
        "non_rna_sensitivity_fit_sample_count_changed_n": int(
            (non_rna_fit_rows["zscore_fit_sample_n"] != non_rna_fit_rows["selected_sample_n"]).sum()
        ),
    }
    validation["rna_only_refit_contract_pass"] = bool(
        validation["sensitivity_refit_layer_values"] == [RNA_LAYER]
        and validation["non_rna_sensitivity_fit_sample_count_changed_n"] == 0
    )
    validation["rc3_reproduction_pass"] = bool(
        validation["input_hash_failure_n"] == 0
        and validation["rc3_registry_row_n"] == 160
        and validation["rc3_reproduction_max_abs_rho_delta"] <= 1e-12
        and validation["rc3_reproduction_direction_change_n"] == 0
        and validation["rc3_reproduction_fdr_change_n"] == 0
        and validation["rna_only_refit_contract_pass"]
    )
    (output / "CPTAC_STANDARDIZATION_VALIDATION.json").write_text(
        json.dumps(validation, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(validation, ensure_ascii=False, indent=2))
    return 0 if validation["rc3_reproduction_pass"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
