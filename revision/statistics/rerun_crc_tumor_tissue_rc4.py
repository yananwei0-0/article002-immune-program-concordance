#!/usr/bin/env python3
"""Rebuild the Pelka CRC source from author annotations and tumor-tissue records."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import re
import shutil
import sys
import time
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd


CRC_SOURCE_ID = "4d82bd8e-8827-410b-8fc7-685b7dd92585"
IMMUNE_CLUSTER_TOP = {"TNKILC", "Myeloid", "Plasma", "B", "Mast"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", required=True)
    parser.add_argument("--h5ad", required=True)
    parser.add_argument("--signature-table", required=True)
    parser.add_argument("--baseline-scrna-scores", required=True)
    parser.add_argument("--baseline-threeca-scores", required=True)
    parser.add_argument("--baseline-within-registry", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--chunk-rows", type=int, default=2000)
    parser.add_argument("--min-group-cells", type=int, default=20)
    parser.add_argument("--min-signature-genes", type=int, default=3)
    return parser.parse_args()


def sha256_file(path: Path, chunk: int = 4 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(chunk):
            digest.update(block)
    return digest.hexdigest()


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def truth(value: object) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes"}


def classify_obs(obs: pd.DataFrame) -> pd.DataFrame:
    out = obs.copy()
    disease_tumor = out["disease"].astype(str).str.casefold().eq("colon adenocarcinoma")
    disease_normal = out["disease"].astype(str).str.casefold().eq("normal")
    patient_type = out["PatientTypeID"].astype(str).str.strip()
    tumor_sample = patient_type.str.contains(r"_T(?:A|B)?$", regex=True, na=False)
    normal_sample = patient_type.str.endswith("_N", na=False)
    cluster_top = out["ClusterTop"].astype(str).str.strip()
    cluster_mid = out["ClusterMidway"].astype(str).str.strip()
    cluster_full = out["ClusterFull"].astype(str).str.strip()

    malignant = (
        disease_tumor
        & tumor_sample
        & cluster_top.eq("Epi")
        & cluster_mid.eq("EpiT")
        & cluster_full.str.startswith("Tumor ", na=False)
    )
    immune = disease_tumor & tumor_sample & cluster_top.isin(IMMUNE_CLUSTER_TOP)
    stromal = disease_tumor & tumor_sample & cluster_top.eq("Strom")

    out["disease_tumor"] = disease_tumor
    out["disease_normal"] = disease_normal
    out["patient_type_tumor"] = tumor_sample
    out["patient_type_normal"] = normal_sample
    out["compartment"] = "other"
    out.loc[malignant, "compartment"] = "malignant"
    out.loc[immune, "compartment"] = "immune"
    out.loc[stromal, "compartment"] = "stromal"
    out["compartment_rule"] = "excluded_or_unmapped"
    out.loc[malignant, "compartment_rule"] = (
        "tumor_disease_and_tumor_PatientTypeID_and_ClusterTop_Epi_"
        "and_ClusterMidway_EpiT_and_Tumor_ClusterFull"
    )
    out.loc[immune, "compartment_rule"] = (
        "tumor_disease_and_tumor_PatientTypeID_and_author_ClusterTop_immune"
    )
    out.loc[stromal, "compartment_rule"] = (
        "tumor_disease_and_tumor_PatientTypeID_and_author_ClusterTop_Strom"
    )
    return out


def metadata_audit(obs: pd.DataFrame) -> pd.DataFrame:
    tumor = obs["disease_tumor"]
    normal = obs["disease_normal"]
    tumor_suffix = obs["patient_type_tumor"]
    normal_suffix = obs["patient_type_normal"]
    cluster_mid = obs["ClusterMidway"].astype(str)
    cluster_full = obs["ClusterFull"].astype(str)
    cell_type = obs["cell_type"].astype(str).str.casefold()
    rows = [
        ("all_cells", np.ones(len(obs), dtype=bool)),
        ("colon_adenocarcinoma_disease", tumor),
        ("normal_disease", normal),
        ("tumor_PatientTypeID_suffix", tumor_suffix),
        ("normal_PatientTypeID_suffix", normal_suffix),
        ("tumor_disease_with_non_tumor_PatientTypeID", tumor & ~tumor_suffix),
        ("normal_disease_with_tumor_PatientTypeID", normal & tumor_suffix),
        ("author_EpiT", cluster_mid.eq("EpiT")),
        ("author_EpiT_in_tumor_disease_and_tumor_sample", cluster_mid.eq("EpiT") & tumor & tumor_suffix),
        ("author_EpiT_without_Tumor_ClusterFull", cluster_mid.eq("EpiT") & ~cluster_full.str.startswith("Tumor ", na=False)),
        ("Tumor_ClusterFull_without_author_EpiT", cluster_full.str.startswith("Tumor ", na=False) & ~cluster_mid.eq("EpiT")),
        ("v2_preliminary_standard_cell_type_epithelial_in_tumor_disease", tumor & cell_type.str.contains("epithelial", regex=False)),
        (
            "v2_preliminary_standard_cell_type_epithelial_and_author_EpiT",
            tumor & cell_type.str.contains("epithelial", regex=False) & cluster_mid.eq("EpiT") & cluster_full.str.startswith("Tumor ", na=False),
        ),
        ("strict_malignant", obs["compartment"].eq("malignant")),
        ("strict_immune", obs["compartment"].eq("immune")),
        ("strict_stromal", obs["compartment"].eq("stromal")),
        ("normal_cells_excluded_from_all_three_compartments", normal & obs["compartment"].eq("other")),
    ]
    return pd.DataFrame(
        [
            {
                "audit_item": name,
                "n_cells": int(np.asarray(mask).sum()),
                "n_donors": int(obs.loc[mask, "donor_id"].astype(str).nunique()),
                "n_patient_type_records": int(obs.loc[mask, "PatientTypeID"].astype(str).nunique()),
            }
            for name, mask in rows
        ]
    )


def build_pseudobulk(
    rc3: Any,
    handle: h5py.File,
    obs: pd.DataFrame,
    genes: dict[str, list[str]],
    min_cells: int,
    min_genes: int,
    chunk_rows: int,
    dataset_title: str,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    valid_donor = ~rc3.norm_series(obs["donor_id"]).isin(["", "nan", "none", "na", "<na>"])
    eligible = obs["compartment"].isin(["malignant", "immune", "stromal"]) & valid_donor
    obs = obs.copy()
    obs["group_id"] = "coad__" + obs["donor_id"].astype(str) + "__" + obs["compartment"].astype(str)
    counts = (
        obs.loc[eligible]
        .groupby(["donor_id", "compartment", "compartment_rule"], dropna=False)
        .size()
        .reset_index(name="n_cells")
    )
    counts["passes_min_group_cells"] = counts["n_cells"].ge(min_cells)
    counts["source_id"] = CRC_SOURCE_ID
    counts["cancer_code"] = "coad"
    keep = counts[counts["passes_min_group_cells"]].copy()
    keep["group_id"] = "coad__" + keep["donor_id"].astype(str) + "__" + keep["compartment"].astype(str)
    group_ids = keep["group_id"].tolist()
    group_map = {value: idx for idx, value in enumerate(group_ids)}
    cell_codes = np.full(len(obs), -1, dtype=np.int32)
    in_retained_group = obs["group_id"].isin(group_map) & eligible
    cell_codes[in_retained_group.to_numpy()] = obs.loc[in_retained_group, "group_id"].map(group_map).to_numpy(np.int32)

    matrix_name, var_name = ("raw/X", "raw/var") if "raw" in handle else ("X", "var")
    symbols = rc3.gene_symbols(handle[var_name])
    target_symbols = sorted({gene for program_genes in genes.values() for gene in program_genes})
    target_idx = np.where(np.isin(symbols, target_symbols))[0].astype(np.int64)
    if not len(target_idx):
        raise RuntimeError("No program genes were found in the CRC H5AD")
    group_total, group_target = rc3.scan_group_csr(
        handle[matrix_name], cell_codes, target_idx, len(group_ids), chunk_rows
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        cpm = np.divide(
            group_target * 1e6,
            group_total[:, None],
            out=np.zeros_like(group_target),
            where=group_total[:, None] > 0,
        )
        log_cpm = np.log1p(cpm)
    expr = pd.DataFrame(log_cpm, index=group_ids, columns=symbols[target_idx])
    expr = expr.T.groupby(level=0, sort=True).mean().T
    cancer_z = rc3.zscore_columns(expr)
    meta = keep.set_index("group_id").loc[group_ids]
    score_frames: list[pd.DataFrame] = []
    recovery_rows: list[dict[str, object]] = []
    for program, program_genes in genes.items():
        recovered = [gene for gene in program_genes if gene in cancer_z.columns]
        recovery_rows.append(
            {
                "signature": program,
                "signature_label": rc3.PROGRAM_LABELS[program],
                "requested_gene_n": len(program_genes),
                "recovered_gene_n": len(recovered),
                "recovered_genes": ";".join(recovered),
            }
        )
        if len(recovered) < min_genes:
            continue
        score_frames.append(
            pd.DataFrame(
                {
                    "group_id": group_ids,
                    "signature": program,
                    "signature_label": rc3.PROGRAM_LABELS[program],
                    "signature_score": cancer_z[recovered].mean(axis=1).to_numpy(float),
                    "n_genes_used": len(recovered),
                    "source_id": CRC_SOURCE_ID,
                    "dataset_title": dataset_title,
                    "cancer_code": "coad",
                    "donor_id": meta["donor_id"].astype(str).to_numpy(),
                    "compartment": meta["compartment"].astype(str).to_numpy(),
                }
            )
        )
    scores = pd.concat(score_frames, ignore_index=True)
    return counts, scores, pd.DataFrame(recovery_rows)


def main() -> int:
    args = parse_args()
    started = time.time()
    output = Path(args.output_dir).resolve()
    output.mkdir(parents=True, exist_ok=True)
    repo = Path(args.repo_root).resolve()
    h5ad = Path(args.h5ad).resolve()
    sys.path.insert(0, str(repo / "analysis" / "src"))
    rc3 = load_module(repo / "analysis" / "code" / "run_h5ad_support_v2.py", "article002_rc3_h5ad")
    post = load_module(repo / "analysis" / "code" / "postprocess_support_v2.py", "article002_rc3_postprocess")
    genes = rc3.load_signature_genes(Path(args.signature_table).resolve())

    baseline_scrna = pd.read_csv(args.baseline_scrna_scores)
    old_crc = baseline_scrna[baseline_scrna["source_id"].astype(str).eq(CRC_SOURCE_ID)]
    if old_crc.empty:
        raise RuntimeError("CRC source is absent from the baseline single-cell score table")
    dataset_title = str(old_crc["dataset_title"].iloc[0])

    requested = {
        "donor_id",
        "cell_type",
        "disease",
        "tissue",
        "ClusterTop",
        "ClusterMidway",
        "ClusterFull",
        "PatientTypeID",
        "biosample_id",
        "TissueSource",
    }
    with h5py.File(h5ad, "r") as handle:
        obs = rc3.read_frame_columns(handle["obs"], requested).fillna("")
        for col in requested:
            if col not in obs:
                obs[col] = ""
        obs = classify_obs(obs)
        audit = metadata_audit(obs)
        counts, crc_scores, recovery = build_pseudobulk(
            rc3,
            handle,
            obs,
            genes,
            args.min_group_cells,
            args.min_signature_genes,
            args.chunk_rows,
            dataset_title,
        )

    audit.to_csv(output / "CRC_METADATA_FIELD_AUDIT.csv", index=False)
    counts.to_csv(output / "CRC_GROUP_COUNTS_RC4.csv", index=False)
    crc_scores.to_csv(output / "CRC_SIGNATURE_SCORES_RC4.csv", index=False)
    recovery.to_csv(output / "CRC_PROGRAM_GENE_RECOVERY_RC4.csv", index=False)
    rules = pd.DataFrame(
        [
            {
                "compartment": "malignant",
                "rule": "disease=colon adenocarcinoma; PatientTypeID ends _T/_TA/_TB; ClusterTop=Epi; ClusterMidway=EpiT; ClusterFull starts Tumor ",
            },
            {
                "compartment": "immune",
                "rule": "disease=colon adenocarcinoma; PatientTypeID ends _T/_TA/_TB; ClusterTop in TNKILC/Myeloid/Plasma/B/Mast",
            },
            {
                "compartment": "stromal",
                "rule": "disease=colon adenocarcinoma; PatientTypeID ends _T/_TA/_TB; ClusterTop=Strom",
            },
            {
                "compartment": "excluded",
                "rule": "disease=normal or PatientTypeID ends _N; tumor-tissue ClusterMidway=Epi without EpiT; unmapped author categories",
            },
        ]
    )
    rules.to_csv(output / "CRC_CLASSIFICATION_RULES_RC4.csv", index=False)

    analysis_root = output / "combined_rerun"
    scrna_dir = analysis_root / "results" / "scrna"
    threeca_dir = analysis_root / "results" / "threeca"
    scrna_dir.mkdir(parents=True, exist_ok=True)
    threeca_dir.mkdir(parents=True, exist_ok=True)
    corrected_scrna = pd.concat(
        [baseline_scrna[~baseline_scrna["source_id"].astype(str).eq(CRC_SOURCE_ID)], crc_scores],
        ignore_index=True,
        sort=False,
    )
    corrected_scrna.to_csv(scrna_dir / "scrna_signature_scores_v0_7.csv", index=False)
    shutil.copy2(args.baseline_threeca_scores, threeca_dir / "threeca_signature_scores_v0_8.csv")
    within, global_registry, combined_summary = post.scrna_registries(analysis_root)
    provenance_path = analysis_root / "results" / "scrna_combined" / "public_scrna_source_donor_provenance_audit_v2.csv"
    combined_provenance = pd.read_csv(provenance_path)

    within.to_csv(output / "SCRNA_WITHIN_SOURCE_REGISTRY_RC4.csv", index=False)
    global_registry.to_csv(output / "SCRNA_GLOBAL_DESCRIPTIVE_RC4.csv", index=False)
    combined_provenance.to_csv(output / "SCRNA_DONOR_PROVENANCE_RC4.csv", index=False)
    crc_registry = within[within["source_id"].astype(str).eq(CRC_SOURCE_ID)].copy()
    crc_registry.to_csv(output / "CRC_WITHIN_SOURCE_REGISTRY_RC4.csv", index=False)

    old_within = pd.read_csv(args.baseline_within_registry)
    keys = ["source_id", "cancer_code", "program", "contrast"]
    fields = keys + [
        "paired_donor_n",
        "median_delta",
        "positive_fraction",
        "wilcoxon_p_value",
        "q_value_bh",
        "status",
        "within_source_support_window",
    ]
    comparison = old_within[fields].merge(
        within[fields], on=keys, suffixes=("_rc3", "_rc4"), validate="one_to_one"
    )
    comparison["paired_donor_change"] = comparison["paired_donor_n_rc4"] - comparison["paired_donor_n_rc3"]
    comparison["median_delta_change"] = comparison["median_delta_rc4"] - comparison["median_delta_rc3"]
    finite = comparison["median_delta_rc3"].notna() & comparison["median_delta_rc4"].notna()
    comparison["direction_changed"] = finite & (
        np.sign(comparison["median_delta_rc3"]) != np.sign(comparison["median_delta_rc4"])
    )
    comparison["support_changed"] = comparison["within_source_support_window_rc3"].map(truth) != comparison[
        "within_source_support_window_rc4"
    ].map(truth)
    comparison.to_csv(output / "SCRNA_REGISTRY_OLD_VS_RC4.csv", index=False)
    crc_comparison = comparison[comparison["source_id"].astype(str).eq(CRC_SOURCE_ID)].copy()
    crc_comparison.to_csv(output / "CRC_REGISTRY_OLD_VS_RC4.csv", index=False)

    group_gate = counts[counts["passes_min_group_cells"]]
    compartment_summary = (
        group_gate.groupby("compartment", as_index=False)
        .agg(retained_donor_groups=("donor_id", "nunique"), retained_cells=("n_cells", "sum"), minimum_cells=("n_cells", "min"), median_cells=("n_cells", "median"), maximum_cells=("n_cells", "max"))
    )
    compartment_summary.to_csv(output / "CRC_COMPARTMENT_FLOW_RC4.csv", index=False)

    h5ad_hash = sha256_file(h5ad)
    validation = {
        "schema": "ARTICLE002_CRC_TUMOR_TISSUE_REPAIR_V1",
        "source_id": CRC_SOURCE_ID,
        "source_h5ad_size_bytes": h5ad.stat().st_size,
        "source_h5ad_sha256": h5ad_hash,
        "all_cells": int(len(obs)),
        "tumor_disease_cells": int(obs["disease_tumor"].sum()),
        "normal_disease_cells_excluded": int(obs["disease_normal"].sum()),
        "tumor_disease_patient_type_mismatch_cells": int((obs["disease_tumor"] & ~obs["patient_type_tumor"]).sum()),
        "normal_disease_patient_type_mismatch_cells": int((obs["disease_normal"] & ~obs["patient_type_normal"]).sum()),
        "v2_preliminary_epithelial_cells_in_tumor_disease": int(audit.loc[audit["audit_item"].eq("v2_preliminary_standard_cell_type_epithelial_in_tumor_disease"), "n_cells"].iloc[0]),
        "v2_preliminary_epithelial_EpiT_cells": int(audit.loc[audit["audit_item"].eq("v2_preliminary_standard_cell_type_epithelial_and_author_EpiT"), "n_cells"].iloc[0]),
        "strict_author_EpiT_malignant_cells": int(obs["compartment"].eq("malignant").sum()),
        "strict_author_EpiT_malignant_donors_pre_gate": int(obs.loc[obs["compartment"].eq("malignant"), "donor_id"].nunique()),
        "strict_malignant_donor_groups_after_20_cell_gate": int(group_gate["compartment"].eq("malignant").sum()),
        "strict_immune_donor_groups_after_20_cell_gate": int(group_gate["compartment"].eq("immune").sum()),
        "strict_stromal_donor_groups_after_20_cell_gate": int(group_gate["compartment"].eq("stromal").sum()),
        "crc_registered_rows": int(len(crc_registry)),
        "crc_evaluable_rows": int(crc_registry["status"].eq("evaluable").sum()),
        "crc_support_rows_rc3": int(crc_comparison["within_source_support_window_rc3"].map(truth).sum()),
        "crc_support_rows_rc4": int(crc_comparison["within_source_support_window_rc4"].map(truth).sum()),
        "crc_direction_change_rows": int(crc_comparison["direction_changed"].sum()),
        "crc_support_change_rows": int(crc_comparison["support_changed"].sum()),
        "combined_registered_rows_rc4": int(len(within)),
        "combined_evaluable_rows_rc4": int(within["status"].eq("evaluable").sum()),
        "combined_support_rows_rc3": int(old_within["within_source_support_window"].map(truth).sum()),
        "combined_support_rows_rc4": int(within["within_source_support_window"].map(truth).sum()),
        "combined_unique_source_specific_donor_units_rc4": int(combined_summary["unique_donor_units"]),
        "normal_cells_entered_crc_pseudobulk": False,
        "pseudobulk_order": "raw counts summed by donor x compartment, then CPM, log1p, duplicate-symbol mean, within-source/cancer gene z-score",
        "elapsed_seconds": round(time.time() - started, 3),
    }
    validation["critical_checks_pass"] = bool(
        validation["tumor_disease_patient_type_mismatch_cells"] == 0
        and validation["normal_disease_patient_type_mismatch_cells"] == 0
        and validation["crc_registered_rows"] == 24
        and validation["combined_registered_rows_rc4"] == len(old_within)
        and not validation["normal_cells_entered_crc_pseudobulk"]
    )
    (output / "CRC_TISSUE_REPAIR_VALIDATION.json").write_text(
        json.dumps(validation, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(validation, ensure_ascii=False, indent=2))
    return 0 if validation["critical_checks_pass"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
