#!/usr/bin/env python3
"""Audit APOLLO-LUAD RNA outer-union missingness and run fixed-program sensitivities.

The rc3 repository and all source inputs are read-only.  Every generated file is
written below ``--output-dir``.  The three scoring schemes are:

* ``rc3_fill_zero``: reproduce the rc3 outer union, replace absent gene/sample
  cells with zero, log2(count-UQ + 1), gene-wise z-score, then program mean.
* ``missing_preserved``: keep absent gene/sample cells missing and require at
  least the locked minimum number of non-missing program genes per sample.
* ``common_measured_genes``: for each RNA/omic comparison, score both layers
  from the same fixed-program genes that are present in every matched RNA file
  and in the corresponding omic matrix.

No gene-set membership, sample identifier, eligibility threshold, or FDR family
is altered.
"""

from __future__ import annotations

import argparse
import io
import math
import re
import tarfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


PROGRAM_LABELS = {
    "antigen_presentation_mhc_i": "MHC-I",
    "antigen_presentation_mhc_ii": "MHC-II",
    "checkpoint_exhaustion_context": "Checkpoint",
    "cytolytic_t_cell_context": "Cytolytic",
    "ifn_gamma_response": "IFN-gamma",
    "myeloid_inflammatory_context": "Myeloid",
    "proteasome_antigen_processing": "Proteasome",
    "tgfb_emt_exclusion_context": "TGF/EMT",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rna-archive", required=True)
    parser.add_argument("--proteome", required=True)
    parser.add_argument("--phosphoproteome", required=True)
    parser.add_argument("--signature-table", required=True)
    parser.add_argument("--baseline-registry", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--min-program-genes", type=int, default=3)
    parser.add_argument("--min-pairs", type=int, default=10)
    return parser.parse_args()


def normalize_gene(value: Any) -> str:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ""
    return str(value).strip().upper()


def load_programs(path: Path) -> dict[str, list[str]]:
    table = pd.read_csv(path)
    required = {"signature", "gene_symbol"}
    if not required.issubset(table.columns):
        raise ValueError(f"Signature table lacks columns: {sorted(required - set(table.columns))}")
    return {
        str(program): sorted({normalize_gene(gene) for gene in group["gene_symbol"] if normalize_gene(gene)})
        for program, group in table.groupby("signature", sort=False, dropna=False)
    }


def standardize_proteome_sample(column: str) -> str | None:
    match = re.match(r"AP\.([A-Z0-9]+)\.P\d+$", str(column))
    return f"AP-{match.group(1)}" if match else None


def standardize_phospho_sample(column: str) -> tuple[str | None, str | None]:
    match = re.match(r"AP\.([A-Z0-9]+)\.\.(phospho|relative)\.$", str(column))
    if not match:
        return None, None
    return f"AP-{match.group(1)}", match.group(2)


def collapse_gene_rows(frame: pd.DataFrame) -> pd.DataFrame:
    out = frame.copy()
    out.index = [normalize_gene(value) for value in out.index]
    out = out.loc[out.index != ""]
    return out.groupby(level=0, sort=True).mean()


def zscore_genes(frame: pd.DataFrame) -> pd.DataFrame:
    numeric = frame.apply(pd.to_numeric, errors="coerce")
    mean = numeric.mean(axis=1, skipna=True)
    std = numeric.std(axis=1, ddof=0, skipna=True).replace(0, np.nan)
    return numeric.sub(mean, axis=0).div(std, axis=0)


def bh_fdr(values: Iterable[float]) -> np.ndarray:
    p = np.asarray(list(values), dtype=float)
    out = np.full(p.shape, np.nan, dtype=float)
    finite = np.isfinite(p)
    if not finite.any():
        return out
    indices = np.where(finite)[0]
    order = indices[np.argsort(p[indices], kind="mergesort")]
    ranked = p[order]
    q = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out[order] = np.clip(q, 0.0, 1.0)
    return out


def fisher_spearman_ci(rho: float, n: int) -> tuple[float, float]:
    if not np.isfinite(rho) or n <= 3:
        return np.nan, np.nan
    z = np.arctanh(np.clip(rho, -0.999999, 0.999999))
    se = 1.0 / math.sqrt(n - 3)
    return float(np.tanh(z - 1.9599639845 * se)), float(np.tanh(z + 1.9599639845 * se))


def read_luad_rna_archive(
    path: Path,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, set[str]], dict[str, set[str]]]:
    """Return missing-preserved matrix plus file, annotation, and presence audits."""
    sample_series: dict[str, pd.Series] = {}
    file_rows: list[dict[str, Any]] = []
    normalized_raw_labels: dict[str, set[str]] = defaultdict(set)
    sample_gene_sets: dict[str, set[str]] = {}
    raw_sample_gene_sets: dict[str, set[str]] = {}

    with tarfile.open(path, "r:gz") as archive:
        members = sorted(
            [m for m in archive.getmembers() if m.isfile() and m.name.endswith(".counts.quant.txt")],
            key=lambda item: item.name,
        )
        if not members:
            raise ValueError("No .counts.quant.txt members found in APOLLO-LUAD RNA archive")
        for member in members:
            sample_id = Path(member.name).name.replace(".counts.quant.txt", "")
            handle = archive.extractfile(member)
            if handle is None:
                file_rows.append(
                    {
                        "record_type": "rna_file",
                        "sample_id": sample_id,
                        "archive_member": member.name,
                        "file_status": "extract_failed",
                    }
                )
                continue
            payload = handle.read()
            try:
                table = pd.read_csv(io.BytesIO(payload), sep="\t")
            except Exception as exc:
                file_rows.append(
                    {
                        "record_type": "rna_file",
                        "sample_id": sample_id,
                        "archive_member": member.name,
                        "file_status": f"parse_failed:{type(exc).__name__}",
                    }
                )
                continue
            required = {"Gene", "count-UQ"}
            if not required.issubset(table.columns):
                file_rows.append(
                    {
                        "record_type": "rna_file",
                        "sample_id": sample_id,
                        "archive_member": member.name,
                        "file_status": "required_columns_missing",
                        "missing_columns": ";".join(sorted(required - set(table.columns))),
                    }
                )
                continue

            raw_gene = table["Gene"].astype(str)
            normalized = raw_gene.map(normalize_gene)
            values = pd.to_numeric(table["count-UQ"], errors="coerce")
            usable = normalized.ne("")
            raw_sample_gene_sets[sample_id] = set(raw_gene[usable])
            sample_gene_sets[sample_id] = set(normalized[usable])
            for norm, raw in zip(normalized[usable], raw_gene[usable], strict=True):
                normalized_raw_labels[norm].add(raw)

            working = pd.DataFrame({"gene": normalized[usable], "value": values[usable]})
            duplicate_rows = int(working.duplicated("gene", keep=False).sum())
            collapsed = working.groupby("gene", sort=True)["value"].mean()
            if sample_id in sample_series:
                raise RuntimeError(f"Duplicate RNA sample identifier in archive: {sample_id}")
            sample_series[sample_id] = collapsed
            file_rows.append(
                {
                    "record_type": "rna_file",
                    "sample_id": sample_id,
                    "archive_member": member.name,
                    "file_status": "parsed",
                    "file_bytes": len(payload),
                    "raw_row_n": int(len(table)),
                    "normalized_unique_gene_n": int(collapsed.index.nunique()),
                    "duplicate_normalized_gene_row_n": duplicate_rows,
                    "nonnumeric_count_uq_n": int(values.isna().sum()),
                    "observed_zero_count_uq_n": int((values == 0).sum()),
                    "observed_nonzero_count_uq_n": int((values != 0).fillna(False).sum()),
                }
            )

    if not sample_series:
        raise RuntimeError("Every APOLLO-LUAD RNA file failed parsing")
    matrix = pd.concat(sample_series, axis=1, join="outer").sort_index().sort_index(axis=1)
    union_n = int(len(matrix.index))
    for row in file_rows:
        if row.get("file_status") == "parsed":
            present_n = int(row["normalized_unique_gene_n"])
            row["outer_union_gene_n"] = union_n
            row["unobserved_union_gene_n"] = union_n - present_n
            row["unobserved_union_gene_fraction"] = (union_n - present_n) / union_n if union_n else np.nan

    annotation_rows = []
    for norm, raw_labels in sorted(normalized_raw_labels.items()):
        if len(raw_labels) > 1:
            annotation_rows.append(
                {
                    "record_type": "annotation_inconsistency",
                    "normalized_gene": norm,
                    "raw_label_n": len(raw_labels),
                    "raw_labels": ";".join(sorted(raw_labels)),
                    "classification": "case_or_whitespace_normalization_collision",
                }
            )
    return (
        matrix,
        pd.DataFrame(file_rows),
        pd.DataFrame(annotation_rows),
        sample_gene_sets,
        raw_sample_gene_sets,
    )


def read_proteome(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path)
    sample_columns = [column for column in table.columns if standardize_proteome_sample(column)]
    rename = {column: standardize_proteome_sample(column) for column in sample_columns}
    matrix = table[["Gene", *sample_columns]].rename(columns={"Gene": "gene", **rename}).set_index("gene")
    if matrix.columns.duplicated().any():
        raise RuntimeError("Duplicate standardized APOLLO-LUAD proteome sample identifiers")
    return collapse_gene_rows(matrix.astype(float)).sort_index().sort_index(axis=1)


def read_phosphoproteome(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path)
    keep: list[str] = []
    rename: dict[str, str] = {}
    for column in table.columns:
        sample_id, layer = standardize_phospho_sample(column)
        if sample_id and layer == "relative":
            keep.append(column)
            rename[column] = sample_id
    matrix = table[["Primary_Gene", *keep]].rename(columns={"Primary_Gene": "gene", **rename}).set_index("gene")
    if matrix.columns.duplicated().any():
        raise RuntimeError("Duplicate standardized APOLLO-LUAD phosphoproteome sample identifiers")
    return collapse_gene_rows(matrix.astype(float)).sort_index().sort_index(axis=1)


def program_scores(
    matrix: pd.DataFrame,
    programs: dict[str, list[str]],
    min_genes: int,
    scheme: str,
    allowed_genes: dict[str, set[str]] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    standardized = zscore_genes(matrix)
    score_rows: list[dict[str, Any]] = []
    recovery_rows: list[dict[str, Any]] = []
    for program, requested in programs.items():
        selected = [gene for gene in requested if gene in standardized.index]
        if allowed_genes is not None:
            selected = [gene for gene in selected if gene in allowed_genes.get(program, set())]
        recovery_rows.append(
            {
                "scheme": scheme,
                "program": program,
                "program_label": PROGRAM_LABELS.get(program, program),
                "requested_gene_n": len(requested),
                "selected_gene_n": len(selected),
                "selected_genes": ";".join(selected),
            }
        )
        if len(selected) < min_genes:
            continue
        values = standardized.loc[selected]
        effective = values.notna().sum(axis=0)
        # rc3 applies the >=3 rule to the program-level recovered gene set,
        # then averages the available values for each sample.  Keep that rule
        # unchanged here so each sensitivity isolates only the declared
        # missingness/gene-set change.  Per-sample effective counts are retained
        # as diagnostics rather than introduced as a new exclusion threshold.
        means = values.mean(axis=0, skipna=True)
        for sample_id in matrix.columns:
            score_rows.append(
                {
                    "scheme": scheme,
                    "program": program,
                    "program_label": PROGRAM_LABELS.get(program, program),
                    "sample_id": sample_id,
                    "score": float(means[sample_id]) if np.isfinite(means[sample_id]) else np.nan,
                    "effective_gene_n": int(effective[sample_id]),
                }
            )
    return pd.DataFrame(score_rows), pd.DataFrame(recovery_rows)


def concordance_rows(
    scheme: str,
    layer: str,
    rna_scores: pd.DataFrame,
    omic_scores: pd.DataFrame,
    programs: dict[str, list[str]],
    min_pairs: int,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for program in programs:
        left = rna_scores[rna_scores["program"].eq(program)][["sample_id", "score", "effective_gene_n"]].rename(
            columns={"score": "rna_score", "effective_gene_n": "rna_effective_gene_n"}
        )
        right = omic_scores[omic_scores["program"].eq(program)][["sample_id", "score", "effective_gene_n"]].rename(
            columns={"score": "omic_score", "effective_gene_n": "omic_effective_gene_n"}
        )
        matched = left.merge(right, on="sample_id", how="inner", validate="one_to_one")
        finite = matched["rna_score"].notna() & matched["omic_score"].notna()
        paired = matched.loc[finite].copy()
        n = int(len(paired))
        evaluable = (
            n >= min_pairs
            and paired["rna_score"].nunique(dropna=True) >= 3
            and paired["omic_score"].nunique(dropna=True) >= 3
        )
        if evaluable:
            stat = spearmanr(paired["rna_score"], paired["omic_score"])
            rho = float(stat.statistic)
            p_value = float(stat.pvalue)
            ci_lower, ci_upper = fisher_spearman_ci(rho, n)
            status = "evaluable"
            reason = ""
        else:
            rho = p_value = ci_lower = ci_upper = np.nan
            status = "not_evaluable"
            reason = "matched_pair_n_below_10_or_insufficient_distinct_scores"
        rows.append(
            {
                "cohort_label": "APOLLO-LUAD",
                "cancer_code": "luad",
                "comparison_layer": layer,
                "program": program,
                "program_label": PROGRAM_LABELS.get(program, program),
                "scheme": scheme,
                "matched_sample_n": n,
                "status": status,
                "reason": reason,
                "spearman_rho": rho,
                "ci_lower": ci_lower,
                "ci_upper": ci_upper,
                "p_value": p_value,
                "rna_effective_gene_min": int(paired["rna_effective_gene_n"].min()) if n else np.nan,
                "rna_effective_gene_median": float(paired["rna_effective_gene_n"].median()) if n else np.nan,
                "omic_effective_gene_min": int(paired["omic_effective_gene_n"].min()) if n else np.nan,
                "omic_effective_gene_median": float(paired["omic_effective_gene_n"].median()) if n else np.nan,
            }
        )
    return rows


def classify_gene_coverage(
    programs: dict[str, list[str]],
    missing_matrix: pd.DataFrame,
    sample_gene_sets: dict[str, set[str]],
    proteome: pd.DataFrame,
    phosphoproteome: pd.DataFrame,
) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    sample_n = len(sample_gene_sets)
    presence_counter = Counter(gene for genes in sample_gene_sets.values() for gene in genes)
    for program, genes in programs.items():
        for gene in genes:
            rna_presence_n = int(presence_counter.get(gene, 0))
            observed = missing_matrix.loc[gene] if gene in missing_matrix.index else pd.Series(dtype=float)
            rows.append(
                {
                    "record_type": "program_gene_coverage",
                    "program": program,
                    "program_label": PROGRAM_LABELS.get(program, program),
                    "gene": gene,
                    "rna_file_n": sample_n,
                    "rna_present_file_n": rna_presence_n,
                    "rna_unobserved_file_n": sample_n - rna_presence_n,
                    "rna_true_zero_file_n": int((observed == 0).sum()) if len(observed) else 0,
                    "rna_observed_nonzero_file_n": int((observed > 0).sum()) if len(observed) else 0,
                    "proteome_gene_present": gene in proteome.index,
                    "phosphoproteome_gene_present": gene in phosphoproteome.index,
                    "annotation_status": "exact_normalized_symbol" if rna_presence_n else "not_observed_in_rna_archive",
                }
            )
    return pd.DataFrame(rows)


def build_sample_crosswalk_audit(
    rna_samples: set[str], proteome_samples: set[str], phospho_samples: set[str]
) -> pd.DataFrame:
    expected = sorted(rna_samples | proteome_samples | phospho_samples)
    rows = []
    for sample_id in expected:
        rows.append(
            {
                "record_type": "sample_file_crosswalk",
                "sample_id": sample_id,
                "rna_file_present": sample_id in rna_samples,
                "proteome_column_present": sample_id in proteome_samples,
                "phosphoproteome_column_present": sample_id in phospho_samples,
                "missing_file_classification": (
                    "rna_file_missing_for_omic_sample"
                    if sample_id not in rna_samples and (sample_id in proteome_samples or sample_id in phospho_samples)
                    else "no_missing_rna_file"
                ),
            }
        )
    return pd.DataFrame(rows)


def main() -> int:
    args = parse_args()
    output_dir = Path(args.output_dir).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    programs = load_programs(Path(args.signature_table))

    rna_missing, file_audit, annotation_audit, sample_gene_sets, _ = read_luad_rna_archive(Path(args.rna_archive))
    proteome = read_proteome(Path(args.proteome))
    phosphoproteome = read_phosphoproteome(Path(args.phosphoproteome))

    crosswalk_audit = build_sample_crosswalk_audit(
        set(rna_missing.columns), set(proteome.columns), set(phosphoproteome.columns)
    )
    gene_coverage = classify_gene_coverage(programs, rna_missing, sample_gene_sets, proteome, phosphoproteome)

    results: list[dict[str, Any]] = []
    recovery_frames: list[pd.DataFrame] = []
    score_frames: list[pd.DataFrame] = []

    # Original rc3 behavior.
    rna_fill = np.log2(rna_missing.fillna(0.0).astype(float) + 1.0)
    rna_scores, rna_recovery = program_scores(
        rna_fill, programs, args.min_program_genes, "rc3_fill_zero"
    )
    for layer, omic in [("proteomics", proteome), ("phosphoproteomics", phosphoproteome)]:
        omic_scores, omic_recovery = program_scores(
            omic, programs, args.min_program_genes, "rc3_fill_zero"
        )
        results.extend(
            concordance_rows(
                "rc3_fill_zero", layer, rna_scores, omic_scores, programs, args.min_pairs
            )
        )
        score_frames.extend(
            [rna_scores.assign(comparison_layer=layer, omic_role="rna"), omic_scores.assign(comparison_layer=layer, omic_role="omic")]
        )
        recovery_frames.extend(
            [rna_recovery.assign(comparison_layer=layer, omic_role="rna"), omic_recovery.assign(comparison_layer=layer, omic_role="omic")]
        )

    # Preserve absent cells as missing.
    rna_preserved = np.log2(rna_missing.astype(float) + 1.0)
    rna_scores_preserved, rna_recovery_preserved = program_scores(
        rna_preserved, programs, args.min_program_genes, "missing_preserved"
    )
    for layer, omic in [("proteomics", proteome), ("phosphoproteomics", phosphoproteome)]:
        omic_scores, omic_recovery = program_scores(
            omic, programs, args.min_program_genes, "missing_preserved"
        )
        results.extend(
            concordance_rows(
                "missing_preserved", layer, rna_scores_preserved, omic_scores, programs, args.min_pairs
            )
        )
        score_frames.extend(
            [rna_scores_preserved.assign(comparison_layer=layer, omic_role="rna"), omic_scores.assign(comparison_layer=layer, omic_role="omic")]
        )
        recovery_frames.extend(
            [rna_recovery_preserved.assign(comparison_layer=layer, omic_role="rna"), omic_recovery.assign(comparison_layer=layer, omic_role="omic")]
        )

    # Same program genes measured in all matched RNA files and the compared omic.
    for layer, omic in [("proteomics", proteome), ("phosphoproteomics", phosphoproteome)]:
        matched_samples = sorted(set(rna_missing.columns) & set(omic.columns))
        if not matched_samples:
            continue
        genes_in_every_rna_file = set.intersection(*(sample_gene_sets[sample] for sample in matched_samples))
        allowed = {
            program: set(genes) & genes_in_every_rna_file & set(omic.index)
            for program, genes in programs.items()
        }
        rna_common, rna_common_recovery = program_scores(
            rna_preserved.loc[:, matched_samples],
            programs,
            args.min_program_genes,
            "common_measured_genes",
            allowed,
        )
        omic_common, omic_common_recovery = program_scores(
            omic.loc[:, matched_samples],
            programs,
            args.min_program_genes,
            "common_measured_genes",
            allowed,
        )
        results.extend(
            concordance_rows(
                "common_measured_genes", layer, rna_common, omic_common, programs, args.min_pairs
            )
        )
        score_frames.extend(
            [rna_common.assign(comparison_layer=layer, omic_role="rna"), omic_common.assign(comparison_layer=layer, omic_role="omic")]
        )
        recovery_frames.extend(
            [rna_common_recovery.assign(comparison_layer=layer, omic_role="rna"), omic_common_recovery.assign(comparison_layer=layer, omic_role="omic")]
        )

    sensitivity = pd.DataFrame(results)
    sensitivity["fdr_family"] = (
        "apollo_APOLLO-LUAD_" + sensitivity["comparison_layer"].astype(str) + "_" + sensitivity["scheme"].astype(str)
    )
    sensitivity["q_value_bh"] = np.nan
    for _, index in sensitivity.groupby("fdr_family", sort=False).groups.items():
        sensitivity.loc[list(index), "q_value_bh"] = bh_fdr(sensitivity.loc[list(index), "p_value"])
    sensitivity["evidence_status"] = "not_evaluable"
    evaluable = sensitivity["status"].eq("evaluable")
    sensitivity.loc[evaluable & (sensitivity["q_value_bh"] < 0.05) & (sensitivity["spearman_rho"] > 0), "evidence_status"] = "supported"
    sensitivity.loc[evaluable & (sensitivity["q_value_bh"] < 0.05) & (sensitivity["spearman_rho"] < 0), "evidence_status"] = "opposite"
    sensitivity.loc[evaluable & ~(sensitivity["q_value_bh"] < 0.05), "evidence_status"] = "null_result"

    baseline = pd.read_csv(args.baseline_registry)
    baseline = baseline[
        baseline["cohort_label"].eq("APOLLO-LUAD")
        & baseline["comparison_layer"].isin(["proteomics", "phosphoproteomics"])
    ].copy()
    baseline = baseline.rename(
        columns={
            "matched_sample_n": "baseline_n",
            "status": "baseline_status",
            "spearman_rho": "baseline_rho",
            "ci_lower": "baseline_ci_lower",
            "ci_upper": "baseline_ci_upper",
            "p_value": "baseline_p_value",
            "q_value_bh": "baseline_q_value_bh",
            "evidence_status": "baseline_evidence_status",
        }
    )
    compare_columns = [
        "comparison_layer",
        "program",
        "program_label",
        "baseline_n",
        "baseline_status",
        "baseline_rho",
        "baseline_ci_lower",
        "baseline_ci_upper",
        "baseline_p_value",
        "baseline_q_value_bh",
        "baseline_evidence_status",
    ]
    comparison = sensitivity.merge(
        baseline[compare_columns], on=["comparison_layer", "program", "program_label"], how="left", validate="many_to_one"
    )
    comparison["rho_delta_vs_baseline"] = comparison["spearman_rho"] - comparison["baseline_rho"]
    comparison["direction_changed_vs_baseline"] = np.where(
        comparison["spearman_rho"].notna() & comparison["baseline_rho"].notna(),
        np.sign(comparison["spearman_rho"]) != np.sign(comparison["baseline_rho"]),
        np.nan,
    )
    comparison["fdr_status_changed_vs_baseline"] = np.where(
        comparison["q_value_bh"].notna() & comparison["baseline_q_value_bh"].notna(),
        (comparison["q_value_bh"] < 0.05) != (comparison["baseline_q_value_bh"] < 0.05),
        np.nan,
    )
    comparison["baseline_reproduced"] = np.where(
        comparison["scheme"].eq("rc3_fill_zero")
        & comparison["spearman_rho"].notna()
        & comparison["baseline_rho"].notna(),
        np.isclose(comparison["spearman_rho"], comparison["baseline_rho"], rtol=1e-12, atol=1e-12),
        np.nan,
    )

    matrix_summary = pd.DataFrame(
        [
            {
                "record_type": "matrix_summary",
                "rna_sample_file_n": len(rna_missing.columns),
                "rna_outer_union_gene_n": len(rna_missing.index),
                "rna_gene_sample_cell_n": int(rna_missing.size),
                "rna_observed_cell_n": int(rna_missing.notna().sum().sum()),
                "rna_unobserved_cell_n": int(rna_missing.isna().sum().sum()),
                "rna_observed_zero_cell_n": int((rna_missing == 0).sum().sum()),
                "rna_observed_nonzero_cell_n": int((rna_missing > 0).sum().sum()),
                "annotation_collision_n": int(len(annotation_audit)),
                "missing_rna_file_for_omic_sample_n": int(crosswalk_audit["missing_file_classification"].eq("rna_file_missing_for_omic_sample").sum()),
            }
        ]
    )
    scheme_rows = comparison.copy()
    scheme_rows.insert(0, "record_type", "sensitivity_result")
    audit_table = pd.concat(
        [matrix_summary, file_audit, annotation_audit, crosswalk_audit, gene_coverage, scheme_rows],
        ignore_index=True,
        sort=False,
    )

    audit_table.to_csv(output_dir / "APOLLO_MISSINGNESS_AUDIT.csv", index=False)
    sensitivity.to_csv(output_dir / "apollo_sensitivity_results.csv", index=False)
    comparison.to_csv(output_dir / "apollo_baseline_comparison.csv", index=False)
    pd.concat(recovery_frames, ignore_index=True).drop_duplicates().to_csv(
        output_dir / "apollo_scheme_gene_recovery.csv", index=False
    )
    pd.concat(score_frames, ignore_index=True).drop_duplicates().to_csv(
        output_dir / "apollo_scheme_program_scores.csv", index=False
    )

    method = """# APOLLO-LUAD missingness sensitivity method

The rc3 archive reader creates an outer union of gene symbols and then replaces
every absent gene-by-sample cell with zero before log2(count-UQ + 1).  This audit
separates four conditions: an observed source record with count-UQ equal to
zero, a gene absent from a particular source file, a normalization collision in
gene annotation, and an RNA source file missing for an omic sample.

The missing-preserved analysis retains absent cells as NA while preserving the
rc3 rule that at least three program genes must be recovered at the matrix
level; per-sample effective counts are reported as diagnostics and are not used
to create a new exclusion.  The common-measured analysis uses the same
fixed-program genes in both layers and requires those genes to be present in
every matched RNA file.  Spearman correlations use complete sample
pairs, two-sided P values, Fisher-z 95% confidence intervals, and BH correction
within each APOLLO-LUAD layer and sensitivity scheme.  No fixed gene membership,
minimum-gene threshold, sample identifier, or 0.05 significance threshold was
changed.
"""
    (output_dir / "APOLLO_MISSINGNESS_METHOD.md").write_text(method, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
