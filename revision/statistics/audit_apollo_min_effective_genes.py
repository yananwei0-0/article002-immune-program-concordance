#!/usr/bin/env python3
"""APOLLO phosphoproteome minimum-effective-gene sensitivity audit.

The input is the scheme-level sample score table created by the rc3 targeted
audit.  This script is read-only with respect to rc3 and writes a separate,
registered 8-program result for each missingness scheme and threshold.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


PROGRAMS = [
    "antigen_presentation_mhc_i",
    "antigen_presentation_mhc_ii",
    "ifn_gamma_response",
    "cytolytic_t_cell_context",
    "checkpoint_exhaustion_context",
    "myeloid_inflammatory_context",
    "tgfb_emt_exclusion_context",
    "proteasome_antigen_processing",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", required=True)
    parser.add_argument("--output-dir", required=True)
    return parser.parse_args()


def bh_fdr(values: pd.Series) -> np.ndarray:
    p = pd.to_numeric(values, errors="coerce").to_numpy(float)
    out = np.full(len(p), np.nan)
    finite = np.flatnonzero(np.isfinite(p))
    if not len(finite):
        return out
    order = finite[np.argsort(p[finite])]
    ranked = p[order] * len(order) / np.arange(1, len(order) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out[order] = np.minimum(ranked, 1.0)
    return out


def fisher_ci(rho: float, n: int) -> tuple[float, float]:
    if n <= 3 or not np.isfinite(rho):
        return np.nan, np.nan
    clipped = float(np.clip(rho, -0.999999, 0.999999))
    z = np.arctanh(clipped)
    delta = stats.norm.ppf(0.975) / np.sqrt(n - 3)
    return float(np.tanh(z - delta)), float(np.tanh(z + delta))


def main() -> int:
    args = parse_args()
    scores = pd.read_csv(args.scores)
    out = Path(args.output_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    phospho = scores[scores["comparison_layer"].eq("phosphoproteomics")].copy()
    labels = (
        scores[["program", "program_label"]]
        .drop_duplicates()
        .set_index("program")["program_label"]
        .to_dict()
    )
    rows: list[dict] = []
    retained_rows: list[pd.DataFrame] = []
    for scheme in sorted(phospho["scheme"].dropna().unique()):
        scheme_df = phospho[phospho["scheme"].eq(scheme)]
        universe = sorted(scheme_df["sample_id"].dropna().astype(str).unique())
        for threshold in (2, 3):
            for program in PROGRAMS:
                group = scheme_df[scheme_df["program"].eq(program)]
                rna = group[group["omic_role"].eq("rna")][
                    ["sample_id", "score", "effective_gene_n"]
                ].rename(columns={"score": "rna_score", "effective_gene_n": "rna_effective_gene_n"})
                omic = group[group["omic_role"].eq("omic")][
                    ["sample_id", "score", "effective_gene_n"]
                ].rename(columns={"score": "phospho_score", "effective_gene_n": "phospho_effective_gene_n"})
                matched = rna.merge(omic, on="sample_id", how="inner", validate="one_to_one")
                eligible = matched[
                    matched["rna_score"].notna()
                    & matched["phospho_score"].notna()
                    & matched["rna_effective_gene_n"].ge(threshold)
                    & matched["phospho_effective_gene_n"].ge(threshold)
                ].copy()
                n = len(eligible)
                if n >= 3 and eligible["rna_score"].nunique() > 1 and eligible["phospho_score"].nunique() > 1:
                    rho, p_value = stats.spearmanr(eligible["rna_score"], eligible["phospho_score"])
                    ci_low, ci_high = fisher_ci(float(rho), n)
                    status = "evaluable"
                else:
                    rho = p_value = ci_low = ci_high = np.nan
                    status = "not_evaluable"
                if n:
                    eligible.insert(0, "scheme", scheme)
                    eligible.insert(1, "minimum_effective_genes", threshold)
                    eligible.insert(2, "program", program)
                    eligible.insert(3, "program_label", labels.get(program, program))
                    retained_rows.append(eligible)
                rows.append(
                    {
                        "scheme": scheme,
                        "minimum_effective_genes": threshold,
                        "program": program,
                        "program_label": labels.get(program, program),
                        "registered_program": True,
                        "sample_universe_n": len(universe),
                        "program_matched_score_n": len(matched),
                        "retained_sample_n": n,
                        "retained_fraction_of_universe": n / len(universe) if universe else np.nan,
                        "spearman_rho": rho,
                        "rho_ci95_low_fisher_z": ci_low,
                        "rho_ci95_high_fisher_z": ci_high,
                        "p_value": p_value,
                        "status": status,
                    }
                )
    result = pd.DataFrame(rows)
    result["q_value_bh_within_scheme_threshold"] = (
        result.groupby(["scheme", "minimum_effective_genes"], group_keys=False)["p_value"]
        .transform(lambda x: bh_fdr(x))
    )
    result["direction"] = np.select(
        [result["spearman_rho"].gt(0), result["spearman_rho"].lt(0)],
        ["positive", "negative"],
        default="not_evaluable_or_zero",
    )
    result["interpretation"] = np.where(
        result["retained_fraction_of_universe"].lt(0.25),
        "very_low_retention_exploratory_only",
        np.where(
            result["retained_fraction_of_universe"].lt(0.50),
            "low_retention_requires_weakening",
            np.where(result["status"].eq("evaluable"), "retention_acceptable_but_report_ci", "not_evaluable"),
        ),
    )
    result.to_csv(out / "APOLLO_MIN_EFFECTIVE_GENES.csv", index=False)
    if retained_rows:
        pd.concat(retained_rows, ignore_index=True).to_csv(
            out / "APOLLO_MIN_EFFECTIVE_GENES_RETAINED_SAMPLES.csv", index=False
        )
    summary = {
        "registered_rows": int(len(result)),
        "evaluable_rows": int(result["status"].eq("evaluable").sum()),
        "sample_universe_n": int(result["sample_universe_n"].max()),
        "thresholds": [2, 3],
        "schemes": sorted(result["scheme"].unique().tolist()),
        "ifn_gamma": result[result["program"].eq("ifn_gamma_response")].to_dict("records"),
    }
    (out / "APOLLO_MIN_EFFECTIVE_GENES_SUMMARY.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({k: v for k, v in summary.items() if k != "ifn_gamma"}, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
