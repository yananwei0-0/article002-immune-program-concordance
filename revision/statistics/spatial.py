"""Rebuild sample-level contrasts from the baseline spatial analysis outputs."""
import argparse
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd

CONTRASTS = {
    "malignant_minus_immune": ("median_malignant", "median_immune"),
    "malignant_minus_stromal": ("median_malignant", "median_stromal"),
    "immune_minus_stromal": ("median_immune", "median_stromal"),
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()



def assemble_spatial(args: argparse.Namespace, out: Path) -> dict:
    spatial_out = out / "spatial"
    spatial_out.mkdir(parents=True, exist_ok=True)
    src = args.spatial_dir
    summary_path = src / "spatial_brca_sample_signature_summary_v0_7.csv"
    counts_path = src / "spatial_brca_spot_compartment_counts_v0_7.csv"
    aggregate_path = src / "spatial_brca_pairwise_contrasts_v0_7.csv"
    scores_path = src / "spatial_brca_signature_scores_v0_7.csv"

    summary = pd.read_csv(summary_path)
    counts = pd.read_csv(counts_path)
    aggregate = pd.read_csv(aggregate_path)
    scores = pd.read_csv(scores_path, usecols=["sample_id", "spot_compartment", "compartment_rule", "Classification", "annotation"])

    long = summary.melt(
        id_vars=["source_id", "dataset_title", "sample_id", "signature", "signature_label", "n_spots", "n_genes_used"],
        value_vars=["median_malignant", "median_immune", "median_stromal"],
        var_name="compartment",
        value_name="program_median",
    )
    long["compartment"] = long["compartment"].str.replace("median_", "", regex=False)
    long.to_csv(spatial_out / "SPATIAL_SAMPLE_PROGRAM_MEDIANS_RC4.csv", index=False)
    counts.to_csv(spatial_out / "SPATIAL_SPOT_COUNTS_RC4.csv", index=False)

    rows = []
    for _, row in summary.iterrows():
        for contrast, (lhs, rhs) in CONTRASTS.items():
            rows.append(
                {
                    "source_id": row["source_id"],
                    "sample_id": row["sample_id"],
                    "signature": row["signature"],
                    "signature_label": row["signature_label"],
                    "contrast": contrast,
                    "lhs_median": float(row[lhs]),
                    "rhs_median": float(row[rhs]),
                    "sample_delta": float(row[lhs] - row[rhs]),
                    "n_genes_used": int(row["n_genes_used"]),
                }
            )
    detail = pd.DataFrame(rows)
    spot_pivot = counts.pivot_table(index="sample_id", columns="spot_compartment", values="n_spots", aggfunc="sum")
    for compartment in ["malignant", "immune", "stromal"]:
        detail[f"{compartment}_spot_n"] = detail["sample_id"].map(spot_pivot[compartment]).astype(int)
    detail.to_csv(spatial_out / "SPATIAL_SAMPLE_LEVEL_CONTRASTS_RC4.csv", index=False)

    rebuilt = (
        detail.groupby(["signature_label", "contrast"])["sample_delta"]
        .agg(paired_sample_n="count", median_delta="median", mean_delta="mean", positive_fraction=lambda x: float((x > 0).mean()))
        .reset_index()
    )
    check = aggregate.merge(rebuilt, on=["signature_label", "contrast"], suffixes=("_baseline", "_rebuilt"), validate="one_to_one")
    for metric in ["median_delta", "mean_delta", "positive_fraction"]:
        check[f"abs_diff_{metric}"] = np.abs(check[f"{metric}_baseline"] - check[f"{metric}_rebuilt"])
    check["paired_n_match"] = check["paired_sample_n_baseline"].eq(check["paired_sample_n_rebuilt"])
    if not check["paired_n_match"].all() or check.filter(like="abs_diff_").to_numpy().max() > 1e-12:
        raise AssertionError("Spatial sample-level reconstruction did not reproduce the accepted aggregate table")
    check.to_csv(spatial_out / "SPATIAL_AGGREGATE_RECONSTRUCTION_CHECK.csv", index=False)

    rules = (
        scores.groupby(["sample_id", "spot_compartment", "compartment_rule"], dropna=False)
        .size().rename("spot_n").reset_index()
    )
    rules["source_score_assignment"] = "largest positive sum across source-provided malignant, immune, and stromal score columns"
    rules["fallback_when_all_nonpositive"] = "source Classification/annotation mapping; unresolved spots excluded"
    rules["inference_boundary"] = "four paired samples; descriptive sample-level medians; no spot-level P values"
    rules.to_csv(spatial_out / "SPATIAL_CLASSIFICATION_RULES_RC4.csv", index=False)
    return {
        "sample_n": int(detail["sample_id"].nunique()),
        "program_n": int(detail["signature_label"].nunique()),
        "contrast_n": int(detail["contrast"].nunique()),
        "sample_contrast_rows": int(len(detail)),
        "aggregate_rows": int(len(rebuilt)),
        "aggregate_reproduction_max_abs_difference": float(check.filter(like="abs_diff_").to_numpy().max()),
        "normal_spot_level_inference_performed": False,
        "source_hashes": {p.name: sha256(p) for p in [summary_path, counts_path, aggregate_path, scores_path]},
    }



if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spatial-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    print(assemble_spatial(args, args.output_dir))
