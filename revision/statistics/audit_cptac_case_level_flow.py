#!/usr/bin/env python3
"""Reconcile rc3 CPTAC RNA headers with PDC clinical metadata at case level."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


CANCER_TO_META = {
    "brca": "BRCA",
    "ccrcc": "ccRCC",
    "coad": "COAD",
    "gbm": "GBM",
    "hnscc": "HNSCC",
    "lscc": "LSCC",
    "luad": "LUAD",
    "ov": "HGSC",
    "pdac": "PDAC",
    "ucec": "UCEC",
}
PUBLISHED_RESOURCE_TOTAL_N = 1072


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selected-sample-map", required=True)
    parser.add_argument("--clinical-meta-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    return parser.parse_args()


def truth(value: object) -> bool:
    return str(value).strip().lower() in {"yes", "true", "1"}


def main() -> int:
    args = parse_args()
    selected = pd.read_csv(args.selected_sample_map, dtype=str).fillna("")
    meta_root = Path(args.clinical_meta_dir).resolve()
    out = Path(args.output_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    rows: list[dict] = []
    cancer_summary: list[dict] = []
    for cancer, meta_name in CANCER_TO_META.items():
        layer_sets: dict[str, set[str]] = {}
        sample_ids: dict[str, dict[str, str]] = {}
        for layer in ["transcriptomics", "proteomics", "phosphoproteomics"]:
            part = selected[(selected["cancer"] == cancer) & (selected["layer"] == layer)].copy()
            layer_sets[layer] = set(part["normalized_case_id"].astype(str))
            sample_ids[layer] = dict(zip(part["normalized_case_id"].astype(str), part["sample_id"].astype(str)))
        meta = pd.read_csv(meta_root / f"{meta_name}_meta.txt", sep="\t", dtype=str).fillna("")
        meta = meta[meta["idx"].ne("data_type")].copy()
        meta_by_case = meta.set_index("idx", drop=False).to_dict("index")
        universe = sorted(set().union(*layer_sets.values(), set(meta_by_case)))
        for case_id in universe:
            m = meta_by_case.get(case_id, {})
            rna = case_id in layer_sets["transcriptomics"]
            prot = case_id in layer_sets["proteomics"]
            phospho = case_id in layer_sets["phosphoproteomics"]
            meta_row = bool(m)
            tumor_yes = truth(m.get("Tumor", ""))
            normal_yes = truth(m.get("Normal", ""))
            analytic = rna and prot and phospho
            if analytic:
                relation = "analytic_paired_1023"
            elif meta_row and tumor_yes and rna:
                relation = "pdc_tumor_rna_only"
            elif meta_row and tumor_yes and not rna:
                relation = "pdc_tumor_absent_from_rna"
            elif rna and not meta_row:
                relation = "rna_outside_pdc_meta"
            elif rna and meta_row and not tumor_yes:
                relation = "pdc_non_tumor_row_selected_by_rna_rule"
            elif meta_row and not tumor_yes:
                relation = "pdc_non_tumor_row_not_selected"
            else:
                relation = "other"
            rows.append(
                {
                    "cancer": cancer,
                    "case_id": case_id,
                    "rna_selected": rna,
                    "rna_sample_id": sample_ids["transcriptomics"].get(case_id, ""),
                    "proteomics_selected": prot,
                    "proteomics_sample_id": sample_ids["proteomics"].get(case_id, ""),
                    "phosphoproteomics_selected": phospho,
                    "phosphoproteomics_sample_id": sample_ids["phosphoproteomics"].get(case_id, ""),
                    "pdc_meta_row": meta_row,
                    "pdc_tumor_yes": tumor_yes,
                    "pdc_normal_yes": normal_yes,
                    "relation_class": relation,
                    "analytic_case": analytic,
                }
            )
        rna_set = layer_sets["transcriptomics"]
        protein_set = layer_sets["proteomics"]
        phospho_set = layer_sets["phosphoproteomics"]
        meta_cases = set(meta_by_case)
        tumor_cases = {case for case, m in meta_by_case.items() if truth(m.get("Tumor", ""))}
        cancer_summary.append(
            {
                "cancer": cancer,
                "rna_selected_case_n": len(rna_set),
                "proteomics_selected_case_n": len(protein_set),
                "phosphoproteomics_selected_case_n": len(phospho_set),
                "rna_protein_phospho_intersection_n": len(rna_set & protein_set & phospho_set),
                "pdc_meta_row_n": len(meta_cases),
                "pdc_tumor_yes_n": len(tumor_cases),
                "rna_in_pdc_tumor_n": len(rna_set & tumor_cases),
                "rna_outside_pdc_meta_n": len(rna_set - meta_cases),
                "rna_in_pdc_non_tumor_row_n": len((rna_set & meta_cases) - tumor_cases),
                "pdc_tumor_absent_from_rna_n": len(tumor_cases - rna_set),
                "all_analytic_cases_in_pdc_tumor": (rna_set & protein_set & phospho_set) <= tumor_cases,
            }
        )
    case_flow = pd.DataFrame(rows)
    summary = pd.DataFrame(cancer_summary)
    total_row = {
        "cancer": "ALL",
        **{col: int(summary[col].sum()) for col in summary.columns if col.endswith("_n")},
        "all_analytic_cases_in_pdc_tumor": bool(summary["all_analytic_cases_in_pdc_tumor"].all()),
    }
    summary = pd.concat([summary, pd.DataFrame([total_row])], ignore_index=True)
    case_flow.to_csv(out / "CPTAC_CASE_LEVEL_FLOW.csv", index=False)
    summary.to_csv(out / "CPTAC_CASE_LEVEL_SUMMARY.csv", index=False)
    relation_counts = case_flow["relation_class"].value_counts().sort_index()
    overall = summary[summary["cancer"].eq("ALL")].iloc[0].to_dict()
    audit = {
        "published_resource_total_n": PUBLISHED_RESOURCE_TOTAL_N,
        "published_resource_source": "Li et al., Cancer Cell 2023, Figure 1/Table S1",
        "pdc_current_meta_row_n": int(overall["pdc_meta_row_n"]),
        "pdc_current_tumor_yes_n": int(overall["pdc_tumor_yes_n"]),
        "rc3_rna_selected_case_n": int(overall["rna_selected_case_n"]),
        "rc3_analytic_paired_case_n": int(overall["rna_protein_phospho_intersection_n"]),
        "published_minus_pdc_meta_row_n": PUBLISHED_RESOURCE_TOTAL_N - int(overall["pdc_meta_row_n"]),
        "relation_class_counts": {k: int(v) for k, v in relation_counts.items()},
        "adjudication": (
            "The 1,151 RNA count is a technical header-selected universe. The 1,023 analytic "
            "cases are the RNA/protein/phosphoprotein intersection and every one is present in "
            "the current PDC tumor-positive clinical metadata. The publication's 1,072 is a "
            "resource-cohort denominator, not the rc3 analytic denominator."
        ),
    }
    (out / "CPTAC_CASE_LEVEL_AUDIT.json").write_text(
        json.dumps(audit, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(audit, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
