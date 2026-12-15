"""Prepare typed workbook data from final results."""

import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = Path(os.environ.get("CONFOUND_RESULTS_DIR", ROOT / "results"))

python_deps = os.environ.get("CONFOUND_PYTHON_DEPS")
if python_deps:
    sys.path.insert(0, python_deps)

import numpy as np
import pandas as pd


def report_table(table):
    # Keep numbers and booleans typed, and write missing cells as JSON null.
    cells = table.astype(object).where(pd.notna(table), None)
    return {"columns": list(table.columns), "data": cells.values.tolist()}


def build_summary(tissue_summary, axes):
    dataset_summary = tissue_summary[tissue_summary["group"].isin(["TCGA", "GTEx"])].copy()

    # The final comparison uses TCGA M2 and GTEx M1 against the reconstructed M0.
    adjusted = np.where(axes["dataset"] == "TCGA", axes["M2"], axes["M1"])
    assessable = axes[(axes["M0"] != "unassessable") & (adjusted != "unassessable")]
    baseline = assessable[assessable["M0"] == "L_to_E"]

    adjusted_assessable = np.where(
        assessable["dataset"] == "TCGA", assessable["M2"], assessable["M1"],
    )
    adjusted_baseline = np.where(
        baseline["dataset"] == "TCGA", baseline["M2"], baseline["M1"],
    )
    retained = baseline[adjusted_baseline == "L_to_E"]

    combined = {
        "group": "Combined",
        "model": "Final",
        "baseline": "M0",
        "original_axes": len(axes),
        "assessable_axes": len(assessable),
        "baseline_L_to_E": len(baseline),
        "adjusted_L_to_E": int((adjusted_assessable == "L_to_E").sum()),
        "retained_L_to_E": len(retained),
        "retention_rate": len(retained) / len(baseline),
    }
    return pd.concat([dataset_summary, pd.DataFrame([combined])], ignore_index=True)


def format_axes(axes):
    axis_report = axes.drop(columns=["Index"]).copy()
    for model in ("M0", "M1", "M2", "M0s", "M3"):
        status = axis_report[model]
        unavailable = status.isin(["unassessable", "not_applicable"])
        axis_report.loc[unavailable, f"{model}_n"] = np.nan
        axis_report[f"{model}_evaluable"] = np.where(
            status == "not_applicable", None, ~unavailable,
        )

    for model, baseline in (("M1", "M0"), ("M2", "M0"), ("M3", "M0s")):
        adjusted_status = axis_report[model]
        baseline_status = axis_report[baseline]
        # The first matching condition determines the reported status.
        axis_report[f"{model}_retention_status"] = np.select(
            [
                adjusted_status == "not_applicable",
                (adjusted_status == "unassessable") | (baseline_status == "unassessable"),
                baseline_status != "L_to_E",
                adjusted_status == "L_to_E",
            ],
            ["not_applicable", "not_evaluated", "baseline_not_reproduced", "retained"],
            default="not_retained",
        )

    return axis_report


def main():
    tissue_summary = pd.read_csv(RESULTS / "summary.tsv", sep="\t")
    axes = pd.read_csv(RESULTS / "axis_results.tsv", sep="\t")
    tables = {"Tissues": report_table(tissue_summary)}
    tables["Summary"] = report_table(build_summary(tissue_summary, axes))

    axis_report = format_axes(axes)
    tables["Axes"] = report_table(axis_report)
    for name, filename in (
        ("Branches", "branch_results.tsv.gz"),
        ("Tiers", "tier_retention.tsv"),
        ("COLCA1", "COLCA1_results.tsv"),
    ):
        tables[name] = report_table(pd.read_csv(RESULTS / filename, sep="\t"))

    assert len(axis_report) == 6664 and len(tables["Branches"]["data"]) == 19176
    report_dir = Path(os.environ.get("CONFOUND_REPORT_DIR", ROOT))
    report_dir.mkdir(parents=True, exist_ok=True)
    output_path = report_dir / "workbook_data.json"
    output_path.write_text(
        json.dumps(tables, ensure_ascii=False, allow_nan=False), encoding="utf8",
    )
    print("Final report inputs prepared without reanalysis.")


if __name__ == "__main__":
    main()
