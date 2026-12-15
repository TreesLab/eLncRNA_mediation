"""Summarize sensitivity classifications and retention across models."""

import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python_deps"))

import numpy as np
import pandas as pd

from infer import RES, TCGA

MODEL_NAMES = ("M0", "M1", "M2", "M0s", "M3")
TCGA_COMPARISONS = (("M1", "M0"), ("M2", "M0"), ("M3", "M0s"))
GTEX_COMPARISONS = (("M1", "M0"),)
CANCER_AXIS_COLUMNS = ["L", "E", "cancer"]
TIER_RANKS = {"T1": 0, "T2-1": 1, "T2-2": 2, "T3": 3, "T4": 4}


def combine(df, expected):
    if len(df) != expected:
        return "unassessable"

    labels = []
    for branch in df.itertuples():
        if not np.isfinite(branch.p) or not np.isfinite(branch.partial_p):
            return "unassessable"
        if branch.p >= 0.05 or branch.partial_p >= 0.05:
            continue

        best_model = np.argmax([branch.posterior_m1, branch.posterior_m2, branch.posterior_m3])
        # The first BN topology follows the cis-to-trans direction of each branch.
        if branch.branch == "A":
            model_labels = ("L_to_E", "E_to_L", "independent")
        else:
            model_labels = ("E_to_L", "L_to_E", "independent")
        labels.append(model_labels[best_model])

    if not labels:
        return "no_PCT_passing_branch"
    return labels[0] if len(set(labels)) == 1 else "conflict"


def classify_axes(axes, trios, branches, branch_dir=None):
    branch_dir = RES if branch_dir is None else branch_dir
    branch_groups = dict(tuple(branches.groupby(["axis_id", "model"])))
    records = []
    for axis in axes.itertuples():
        expected_branches = (trios.axis_id == axis.axis_id).sum()
        record = axis._asdict()
        record["dataset"] = "TCGA" if axis.key in TCGA else "GTEx"

        for model in MODEL_NAMES:
            model_branches = branch_groups.get((axis.axis_id, model), pd.DataFrame())
            record[model] = combine(model_branches, expected_branches)
            record[f"{model}_n"] = int(model_branches.n.iloc[0]) if len(model_branches) else 0
            record[f"{model}_rho"] = model_branches.rho.iloc[0] if len(model_branches) else np.nan

        record["unassessable_reason"] = ""
        if record["M0"] == "unassessable":
            unavailable_path = branch_dir / f"{axis.key}.unavailable.tsv"
            reason = "insufficient_residual_df_or_nonvariable_branch"
            if unavailable_path.exists():
                unavailable_axes = pd.read_csv(unavailable_path, sep="\t")
                matches = unavailable_axes[unavailable_axes.axis_id == axis.axis_id]
                if len(matches):
                    reason = matches.reason.iloc[0]
            record["unassessable_reason"] = reason

        if record["dataset"] == "GTEx":
            for model in ("M2", "M0s", "M3"):
                record[model] = "not_applicable"
        records.append(record)

    return pd.DataFrame(records)


def summarize_comparison(axes, group, model, baseline_model):
    assessable = axes[(axes[baseline_model] != "unassessable") & (axes[model] != "unassessable")]
    baseline = assessable[assessable[baseline_model] == "L_to_E"]
    retained = baseline[baseline[model] == "L_to_E"]
    adjusted_count = int((assessable[model] == "L_to_E").sum())
    return {
        "group": group,
        "model": model,
        "baseline": baseline_model,
        "original_axes": len(axes),
        "assessable_axes": len(assessable),
        "baseline_L_to_E": len(baseline),
        "adjusted_L_to_E": adjusted_count,
        "retained_L_to_E": len(retained),
        "retention_rate": len(retained) / len(baseline) if len(baseline) else None,
        "flipped_to_E_to_L": int((baseline[model] == "E_to_L").sum()),
        "changed_to_independent": int((baseline[model] == "independent").sum()),
        "changed_to_conflict": int((baseline[model] == "conflict").sum()),
        "lost_PCT": int((baseline[model] == "no_PCT_passing_branch").sum()),
        "original_axes_adjusted_L_to_E": adjusted_count,
    }


def summarize_axes(axis_results):
    records = []
    for dataset, axes in axis_results.groupby("dataset"):
        comparisons = TCGA_COMPARISONS if dataset == "TCGA" else GTEX_COMPARISONS
        for model, baseline in comparisons:
            records.append(summarize_comparison(axes, dataset, model, baseline))

    for tissue_key, axes in axis_results.groupby("key"):
        comparisons = TCGA_COMPARISONS if tissue_key in TCGA else GTEX_COMPARISONS
        for model, baseline in comparisons:
            records.append(summarize_comparison(axes, tissue_key, model, baseline))
    return pd.DataFrame(records)


def cancer_axis_keys(annotations):
    return set(map(tuple, annotations[CANCER_AXIS_COLUMNS].drop_duplicates().to_numpy()))


def summarize_tier(annotations, dataset, model, annotation, tier):
    original = cancer_axis_keys(annotations)
    assessable = annotations[
        (annotations["base"] != "unassessable") & (annotations["adjusted"] != "unassessable")
    ]
    baseline = assessable[assessable["base"] == "L_to_E"]
    # A retained cancer axis needs a supporting tissue with both mediated classifications.
    retained = baseline[baseline["adjusted"] == "L_to_E"]
    if annotation == "Direction-consistent":
        retained = retained[np.sign(retained["newrho"]) == np.sign(retained["original_pair_rho"])]

    baseline_keys = cancer_axis_keys(baseline)
    retained_keys = cancer_axis_keys(retained) & baseline_keys
    baseline_ranks = baseline.groupby(CANCER_AXIS_COLUMNS).tier_rank.min().to_dict()
    retained_ranks = retained.groupby(CANCER_AXIS_COLUMNS).tier_rank.min().to_dict()
    downgraded = sum(retained_ranks[key] > baseline_ranks[key] for key in retained_keys)
    return {
        "dataset": dataset,
        "model": model,
        "annotation": annotation,
        "tier": tier,
        "original_unique_axes": len(original),
        "assessable_unique_axes": len(cancer_axis_keys(assessable)),
        "baseline_unique_axes": len(baseline_keys),
        "retained_unique_axes": len(retained_keys),
        "retention_rate": len(retained_keys) / len(baseline_keys) if baseline_keys else None,
        "retained_with_tier_downgrade": downgraded,
    }


def summarize_tier_retention(axis_results, original_tiers):
    records = []
    scopes = (("TCGA", ("M1", "M2", "M3")), ("GTEx", ("M1",)), ("Combined", ("Final",)))
    for dataset, models in scopes:
        axes = axis_results if dataset == "Combined" else axis_results[axis_results.dataset == dataset]
        for model in models:
            comparison = axes.copy()
            comparison["base"] = comparison["M0s"] if model == "M3" else comparison["M0"]
            if model == "Final":
                is_tcga = comparison.dataset == "TCGA"
                comparison["adjusted"] = np.where(is_tcga, comparison.M2, comparison.M1)
                comparison["newrho"] = np.where(is_tcga, comparison.M2_rho, comparison.M1_rho)
            else:
                comparison["adjusted"] = comparison[model]
                comparison["newrho"] = comparison[f"{model}_rho"]

            # Carry forward the original evidence annotations and combine support across tissues.
            annotated = original_tiers.merge(
                comparison[["axis_id", "base", "adjusted", "newrho"]], on="axis_id", how="inner",
            )
            for annotation, tier_column in (
                ("Cancer-associated", "evidence_tier"),
                ("Direction-consistent", "direction_tier"),
            ):
                eligible = annotated[annotated.cancer_axis.notna() & annotated[tier_column].notna()].copy()
                eligible["tier_rank"] = eligible[tier_column].map(TIER_RANKS)
                # Assign each cancer axis to its highest original tier within the current scope.
                eligible["highest_original_rank"] = eligible.groupby(
                    CANCER_AXIS_COLUMNS,
                ).tier_rank.transform("min")
                for tier in ["All"] + sorted(eligible[tier_column].unique()):
                    tier_axes = eligible
                    if tier != "All":
                        tier_axes = eligible[eligible.highest_original_rank == TIER_RANKS[tier]]
                    records.append(summarize_tier(tier_axes, dataset, model, annotation, tier))
    return pd.DataFrame(records)


def main():
    source_tables = Path(os.environ.get("CONFOUND_TABLE_DIR", RES))
    branch_dir = Path(os.environ.get("CONFOUND_BRANCH_DIR", RES))
    RES.mkdir(parents=True, exist_ok=True)
    axes = pd.read_csv(source_tables / "original_axes.tsv", sep="\t")
    trios = pd.read_csv(source_tables / "original_trios.tsv", sep="\t")
    tiers = pd.read_csv(source_tables / "original_tiers.tsv", sep="\t")
    branches = pd.concat(
        [pd.read_csv(path, sep="\t") for path in sorted(branch_dir.glob("*.branches.tsv"))],
        ignore_index=True,
    )
    branches.to_csv(RES / "branch_results.tsv.gz", sep="\t", index=False, compression="gzip")

    axis_results = classify_axes(axes, trios, branches, branch_dir)
    axis_results.to_csv(RES / "axis_results.tsv", sep="\t", index=False)
    summary = summarize_axes(axis_results)
    summary.to_csv(RES / "summary.tsv", sep="\t", index=False)
    tier_retention = summarize_tier_retention(axis_results, tiers)
    tier_retention.to_csv(RES / "tier_retention.tsv", sep="\t", index=False)

    print(summary.head(4).to_string(index=False), flush=True)
    print(
        "ORIGINAL_CANCER_AXES",
        tiers[tiers.cancer_axis.notna()].drop_duplicates(CANCER_AXIS_COLUMNS).shape[0],
        flush=True,
    )
    print(
        "ORIGINAL_DIRECTION_AXES",
        tiers[tiers.direction_tier.notna()].drop_duplicates(CANCER_AXIS_COLUMNS).shape[0],
        flush=True,
    )


if __name__ == "__main__":
    main()
