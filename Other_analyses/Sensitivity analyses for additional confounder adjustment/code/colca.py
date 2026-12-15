"""Test conditional associations for COLCA1 and competing mediators."""

import os
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python_deps"))

import numpy as np
import pandas as pd
from scipy.stats import t as tdist

from infer import CACHE, RES, basis, design, donor, intnorm, residual


def bh(p):
    """Adjust P values by Benjamini–Hochberg and restore their input order."""
    p_values = np.asarray(p)
    order = np.argsort(p_values)
    adjusted = np.empty_like(p_values)
    ranks = np.arange(1, len(p_values) + 1)
    scaled = p_values[order] * len(p_values) / ranks
    adjusted[order] = np.minimum(1, np.minimum.accumulate(scaled[::-1])[::-1])
    return adjusted


def main():
    source_tables = Path(os.environ.get("CONFOUND_TABLE_DIR", RES))
    RES.mkdir(parents=True, exist_ok=True)
    axes = pd.read_csv(source_tables / "original_axes.tsv", sep="\t")
    trios = pd.read_csv(source_tables / "original_trios.tsv", sep="\t")
    tiers = pd.read_csv(source_tables / "original_tiers.tsv", sep="\t")
    tissue_key = "colontransverse"

    target_genes = set(
        tiers.loc[
            (tiers.L == "ENSG00000196167.10") & (tiers.direction_tier == "T2-1"),
            "E",
        ]
    )
    selected_axes = axes[
        (axes.key == tissue_key) & axes.E.isin(target_genes) & (axes.L_symbol == "COLCA1")
    ]
    assert len(selected_axes) == 8

    with (
        np.load(CACHE / f"{tissue_key}.expr.npz") as expression,
        np.load(CACHE / f"{tissue_key}.geno.npz") as genotype,
    ):
        covariates = pd.read_csv(CACHE / f"{tissue_key}.cov.tsv", sep="\t", index_col=0)
        cells = pd.read_csv(CACHE / f"{tissue_key}.cells.tsv", sep="\t", index_col=0)
        samples = list(covariates.index)
        expression_samples = {
            donor(sample): index for index, sample in enumerate(expression["samples"])
        }
        genotype_samples = {sample: index for index, sample in enumerate(genotype["samples"])}
        gene_rows = {gene: index for index, gene in enumerate(expression["genes"])}
        snp_rows = {snp: index for index, snp in enumerate(genotype["snps"])}

        expression_values = intnorm(
            expression["X"][:, [expression_samples[sample] for sample in samples]]
        )
        genotype_values = genotype["G"][:, [genotype_samples[sample] for sample in samples]]

    mediators = {
        "COLCA1": "ENSG00000196167",
        "POU2AF2": "ENSG00000150750",
        "POU2AF3": "ENSG00000214290",
    }
    mediator_genes = {
        label: next(gene for gene in gene_rows if gene.split(".")[0] == stable_id)
        for label, stable_id in mediators.items()
    }
    mediator_labels = list(mediator_genes)
    mediator_expression = np.column_stack([
        expression_values[gene_rows[gene]] for gene in mediator_genes.values()
    ])
    original_controls = design(covariates)
    cell_composition = cells.reindex(samples).to_numpy(float)

    records = []
    diagnostics = []
    for axis in selected_axes.itertuples():
        branch_a = (trios.axis_id == axis.axis_id) & (trios.branch == "A")
        snp = trios.loc[branch_a, "SNP"].iloc[0]
        lead_genotype = genotype_values[snp_rows[snp]]
        target_expression = expression_values[gene_rows[axis.E]]

        # All three models for this target use the same complete cases.
        complete_cases = (
            np.isfinite(cell_composition).all(axis=1)
            & np.isfinite(lead_genotype)
            & np.isfinite(mediator_expression).all(axis=1)
            & np.isfinite(target_expression)
        )
        outcome = target_expression[complete_cases]
        outcome = (outcome - outcome.mean()) / outcome.std(ddof=1)
        predictors = mediator_expression[complete_cases]
        predictors = (predictors - predictors.mean(axis=0)) / predictors.std(axis=0, ddof=1)
        n_samples = len(outcome)

        baseline_controls = np.column_stack([
            original_controls[complete_cases], lead_genotype[complete_cases],
        ])
        cell_controls = np.column_stack([baseline_controls, cell_composition[complete_cases]])
        models = [
            ("Original_covariates_and_SNP", baseline_controls, [0]),
            ("Plus_cell_composition", cell_controls, [0]),
            ("Joint_competing_mediators", cell_controls, [0, 1, 2]),
        ]

        for model, controls, predictor_indices in models:
            control_basis = basis(controls)
            adjusted_outcome = residual(outcome, control_basis)
            adjusted_predictors = residual(predictors[:, predictor_indices], control_basis)
            rank = control_basis.shape[1] + np.linalg.matrix_rank(adjusted_predictors)
            residual_df = n_samples - rank

            gram = adjusted_predictors.T @ adjusted_predictors
            inverse_gram = np.linalg.inv(gram)
            coefficients = inverse_gram @ adjusted_predictors.T @ adjusted_outcome
            errors = adjusted_outcome - adjusted_predictors @ coefficients

            # HC3 uses leverage from both the controls and the adjusted predictors.
            leverage = np.sum(control_basis * control_basis, axis=1) + np.sum(
                (adjusted_predictors @ inverse_gram) * adjusted_predictors, axis=1,
            )
            weighted_predictors = (errors / (1 - leverage))[:, None] ** 2 * adjusted_predictors
            hc3_covariance = (
                inverse_gram @ (adjusted_predictors.T @ weighted_predictors) @ inverse_gram
            )
            standard_errors = np.sqrt(np.diag(hc3_covariance))
            p_values = 2 * tdist.sf(np.abs(coefficients / standard_errors), residual_df)
            critical_value = tdist.ppf(0.975, residual_df)

            for position, predictor_index in enumerate(predictor_indices):
                records.append({
                    "axis_id": axis.axis_id,
                    "tissue": axis.tissue,
                    "eGene": axis.E,
                    "eGene_symbol": axis.E_symbol,
                    "SNP": snp,
                    "model": model,
                    "predictor": mediator_labels[predictor_index],
                    "n": n_samples,
                    "beta": coefficients[position],
                    "CI_lower": coefficients[position] - critical_value * standard_errors[position],
                    "CI_upper": coefficients[position] + critical_value * standard_errors[position],
                    "P": p_values[position],
                    "residual_df": residual_df,
                })

            if model == "Joint_competing_mediators":
                partial_correlations = np.corrcoef(residual(predictors, control_basis).T)
                diagnostics.append({
                    "axis_id": axis.axis_id,
                    "eGene_symbol": axis.E_symbol,
                    "n": n_samples,
                    "residual_predictor_condition_number": np.linalg.cond(adjusted_predictors),
                    "COLCA1_POU2AF2_partial_r": partial_correlations[0, 1],
                    "COLCA1_POU2AF3_partial_r": partial_correlations[0, 2],
                    "POU2AF2_POU2AF3_partial_r": partial_correlations[1, 2],
                })

    results = pd.DataFrame(records)
    results["BH_q"] = np.nan
    for indices in results.groupby("model").groups.values():
        results.loc[indices, "BH_q"] = bh(results.loc[indices, "P"])

    results.to_csv(RES / "COLCA1_results.tsv", sep="\t", index=False)
    pd.DataFrame(diagnostics).to_csv(RES / "COLCA1_diagnostics.tsv", sep="\t", index=False)
    summary_columns = ["eGene_symbol", "model", "predictor", "n", "beta", "P", "BH_q"]
    print(results[summary_columns].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
