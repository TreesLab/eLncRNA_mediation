"""Re-evaluate original regulatory trios under additional covariate adjustment."""

import os
import subprocess
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python_deps"))

import numpy as np
import pandas as pd
from scipy.linalg import qr
from scipy.stats import norm as normal
from scipy.stats import rankdata
from scipy.stats import t as tdist

from prepare import CACHE, RES, donor

R = Path(os.environ.get("CONFOUND_RSCRIPT", "Rscript"))
R_LIBRARY = Path(os.environ.get("CONFOUND_R_LIBRARY", str(ROOT / "r_lib")))
TCGA = {
    "blca", "brca", "cesc", "coad", "hnsc", "kirc", "kirp", "lihc",
    "luad", "lusc", "ov", "prad", "sarc", "stad", "thca", "ucec",
}


def intnorm(x):
    ranks = rankdata(x, axis=1)
    return normal.ppf((ranks - 0.5) / x.shape[1])


def design(df, continuous_age=False):
    columns = []
    for name in df:
        numeric = pd.to_numeric(df[name], errors="coerce")
        # BRCA age remains numeric even when some values are missing.
        if continuous_age and name == "Age":
            columns.append(numeric.to_numpy(float)[:, None])
            continue
        if numeric.notna().all():
            columns.append(numeric.to_numpy(float)[:, None])
        else:
            columns.append(pd.get_dummies(df[name], drop_first=True, dtype=float).to_numpy())
    return np.column_stack([np.ones(len(df))] + columns)


def basis(c):
    covariates = np.asarray(c, float)
    scale = np.std(covariates, axis=0)
    scale[scale == 0] = 1
    scaled_covariates = covariates / scale
    orthogonal, triangular, _ = qr(scaled_covariates, mode="economic", pivoting=True)
    tolerance = max(scaled_covariates.shape) * np.finfo(float).eps * abs(triangular[0, 0])
    rank = int(np.sum(np.abs(np.diag(triangular)) > tolerance))
    return orthogonal[:, :rank]


def residual(x, q):
    return x - q @ (q.T @ x)


def cor(x, y):
    centered_x = x - x.mean()
    centered_y = y - y.mean()
    denominator = np.linalg.norm(centered_x) * np.linalg.norm(centered_y)
    if denominator > 1e-12:
        return np.clip(centered_x @ centered_y / denominator, -1, 1)
    return np.nan


def pcor(x, y, g, rankc):
    n_samples = len(x)
    x_ranks = rankdata(x)
    y_ranks = rankdata(y)
    genotype_ranks = rankdata(g)
    rho = cor(x_ranks, y_ranks)
    x_genotype_rho = cor(x_ranks, genotype_ranks)
    y_genotype_rho = cor(y_ranks, genotype_ranks)
    denominator = np.sqrt((1 - x_genotype_rho * x_genotype_rho) * (1 - y_genotype_rho * y_genotype_rho))
    partial_rho = np.nan
    if denominator > 1e-12:
        partial_rho = np.clip((rho - x_genotype_rho * y_genotype_rho) / denominator, -1, 1)

    def p_value(correlation, degrees_of_freedom):
        if degrees_of_freedom > 0 and np.isfinite(correlation):
            statistic = abs(correlation) * np.sqrt(degrees_of_freedom / max(1 - correlation * correlation, 1e-15))
            return 2 * tdist.sf(statistic, degrees_of_freedom)
        return np.nan

    # Approximate residual degrees of freedom account for covariate regression.
    return (
        rho,
        p_value(rho, n_samples - rankc - 1),
        partial_rho,
        p_value(partial_rho, n_samples - rankc - 2),
    )


def load_tissue_data(key):
    covariates = pd.read_csv(CACHE / f"{key}.cov.tsv", sep="\t", index_col=0, keep_default_na=False)
    samples = list(covariates.index)
    with (
        np.load(CACHE / f"{key}.expr.npz") as expression,
        np.load(CACHE / f"{key}.geno.npz") as genotype,
    ):
        genotype_samples = {sample: index for index, sample in enumerate(genotype["samples"])}
        expression_samples = {donor(sample): index for index, sample in enumerate(expression["samples"])}
        assert len(expression_samples) == len(expression["samples"])

        # Transform expression across the original covariate-matched cohort before
        # restricting each model comparison to complete cases.
        expression_values = intnorm(expression["X"][:, [expression_samples[sample] for sample in samples]])
        genotype_values = genotype["G"][:, [genotype_samples[sample] for sample in samples]]
        gene_rows = {gene: index for index, gene in enumerate(expression["genes"])}
        snp_rows = {snp: index for index, snp in enumerate(genotype["snps"])}
    return samples, covariates, expression_values, genotype_values, gene_rows, snp_rows


def write_branch_models(
    axis_id, key, expression, genotypes, design_matrix, added_covariates, local_cna,
    subtype_labels, complete_cases, binary_output, records,
):
    comparisons = [("Main", complete_cases)]
    if local_cna is not None:
        subtype_cases = complete_cases & subtype_labels.notna().to_numpy()
        labels = subtype_labels[subtype_cases]
        if subtype_cases.sum() >= 100 and labels.nunique() >= 2 and labels.value_counts().min() >= 5:
            comparisons.append(("Subtype", subtype_cases))

    for comparison, sample_mask in comparisons:
        original_design = design_matrix[sample_mask]
        added_design = added_covariates[sample_mask]
        baseline_basis = basis(original_design)
        model_bases = {"M0": baseline_basis, "M1": basis(np.column_stack([original_design, added_design]))}
        if local_cna is not None:
            cna_design = np.column_stack([original_design, added_design, local_cna[sample_mask]])
            model_bases["M2"] = basis(cna_design)
        if comparison == "Subtype":
            subtype_design = pd.get_dummies(subtype_labels[sample_mask], drop_first=True, dtype=float).to_numpy()
            model_bases = {"M0s": baseline_basis, "M3": basis(np.column_stack([cna_design, subtype_design]))}

        n_samples = int(sample_mask.sum())
        for model, covariate_basis in model_bases.items():
            covariate_rank = covariate_basis.shape[1]
            if n_samples - covariate_rank < 30:
                continue
            adjusted_expression = residual(expression[sample_mask], covariate_basis)
            for branch, genotype in genotypes.items():
                selected_genotype = genotype[sample_mask]
                genotype_sd = selected_genotype.std(ddof=1)
                if genotype_sd < 1e-12 or np.min(adjusted_expression.std(0)) < 1e-12:
                    continue
                standardized_genotype = (selected_genotype - selected_genotype.mean()) / genotype_sd
                lncrna, egene = adjusted_expression[:, 0], adjusted_expression[:, 1]
                rho, p_value, partial_rho, partial_p_value = pcor(
                    lncrna, egene, standardized_genotype, covariate_rank,
                )

                # R reads three consecutive vectors per record: genotype, cis, trans.
                cis, trans = (lncrna, egene) if branch == "A" else (egene, lncrna)
                np.concatenate([standardized_genotype, cis, trans]).astype("<f8").tofile(binary_output)
                records.append({
                    "axis_id": axis_id,
                    "key": key,
                    "branch": branch,
                    "model": model,
                    "n": n_samples,
                    "covariate_rank": covariate_rank,
                    "rho": rho,
                    "p": p_value,
                    "partial_rho": partial_rho,
                    "partial_p": partial_p_value,
                    "cis_QTL_r": cor(standardized_genotype, cis),
                })


def run(key, axes, trios, cna, extra, subtypes):
    final_path = RES / f"{key}.branches.tsv"
    if final_path.exists():
        print("REUSE", key, flush=True)
        return

    samples, covariates, expression, genotype, gene_rows, snp_rows = load_tissue_data(key)
    design_matrix = design(covariates, continuous_age=(key == "brca"))
    is_tcga = key in TCGA
    subtype_labels = None
    added_covariates = None
    if is_tcga:
        added_covariates = extra.reindex(samples)
        subtype_labels = subtypes.reindex(samples)
    else:
        cell_path = CACHE / f"{key}.cells.tsv"
        if cell_path.exists():
            added_covariates = pd.read_csv(cell_path, sep="\t", index_col=0).reindex(samples)

    records = []
    unavailable = []
    bn_cache = Path(os.environ.get("CONFOUND_BN_CACHE_DIR", CACHE))
    bn_cache.mkdir(parents=True, exist_ok=True)
    binary_path = bn_cache / f"{key}.bn.bin"
    metadata_path = bn_cache / f"{key}.bn.meta.tsv"
    with binary_path.open("wb") as binary_output:
        for axis in axes.itertuples():
            axis_trios = trios[trios.axis_id == axis.axis_id]
            reason = None
            if axis.L not in gene_rows or axis.E not in gene_rows:
                reason = "expression_gene_unavailable"
            elif added_covariates is None:
                reason = "cell_composition_unavailable"
            elif is_tcga and (axis.L not in cna or axis.E not in cna):
                reason = "CNA_gene_unavailable"
            if reason:
                unavailable.append({"axis_id": axis.axis_id, "key": key, "reason": reason})
                continue

            axis_genotypes = {trio.branch: genotype[snp_rows[trio.SNP]] for trio in axis_trios.itertuples()}
            axis_expression = expression[[gene_rows[axis.L], gene_rows[axis.E]]].T
            added_values = added_covariates.to_numpy(float)
            complete_cases = (
                np.isfinite(axis_expression).all(axis=1)
                & np.isfinite(design_matrix).all(axis=1)
                & np.isfinite(added_values).all(axis=1)
            )
            for branch_genotype in axis_genotypes.values():
                complete_cases &= np.isfinite(branch_genotype)

            # All TCGA main models use the same complete cases, including both CNA values.
            local_cna = None
            if is_tcga:
                local_cna = np.log2(1 + cna.reindex(samples)[[axis.L, axis.E]].to_numpy(float))
                complete_cases &= np.isfinite(local_cna).all(axis=1)
            if complete_cases.sum() < 100:
                unavailable.append({
                    "axis_id": axis.axis_id,
                    "key": key,
                    "reason": "fewer_than_100_complete_samples",
                })
                continue

            write_branch_models(
                axis.axis_id, key, axis_expression, axis_genotypes, design_matrix, added_values,
                local_cna, subtype_labels, complete_cases, binary_output, records,
            )

    pd.DataFrame(unavailable, columns=["axis_id", "key", "reason"]).to_csv(
        RES / f"{key}.unavailable.tsv", sep="\t", index=False,
    )
    if not records:
        print("NO_ASSESSABLE", key, len(unavailable), flush=True)
        return

    pd.DataFrame(records).to_csv(metadata_path, sep="\t", index=False)
    result = subprocess.run(
        [
            str(R), str(ROOT / "code/score_bn.R"), str(R_LIBRARY),
            str(metadata_path), str(binary_path), str(final_path),
        ],
        capture_output=True,
        text=True,
    )
    (RES / f"{key}.R.log").write_text(result.stdout + "\n" + result.stderr)
    if result.returncode:
        raise RuntimeError(key + ": " + result.stderr)

    branch_results = pd.read_csv(final_path, sep="\t")
    posteriors = branch_results[["posterior_m1", "posterior_m2", "posterior_m3"]].to_numpy()
    assert np.allclose(posteriors.sum(1), 1)
    print(
        "INFERENCE", key, "axes", len(axes), "assessed", branch_results.axis_id.nunique(),
        "branch_models", len(branch_results), "unavailable", len(unavailable), flush=True,
    )


def main():
    source_tables = Path(os.environ.get("CONFOUND_TABLE_DIR", RES))
    cna_path = Path(os.environ.get("CONFOUND_CNA_PATH", CACHE / "tcga.cna.tsv.gz"))
    RES.mkdir(parents=True, exist_ok=True)
    axes = pd.read_csv(source_tables / "original_axes.tsv", sep="\t")
    trios = pd.read_csv(source_tables / "original_trios.tsv", sep="\t")
    cna = pd.read_csv(cna_path, sep="\t", index_col=0)
    extra = pd.read_csv(CACHE / "tcga.extra.tsv", sep="\t", index_col=0)
    subtypes = pd.read_csv(CACHE / "tcga.subtypes.tsv", sep="\t", index_col=0).iloc[:, 0]
    for key, tissue_axes in axes.groupby("key"):
        run(key, tissue_axes, trios[trios.key == key], cna, extra, subtypes)
    print("ALL_INFERENCE_COMPLETE", flush=True)


if __name__ == "__main__":
    main()
