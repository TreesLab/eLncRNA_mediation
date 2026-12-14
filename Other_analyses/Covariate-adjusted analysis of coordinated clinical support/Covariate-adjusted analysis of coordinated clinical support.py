import argparse
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.sandwich_covariance import cov_cluster_2groups


SCRIPT_DIR = Path(__file__).parent
TABLE_S4_NAME = "Additional file 5_TableS4_Genetic_clinicial_evidence.xlsx"
TABLE_S5_NAME = "Additional file 6_TableS5_Tiered eLncRNA-eGene-cancer axes_new.xlsx"
RESULTS_NAME = "clinical_results.csv"
AUDIT_NAME = "clinical_audit.csv.gz"

AXES_SHEET = "Tiered axes"
AXES_FIRST_DATA_ROW = 4
AXES_LNC_COLUMN = 0
AXES_GENE_COLUMN = 6
AXES_TISSUE_COLUMN = 12
AXES_DATASET_COLUMN = 13
AXES_CANCER_COLUMN = 14
AXES_CORRELATION_COLUMN = 15
DATASETS = {1: "TCGA", 2: "GTEx"}

CLINICAL_GENE_COLUMN = 0
FIRST_CANCER_COLUMN = 3
CANCER_COUNT = 16
# Each clinical evidence type has its own block of effect columns and significance columns.
CLINICAL_COLUMNS = {
    "OS_PFI (unicox)": (("OS", 3, 19), ("PFI", 35, 51)),
    "DEG (GEPIA3)": (("DE", 3, 19),),
}
METHODS = ("DE", "OS", "PFI")


def read_pairs(table_path):
    rows = []
    workbook = openpyxl.load_workbook(table_path, read_only=True, data_only=True)
    try:
        sheet = workbook[AXES_SHEET]
        sheet.reset_dimensions()
        for row in sheet.iter_rows(min_row=AXES_FIRST_DATA_ROW, values_only=True):
            dataset_code = row[AXES_DATASET_COLUMN]
            cancers = row[AXES_CANCER_COLUMN]
            correlation = row[AXES_CORRELATION_COLUMN]
            if (
                dataset_code not in DATASETS
                or not isinstance(correlation, (int, float))
                or not cancers
            ):
                continue

            for cancer in str(cancers).split("/"):
                rows.append(
                    (
                        row[AXES_LNC_COLUMN],
                        row[AXES_GENE_COLUMN],
                        row[AXES_TISSUE_COLUMN],
                        DATASETS[dataset_code],
                        cancer,
                        abs(correlation),
                    )
                )
    finally:
        workbook.close()

    axes = pd.DataFrame(
        rows, columns=["lnc", "gene", "tissue", "dataset", "cancer", "rho"]
    ).drop_duplicates()
    print("mapping", axes.groupby(["dataset", "cancer"]).size(), flush=True)

    # Use the maximum absolute correlation across tissues for each pair within a dataset and cancer type.
    pair_columns = ["dataset", "lnc", "gene", "cancer"]
    pairs = axes.groupby(pair_columns, as_index=False)["rho"].max()
    print("pairs", pairs.groupby("dataset").size(), flush=True)
    return pairs


def numeric_cell(row, column):
    if column < len(row):
        value = row[column]
        if isinstance(value, (int, float)) and np.isfinite(value):
            return value
    return np.nan


def read_clinical_support(table_path):
    support = {}
    workbook = openpyxl.load_workbook(table_path, read_only=True, data_only=True)
    try:
        for sheet_name, method_columns in CLINICAL_COLUMNS.items():
            sheet = workbook[sheet_name]
            sheet.reset_dimensions()
            rows = sheet.iter_rows(values_only=True)
            next(rows)
            header = next(rows)
            cancers = header[FIRST_CANCER_COLUMN : FIRST_CANCER_COLUMN + CANCER_COUNT]

            for row in rows:
                if not row[CLINICAL_GENE_COLUMN]:
                    continue
                for offset, cancer in enumerate(cancers):
                    for method, effect_start, significance_start in method_columns:
                        effect = numeric_cell(row, effect_start + offset)
                        significance = numeric_cell(row, significance_start + offset)
                        supported = np.nan
                        if np.isfinite(effect) and np.isfinite(significance):
                            supported = int(
                                significance < 0.05
                                and (method != "DE" or abs(effect) > 1)
                            )
                        support[(row[CLINICAL_GENE_COLUMN], cancer, method)] = supported
    finally:
        workbook.close()

    return support


def analyze_pairs(pairs, support):
    summaries = []
    audit_rows = []

    for dataset, dataset_pairs in pairs.groupby("dataset"):
        for method in METHODS:
            records = dataset_pairs.copy()
            records["L"] = [
                support.get((lnc, cancer, method), np.nan)
                for lnc, cancer in zip(records["lnc"], records["cancer"])
            ]
            records["Y"] = [
                support.get((gene, cancer, method), np.nan)
                for gene, cancer in zip(records["gene"], records["cancer"])
            ]
            eligible_count = len(records)
            records = records.dropna()
            print(
                dataset,
                method,
                eligible_count,
                len(records),
                pd.crosstab(records["L"], records["Y"]).to_dict(),
                flush=True,
            )

            fit = smf.glm(
                "Y ~ L + rho + C(cancer)", records, family=sm.families.Binomial()
            ).fit()
            covariance, _, _ = cov_cluster_2groups(
                fit, pd.factorize(records["lnc"])[0], pd.factorize(records["gene"])[0]
            )
            coefficient_index = fit.params.index.get_loc("L")
            coefficient = fit.params["L"]
            standard_error = np.sqrt(covariance[coefficient_index, coefficient_index])
            p_value = 2 * norm.sf(abs(coefficient / standard_error))

            lnc_supported = records["L"] == 1
            gene_supported = records["Y"] == 1
            summaries.append(
                {
                    "Dataset": dataset,
                    "Method": method,
                    "Eligible pair-cancer records": eligible_count,
                    "Complete records": len(records),
                    "Unique eLncRNAs": records["lnc"].nunique(),
                    "Unique eGenes": records["gene"].nunique(),
                    "Cancer types": records["cancer"].nunique(),
                    "Both": int((lnc_supported & gene_supported).sum()),
                    "eLncRNA only": int((lnc_supported & ~gene_supported).sum()),
                    "eGene only": int((~lnc_supported & gene_supported).sum()),
                    "Neither": int((~lnc_supported & ~gene_supported).sum()),
                    "Adjusted OR": np.exp(coefficient),
                    "CI lower": np.exp(coefficient - 1.96 * standard_error),
                    "CI upper": np.exp(coefficient + 1.96 * standard_error),
                    "P": p_value,
                    "Converged": fit.converged,
                }
            )
            records["method"] = method
            audit_rows.append(records)

    results = pd.DataFrame(summaries)
    results["BH-FDR"] = multipletests(results["P"], method="fdr_bh")[1]
    return results, pd.concat(audit_rows)


def write_outputs(results, audit, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    print(results.to_string(index=False), flush=True)
    results.to_csv(output_dir / RESULTS_NAME, index=False)
    audit.to_csv(output_dir / AUDIT_NAME, index=False)


def main():
    parser = argparse.ArgumentParser(
        description="Covariate-adjusted analysis of coordinated clinical support.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--table-s4",
        type=Path,
        default=SCRIPT_DIR / TABLE_S4_NAME,
        help="Additional file 5 (Table S4) clinical support workbook",
    )
    parser.add_argument(
        "--table-s5",
        type=Path,
        default=SCRIPT_DIR / TABLE_S5_NAME,
        help="Additional file 6 (Table S5) tiered axes workbook",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=SCRIPT_DIR,
        help="Directory for the results and audit CSV files",
    )
    args = parser.parse_args()
    for option, path, label in (
        ("--table-s4", args.table_s4, "Table S4"),
        ("--table-s5", args.table_s5, "Table S5"),
    ):
        if not path.is_file():
            parser.error(f"{option}: {label} workbook not found at {path}")

    pairs = read_pairs(args.table_s5)
    support = read_clinical_support(args.table_s4)
    results, audit = analyze_pairs(pairs, support)
    write_outputs(results, audit, args.output_dir)


if __name__ == "__main__":
    main()
