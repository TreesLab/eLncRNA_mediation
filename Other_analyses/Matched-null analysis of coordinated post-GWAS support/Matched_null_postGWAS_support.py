"""Test coordinated post-GWAS support against a stratified matched null."""

import argparse
from collections import Counter
from contextlib import closing
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from statsmodels.stats.multitest import multipletests


METHODS = ["COLOC", "SPrediXcan", "MR", "SMR"]
TISSUE_PAIR_KEYS = ["tissue", "lncRNA_id", "eGene_id"]
DATASET_PAIR_KEYS = ["dataset", "lncRNA_id", "eGene_id"]
QTL_COLUMNS = ["lead_snp_hg38", "nominal_p", "rank", "locus"]
DEFAULT_PERMUTATIONS = 1_000_000
RANDOM_SEED = 20261202


def read_lead_qtls(table_path):
    records = []
    with closing(load_workbook(table_path, read_only=True, data_only=True)) as workbook:
        for sheet_name in ("lncRNA_TCGA", "lncRNA_GTEx", "PCG_TCGA", "PCG_GTEx"):
            gene_type, dataset = sheet_name.split("_")
            qtl_type = "lnc-eQTL" if gene_type == "lncRNA" else "pc-eQTL"
            rows = workbook[sheet_name].values
            group_headings = next(rows)
            tissue_headings = next(rows)
            snp_columns = {}
            p_columns = {}
            group = None
            # The two wide column blocks use merged group headings and repeat tissue names.
            for index, (heading, tissue) in enumerate(zip(group_headings, tissue_headings)):
                if heading is not None:
                    group = heading
                if group == f"lead {qtl_type} SNP_id (hg38)" and tissue:
                    snp_columns[tissue] = index
                elif group == "nominal P" and tissue:
                    p_columns[tissue] = index
            if not snp_columns or snp_columns.keys() != p_columns.keys():
                raise ValueError(f"Mismatched GRCh38 SNP and nominal P tissue columns in {sheet_name}")

            for row in rows:
                gene_id = row[0]
                if not gene_id:
                    continue
                for tissue, snp_index in snp_columns.items():
                    snp = row[snp_index]
                    nominal_p = row[p_columns[tissue]]
                    if (
                        isinstance(snp, str)
                        and snp.startswith("chr")
                        and isinstance(nominal_p, (int, float))
                        and 0 < nominal_p <= 1
                    ):
                        records.append((dataset, tissue, gene_id, gene_type, snp, nominal_p))
    return pd.DataFrame.from_records(
        records,
        columns=["dataset", "tissue", "gene_id", "gene_type", "lead_snp_hg38", "nominal_p"],
    )


def read_inference(table_path):
    combined_sheet = "BN+PCT+bidirectional inference"
    records = []
    with closing(load_workbook(table_path, read_only=True, data_only=True)) as workbook:
        for sheet_name, branch, lncrna_column, egene_column in (
            ("lnc-eQTL_eLncRNA_eGene", "lncQTL_eLncRNA_eGene", 3, 5),
            ("pc-eQTL_eGene_eLncRNA", "eQTL_eGene_eLncRNA", 5, 3),
        ):
            for row in workbook[sheet_name].iter_rows(min_row=3, max_col=12, values_only=True):
                tissue, anchor_snp = row[:2]
                lncrna_id, egene_id = row[lncrna_column], row[egene_column]
                if tissue and lncrna_id and egene_id:
                    # Column L holds the correlation before adjustment for the anchor QTL.
                    records.append((tissue, lncrna_id, egene_id, branch, anchor_snp, row[11], 0))

        for row in workbook[combined_sheet].iter_rows(min_row=6, max_col=9, values_only=True):
            lncrna_id, egene_id, tissue = row[0], row[2], row[4]
            if tissue and lncrna_id and egene_id:
                # Column I marks eLncRNA-mediated models without conflict.
                records.append((tissue, lncrna_id, egene_id, combined_sheet, None, None, int(row[8] == 1)))
    return pd.DataFrame.from_records(
        records,
        columns=[*TISSUE_PAIR_KEYS, "source_sheet", "anchor_snp", "rho_before", "lnc_mediated"],
    )


def read_post_gwas_support(table_path):
    records = []
    with closing(load_workbook(table_path, read_only=True, data_only=True)) as workbook:
        rows = workbook["Post-GWAS (4 analyses)"].iter_rows(min_row=3, max_col=11, values_only=True)
        for row in rows:
            dataset, gene_id = row[1], row[4]
            if gene_id:
                # Columns H–K hold the four recorded pass flags.
                records.append((dataset, gene_id, *(int(flag == 1) for flag in row[7:11])))
    return pd.DataFrame.from_records(
        records, columns=["dataset", "gene_id", *METHODS]
    )


def rank_lead_qtls(qtls):
    assert not qtls.duplicated(["tissue", "gene_id"]).any()
    assert qtls["nominal_p"].between(0, 1, inclusive="right").all()

    # Rank within tissue and gene type so smaller P values give higher ranks.
    qtls["rank"] = qtls.groupby(["tissue", "gene_type"])["nominal_p"].rank(
        ascending=False, pct=True
    )
    snps = qtls["lead_snp_hg38"]
    chromosome = snps.str.extract(r"^(chr[^_]+)_")[0]
    position = snps.str.extract(r"^chr[^_]+_(\d+)_")[0].astype(int)
    qtls["locus"] = chromosome + ":" + ((position - 1) // 1_000_000).astype(str)
    return qtls


def select_tissue_anchors(trios, tissue_pairs):
    pair_qtls = tissue_pairs[
        TISSUE_PAIR_KEYS + ["lnc_rank", "e_rank", "lnc_lead_snp_hg38", "e_lead_snp_hg38"]
    ].drop_duplicates(TISSUE_PAIR_KEYS)
    anchor_candidates = (
        trios[TISSUE_PAIR_KEYS + ["source_sheet", "anchor_snp"]]
        .dropna(subset=["anchor_snp"])
        .drop_duplicates()
        .merge(pair_qtls, on=TISSUE_PAIR_KEYS, validate="many_to_one")
    )

    # The trio direction determines which gene's lead QTL can serve as its anchor.
    pcg_anchored = anchor_candidates["source_sheet"].str.startswith("eQTL")
    anchor_candidates["anchor_rank"] = np.where(
        pcg_anchored, anchor_candidates["e_rank"], anchor_candidates["lnc_rank"]
    )
    expected_snp = np.where(
        pcg_anchored,
        anchor_candidates["e_lead_snp_hg38"],
        anchor_candidates["lnc_lead_snp_hg38"],
    )
    anchors = anchor_candidates[anchor_candidates["anchor_snp"] == expected_snp]
    anchors = anchors.sort_values(
        ["anchor_rank", "anchor_snp", "source_sheet"], ascending=[False, True, True]
    ).drop_duplicates(TISSUE_PAIR_KEYS)
    return anchors[
        TISSUE_PAIR_KEYS + ["anchor_snp", "source_sheet", "anchor_rank"]
    ].rename(columns={"source_sheet": "anchor_branch"})


def prepare_candidate_pairs(qtls, inference):
    combined_rows = inference["source_sheet"].str.startswith("BN+")
    tissue_pairs = inference[combined_rows].copy()
    trios = inference[~combined_rows].copy()
    trios["absRho"] = trios["rho_before"].abs()
    tissue_correlations = trios.groupby(TISSUE_PAIR_KEYS)["absRho"].median()
    tissue_pairs = tissue_pairs.merge(tissue_correlations, on=TISSUE_PAIR_KEYS, how="left")

    tissue_datasets = qtls.drop_duplicates("tissue").set_index("tissue")["dataset"]
    tissue_pairs["dataset"] = tissue_pairs["tissue"].map(tissue_datasets)
    assert tissue_pairs["dataset"].notna().all()
    assert tissue_pairs["lnc_mediated"].sum() == 6664

    for gene_type, pair_id, prefix in (
        ("lncRNA", "lncRNA_id", "lnc"),
        ("PCG", "eGene_id", "e"),
    ):
        renamed_columns = {"gene_id": pair_id}
        renamed_columns.update({column: f"{prefix}_{column}" for column in QTL_COLUMNS})
        lead_qtls = qtls.loc[
            qtls["gene_type"] == gene_type, ["tissue", "gene_id", *QTL_COLUMNS]
        ].rename(columns=renamed_columns)
        tissue_pairs = tissue_pairs.merge(
            lead_qtls, on=["tissue", pair_id], how="left", validate="many_to_one"
        )

    anchors = select_tissue_anchors(trios, tissue_pairs)
    tissue_pairs = tissue_pairs.drop(columns=["anchor_snp"]).merge(
        anchors, on=TISSUE_PAIR_KEYS, how="left", validate="many_to_one"
    )
    anchor_snps = tissue_pairs["anchor_snp"]
    chromosome = anchor_snps.str.extract(r"^(chr[^_]+)_")[0]
    position = pd.to_numeric(anchor_snps.str.extract(r"^chr[^_]+_(\d+)_")[0])
    locus_bins = ((position - 1) // 1_000_000).astype("Int64").astype(str)
    tissue_pairs["anchor_locus"] = chromosome + ":" + locus_bins

    # Assign the label across all tissues before selecting a complete representative.
    matching_columns = ["absRho", "lnc_rank", "e_rank", "anchor_snp"]
    tissue_pairs["complete"] = tissue_pairs[matching_columns].notna().all(axis=1)
    candidate_pairs = tissue_pairs.groupby(DATASET_PAIR_KEYS, as_index=False).agg(
        selected=("lnc_mediated", "max"),
        n_contexts=("tissue", "size"),
        n_complete=("complete", "sum"),
    )
    representative_tissues = (
        tissue_pairs[tissue_pairs["complete"]]
        .sort_values(["absRho", "tissue"], ascending=[False, True])
        .drop_duplicates(DATASET_PAIR_KEYS)
    )
    representative_columns = [
        *DATASET_PAIR_KEYS,
        "tissue",
        "absRho",
        "anchor_snp",
        "anchor_branch",
        "anchor_rank",
        "anchor_locus",
        *(f"{prefix}_{column}" for prefix in ("lnc", "e") for column in QTL_COLUMNS),
    ]
    return candidate_pairs.merge(
        representative_tissues[representative_columns],
        on=DATASET_PAIR_KEYS,
        how="left",
        validate="one_to_one",
    )


def add_support_categories(candidate_pairs, support):
    # A recorded pass in the same dataset is sufficient to count as support.
    for method in METHODS:
        supported_genes = (
            support[support[method] == 1].groupby("dataset")["gene_id"].agg(set).to_dict()
        )
        categories = []
        for dataset, lncrna_id, egene_id in candidate_pairs[DATASET_PAIR_KEYS].itertuples(
            index=False, name=None
        ):
            dataset_genes = supported_genes.get(dataset, set())
            # The four categories are neither, eGene only, lncRNA only, and both.
            lncrna_supported = lncrna_id in dataset_genes
            egene_supported = egene_id in dataset_genes
            categories.append(2 * int(lncrna_supported) + int(egene_supported))
        candidate_pairs[method] = categories


def stratify_pairs(dataset, dataset_pairs):
    complete_pairs = dataset_pairs[dataset_pairs["n_complete"] > 0].copy()
    median_abs_rho = complete_pairs["absRho"].median()
    complete_pairs["rho_high"] = complete_pairs["absRho"] >= median_abs_rho
    complete_pairs["lnc_high"] = complete_pairs["lnc_rank"] >= 0.5
    complete_pairs["e_high"] = complete_pairs["e_rank"] >= 0.5
    stratum_columns = ["anchor_locus", "lnc_high", "e_high", "rho_high"]
    complete_pairs["stratum"] = complete_pairs.groupby(stratum_columns).ngroup()

    strata = list(complete_pairs.groupby("stratum"))
    exchangeable = {
        stratum_id: 0 < pairs["selected"].sum() < len(pairs)
        for stratum_id, pairs in strata
    }
    complete_pairs["exchangeable"] = complete_pairs["stratum"].map(exchangeable)
    coverage = [
        dataset,
        len(dataset_pairs),
        int(dataset_pairs["selected"].sum()),
        len(complete_pairs),
        int(complete_pairs["selected"].sum()),
        int(complete_pairs["exchangeable"].sum()),
        int(complete_pairs.loc[complete_pairs["exchangeable"], "selected"].sum()),
        len(strata),
        int(complete_pairs.groupby("stratum")["exchangeable"].first().sum()),
        median_abs_rho,
    ]
    return complete_pairs, strata, coverage


def sample_null_counts(strata, method, permutations, rng):
    null_counts = np.zeros((permutations, 4), dtype=np.int32)
    configurations = Counter()

    for _, stratum_pairs in strata:
        selected_count = int(stratum_pairs["selected"].sum())
        category_counts = np.bincount(stratum_pairs[method], minlength=4)
        if not selected_count:
            continue
        if selected_count == len(stratum_pairs):
            null_counts += category_counts
        elif np.count_nonzero(category_counts) == 1:
            null_counts += (category_counts > 0) * selected_count
        else:
            configurations[(tuple(category_counts), selected_count)] += 1

    # Keep first-encounter order and draw independently for every stratum.
    for (category_counts, selected_count), stratum_count in configurations.items():
        for _ in range(stratum_count):
            null_counts += rng.multivariate_hypergeometric(
                category_counts, selected_count, size=permutations, method="marginals"
            )
    return null_counts


def odds_ratio(counts):
    numerator = counts[..., 0].astype(float) * counts[..., 3]
    denominator = counts[..., 1].astype(float) * counts[..., 2]
    return numerator / denominator


def run_matched_null(candidate_pairs, permutations):
    rng = np.random.default_rng(RANDOM_SEED)
    results = []
    coverage = []
    audits = []
    null_distributions = {}

    for dataset, dataset_pairs in candidate_pairs.groupby("dataset"):
        complete_pairs, strata, dataset_coverage = stratify_pairs(dataset, dataset_pairs)
        audits.append(complete_pairs)
        coverage.append(dataset_coverage)
        print(dataset_coverage, flush=True)

        for method in METHODS:
            observed_counts = np.bincount(
                complete_pairs.loc[complete_pairs["selected"] == 1, method], minlength=4
            )
            null_counts = sample_null_counts(strata, method, permutations, rng)
            assert np.all(null_counts.sum(axis=1) == observed_counts.sum())

            observed_or = odds_ratio(observed_counts)
            null_or = odds_ratio(null_counts)
            empirical_p = (1 + np.count_nonzero(null_or >= observed_or)) / (permutations + 1)
            result = [
                dataset,
                method,
                *observed_counts.tolist(),
                observed_or,
                *np.quantile(null_or, [0.025, 0.5, 0.975]),
                empirical_p,
                permutations,
            ]
            results.append(result)
            null_distributions[f"{dataset}_{method}"] = null_or
            print(result, flush=True)

    result_table = pd.DataFrame(
        results,
        columns=[
            "Dataset", "Method", "Neither", "eGene only", "lncRNA only", "Both",
            "Observed OR", "Null 2.5%", "Null median", "Null 97.5%", "Empirical P",
            "Permutations",
        ],
    )
    result_table["BH FDR"] = multipletests(result_table["Empirical P"], method="fdr_bh")[1]
    coverage_table = pd.DataFrame(
        coverage,
        columns=[
            "Dataset", "All pairs", "All selected", "Complete pairs", "Complete selected",
            "Exchangeable pairs", "Exchangeable selected", "Strata", "Exchangeable strata",
            "Abs rho median",
        ],
    )
    return result_table, coverage_table, pd.concat(audits), null_distributions


def write_results(output_dir, results, coverage):
    notes = [
        "Sources: Additional file 2 (Table S1), Additional file 4 (Table S3), and "
        "Additional file 5 (Table S4, Post-GWAS (4 analyses)).",
        "Pair within dataset; representative complete tissue with maximum median "
        "absolute pre-adjustment rho, ties alphabetical.",
        "Rank nominal P within tissue and gene type; high >=0.5. Rho split at dataset median.",
        "Single actual trio anchor: strongest tissue-normalized QTL rank among "
        "constructed branches in representative tissue; ties SNP then branch lexical. "
        "1-Mb bins; frozen strata retained.",
        "Support = any recorded pass in same dataset, absence not proven negative.",
        "Uncorrected cross-product OR, observed and null. Upper-tail empirical P; BH across eight tests.",
        "Independent marginal hypergeometric draws equivalent to within-stratum "
        "label permutations for each method. Seed 20261202.",
        "Physical bins approximate locus, not LD; repeated genes and context count not explicitly matched.",
    ]
    with pd.ExcelWriter(output_dir / "matched_null_results.xlsx", engine="openpyxl") as writer:
        results.to_excel(writer, sheet_name="Results", index=False)
        coverage.to_excel(writer, sheet_name="Coverage", index=False)
        pd.DataFrame({"Notes": notes}).to_excel(writer, sheet_name="Methods", index=False)

        for sheet in writer.book:
            sheet.freeze_panes = "C2"
            sheet.auto_filter.ref = sheet.dimensions
            for cell in sheet[1]:
                cell.font = Font(bold=True, color="FFFFFF")
                cell.fill = PatternFill("solid", fgColor="17365D")
                sheet.column_dimensions[cell.column_letter].width = min(
                    90, max(18, len(str(cell.value)) + 3)
                )

        methods_sheet = writer.book["Methods"]
        methods_sheet.column_dimensions["A"].width = 100
        for (cell,) in methods_sheet.iter_rows(min_row=2):
            cell.alignment = Alignment(wrap_text=True)
            methods_sheet.row_dimensions[cell.row].height = 35


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--table-s1", type=Path, required=True, help="Additional file 2 (Table S1) Excel workbook.",
    )
    parser.add_argument(
        "--table-s3", type=Path, required=True, help="Additional file 4 (Table S3) Excel workbook.",
    )
    parser.add_argument(
        "--table-s4", type=Path, required=True, help="Additional file 5 (Table S4) Excel workbook.",
    )
    parser.add_argument(
        "--output-dir", type=Path, default=Path("."), help="Output directory (default: current directory).",
    )
    parser.add_argument(
        "--permutations", type=int, default=DEFAULT_PERMUTATIONS,
        help="Number of null replicates per dataset and method (default: 1000000).",
    )
    args = parser.parse_args()
    if args.permutations < 1:
        parser.error("--permutations must be a positive integer")

    qtls = rank_lead_qtls(read_lead_qtls(args.table_s1))
    inference = read_inference(args.table_s3)
    support = read_post_gwas_support(args.table_s4)
    candidate_pairs = prepare_candidate_pairs(qtls, inference)

    coverage_by_label = candidate_pairs.groupby(["dataset", "selected"])["n_complete"]
    print(coverage_by_label.agg(["size", lambda counts: (counts > 0).sum()]), flush=True)
    add_support_categories(candidate_pairs, support)
    results, coverage, audit, null_distributions = run_matched_null(
        candidate_pairs, args.permutations
    )

    stratum_columns = ["stratum", "exchangeable", "rho_high", "lnc_high", "e_high"]
    pair_audit = candidate_pairs.merge(
        audit[DATASET_PAIR_KEYS + stratum_columns], on=DATASET_PAIR_KEYS, how="left"
    )
    args.output_dir.mkdir(parents=True, exist_ok=True)
    pair_audit.to_csv(args.output_dir / "matched_null_pair_audit.csv.gz", index=False)
    np.savez_compressed(args.output_dir / "matched_null_null_or.npz", **null_distributions)
    write_results(args.output_dir, results, coverage)
    print(results.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
