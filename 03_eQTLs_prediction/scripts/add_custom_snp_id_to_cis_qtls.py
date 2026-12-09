import pandas as pd


CIS_QTL_COLUMNS = [
    "gene_id",
    "gene_chr",
    "gene_start",
    "gene_end",
    "gene_strand",
    "n_SNPs_in_cis",
    "dist_gene_SNP",
    "original_SNP_id",
    "SNP_chr",
    "SNP_start",
    "SNP_end",
    "nominal_pvalue",
    "r_squared",
    "beta",
    "se",
    "is_leadQTL",
]

OUTPUT_COLUMNS = [
    "gene_id",
    "gene_chr",
    "gene_TSS",
    "gene_strand",
    "n_SNPs_in_cis",
    "dist_gene_SNP",
    "SNP_id",
    "SNP_chr",
    "SNP_pos",
    "nominal_pvalue",
    "r_squared",
    "beta",
    "se",
    "is_leadQTL",
    "original_SNP_id",
]


def read_cis_qtls(path):
    try:
        return pd.read_csv(
            path,
            sep=r"\s+",
            names=CIS_QTL_COLUMNS,
            dtype="object",
            header=None,
        )
    except pd.errors.EmptyDataError:
        return pd.DataFrame(columns=CIS_QTL_COLUMNS)


def read_snp_id_mapping(path):
    mapping_df = pd.read_csv(
        path,
        sep="\t",
        names=["SNP_id", "original_SNP_id", "maf", "N"],
        usecols=["SNP_id", "original_SNP_id"],
        dtype="object",
        header=None,
    )

    missing_key_count = mapping_df["original_SNP_id"].isna().sum()
    if missing_key_count:
        raise ValueError(
            f"{missing_key_count} rows in {path} have missing original_SNP_id values."
        )

    missing_value_count = mapping_df["SNP_id"].isna().sum()
    if missing_value_count:
        raise ValueError(f"{missing_value_count} rows in {path} have missing SNP_id values.")

    mapping_df = mapping_df.drop_duplicates()
    duplicated_keys = mapping_df.loc[
        mapping_df["original_SNP_id"].duplicated(keep=False), "original_SNP_id"
    ].drop_duplicates()

    if not duplicated_keys.empty:
        examples = ", ".join(duplicated_keys.head(10))
        raise ValueError(
            "MAF mapping contains original_SNP_id values that map to multiple SNP_id "
            f"values. Examples: {examples}"
        )

    return mapping_df


def validate_collapsed_coordinates(df, qtl_path):
    mismatched_gene_coords = df.loc[df["gene_start"] != df["gene_end"]]
    if not mismatched_gene_coords.empty:
        examples = ", ".join(
            (
                mismatched_gene_coords["gene_id"]
                + ":"
                + mismatched_gene_coords["gene_start"]
                + "-"
                + mismatched_gene_coords["gene_end"]
            )
            .head(10)
            .astype(str)
        )
        raise ValueError(
            f"{len(mismatched_gene_coords)} rows in {qtl_path} have gene_start != "
            f"gene_end. Examples: {examples}"
        )

    mismatched_snp_coords = df.loc[df["SNP_start"] != df["SNP_end"]]
    if not mismatched_snp_coords.empty:
        examples = ", ".join(
            (
                mismatched_snp_coords["original_SNP_id"]
                + ":"
                + mismatched_snp_coords["SNP_start"]
                + "-"
                + mismatched_snp_coords["SNP_end"]
            )
            .head(10)
            .astype(str)
        )
        raise ValueError(
            f"{len(mismatched_snp_coords)} rows in {qtl_path} have SNP_start != "
            f"SNP_end. Examples: {examples}"
        )


cis_qtls_df = read_cis_qtls(snakemake.input.cisQTL)

if cis_qtls_df.empty:
    pd.DataFrame(columns=OUTPUT_COLUMNS).to_csv(
        snakemake.output[0],
        sep="\t",
        index=False,
    )
else:
    validate_collapsed_coordinates(cis_qtls_df, snakemake.input.cisQTL)
    cis_qtls_df = cis_qtls_df.assign(
        gene_TSS=cis_qtls_df["gene_start"],
        SNP_pos=cis_qtls_df["SNP_start"],
    )

    snp_id_mapping_df = read_snp_id_mapping(snakemake.input.SNP_info)

    merged_df = cis_qtls_df.merge(
        snp_id_mapping_df,
        on="original_SNP_id",
        how="left",
        validate="many_to_one",
    )

    missing_snp_ids = (
        merged_df.loc[merged_df["SNP_id"].isna(), "original_SNP_id"]
        .drop_duplicates()
        .astype(str)
    )
    if not missing_snp_ids.empty:
        examples = ", ".join(missing_snp_ids.head(10))
        raise ValueError(
            f"{len(missing_snp_ids)} original_SNP_id values in {snakemake.input.cisQTL} "
            f"could not be mapped to SNP_id using {snakemake.input.SNP_info}. "
            f"Examples: {examples}"
        )

    merged_df.to_csv(
        snakemake.output[0],
        sep="\t",
        index=False,
        columns=OUTPUT_COLUMNS,
    )
