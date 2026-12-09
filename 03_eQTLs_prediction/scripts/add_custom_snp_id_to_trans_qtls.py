import pandas as pd


TRANS_QTL_COLUMNS = [
    "gene_id",
    "gene_chr",
    "gene_TSS",
    "original_SNP_id",
    "SNP_chr",
    "SNP_pos",
    "nominal_pvalue",
    "adjusted_pvalue",
    "correlation",
]

OUTPUT_COLUMNS = [
    "gene_id",
    "gene_chr",
    "gene_TSS",
    "SNP_id",
    "SNP_chr",
    "SNP_pos",
    "nominal_pvalue",
    "adjusted_pvalue",
    "correlation",
    "original_SNP_id",
]


def read_trans_qtls(path):
    try:
        return pd.read_csv(
            path,
            sep=r"\s+",
            names=TRANS_QTL_COLUMNS,
            dtype="object",
            header=None,
        )
    except pd.errors.EmptyDataError:
        return pd.DataFrame(columns=TRANS_QTL_COLUMNS)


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


trans_qtls_df = read_trans_qtls(snakemake.input.transQTL)

if trans_qtls_df.empty:
    pd.DataFrame(columns=OUTPUT_COLUMNS).to_csv(
        snakemake.output[0],
        sep="\t",
        index=False,
    )
else:
    snp_id_mapping_df = read_snp_id_mapping(snakemake.input.SNP_info)

    merged_df = trans_qtls_df.merge(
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
            f"{len(missing_snp_ids)} original_SNP_id values in {snakemake.input.transQTL} "
            f"could not be mapped to SNP_id using {snakemake.input.SNP_info}. "
            f"Examples: {examples}"
        )

    merged_df.to_csv(
        snakemake.output[0],
        sep="\t",
        index=False,
        columns=OUTPUT_COLUMNS,
    )
