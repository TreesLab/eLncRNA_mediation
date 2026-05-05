import os

import pandas as pd


DRUGGABLE_COLUMNS = [
    "druggable_genome",
    "human_protein_atlas",
    "Open_Target",
    "pharos_Target",
]
STRING_INFO_COLUMNS = ["string_protein_id", "preferred_name", "ENSG"]


# =============================================================================
# 1. Load input tables and build druggable gene sets
# =============================================================================


def require_columns(data, columns, source):
    missing = [column for column in columns if column not in data.columns]
    if missing:
        raise ValueError(f"{source} is missing required columns: {', '.join(missing)}")


def is_one(values):
    return (
        pd.to_numeric(values, errors="coerce").eq(1)
        | values.astype(str).str.strip().eq("1")
    )


def get_druggable_gene_sets(druggable):
    require_columns(
        druggable,
        [
            "ENSEMBL_GENE_ID",
            "APPROVED_DRUG_TARG_CONF",
            "CLINICAL_DRUG_TARG_CONF",
            "DRUG_POTENTIAL_TARGET",
            "Potential drug targets",
            "FDA approved drug targets",
            "prefName",
            "Target Development Level",
        ],
        "druggable table",
    )

    return {
        "druggable_genome": set(
            druggable.loc[
                druggable["APPROVED_DRUG_TARG_CONF"].notna()
                | druggable["CLINICAL_DRUG_TARG_CONF"].notna()
                | druggable["DRUG_POTENTIAL_TARGET"].notna(),
                "ENSEMBL_GENE_ID",
            ].dropna()
        ),
        "human_protein_atlas": set(
            druggable.loc[
                is_one(druggable["Potential drug targets"])
                | is_one(druggable["FDA approved drug targets"]),
                "ENSEMBL_GENE_ID",
            ].dropna()
        ),
        "Open_Target": set(
            druggable.loc[druggable["prefName"].notna(), "ENSEMBL_GENE_ID"].dropna()
        ),
        "pharos_Target": set(
            druggable.loc[
                druggable["Target Development Level"].isin(["Tchem", "Tclin"]),
                "ENSEMBL_GENE_ID",
            ].dropna()
        ),
    }


egenes = pd.read_csv(snakemake.input.eGene, sep="\t", dtype="object")
require_columns(egenes, ["ENSG"], "eGene file")

druggable = pd.read_excel(snakemake.input.druggable_ref, skiprows=1, dtype="object")
druggable_sets = get_druggable_gene_sets(druggable)

protein_info = pd.read_csv(
    snakemake.input.STRING_protein_info_ref,
    sep="\t",
    dtype="object",
    usecols=STRING_INFO_COLUMNS,
)
require_columns(protein_info, STRING_INFO_COLUMNS, "STRING protein info")


# =============================================================================
# 2. Add direct druggability flags to the mediation eGenes
# =============================================================================


def flag_series(values, index):
    flags = pd.Series(pd.NA, index=index, dtype="Int64")
    flags.loc[values] = 1
    return flags


def add_druggability_flags(egenes, druggable_sets):
    output = egenes.copy()
    for column, genes in druggable_sets.items():
        output[column] = flag_series(output["ENSG"].isin(genes), output.index)
    return output


output = add_druggability_flags(egenes, druggable_sets)


# =============================================================================
# 3. Prepare STRING protein mappings for eGenes and druggable target sets
# =============================================================================


def map_egenes_to_string_proteins(egenes, protein_info):
    return (
        egenes.loc[:, ["ENSG"]]
        .drop_duplicates()
        .merge(
            protein_info.loc[:, ["ENSG", "string_protein_id"]],
            on="ENSG",
            how="left",
        )
        .dropna(subset=["string_protein_id"])
        .drop_duplicates()
    )


def get_allowed_string_proteins(protein_info, druggable_sets):
    return {
        dataset: set(
            protein_info.loc[
                protein_info["ENSG"].isin(genes),
                "string_protein_id",
            ].dropna()
        )
        for dataset, genes in druggable_sets.items()
    }


eg_map = map_egenes_to_string_proteins(egenes, protein_info)
allowed_by_dataset = get_allowed_string_proteins(protein_info, druggable_sets)
protein_names = protein_info.drop_duplicates("string_protein_id").set_index(
    "string_protein_id"
)["preferred_name"]


# =============================================================================
# 4. Scan STRING links and retain the best IAS per dataset
# =============================================================================


def make_empty_best_hits():
    return {
        dataset: pd.DataFrame(
            columns=[
                "ENSG",
                f"max_IAS_by_{dataset}",
                f"max_IAS_gene_by_{dataset}",
                "protein2",
            ]
        )
        for dataset in DRUGGABLE_COLUMNS
    }


def get_best_hits_in_chunk(dataset, candidates, protein_names):
    if candidates.empty:
        return candidates

    score_column = f"max_IAS_by_{dataset}"
    gene_column = f"max_IAS_gene_by_{dataset}"

    return (
        candidates.loc[:, ["ENSG", "protein2", "combined_score"]]
        .sort_values(
            ["ENSG", "combined_score", "protein2"],
            ascending=[True, False, True],
        )
        .drop_duplicates("ENSG", keep="first")
        .assign(**{score_column: lambda data: data["combined_score"]})
        .assign(**{gene_column: lambda data: data["protein2"].map(protein_names)})
        .loc[:, ["ENSG", score_column, gene_column, "protein2"]]
    )


def merge_best_hits(current, best_chunk, dataset):
    if best_chunk.empty:
        return current

    if current.empty:
        return best_chunk

    score_column = f"max_IAS_by_{dataset}"
    combined = pd.concat([current, best_chunk], ignore_index=True)
    return (
        combined
        .sort_values(["ENSG", score_column, "protein2"], ascending=[True, False, True])
        .drop_duplicates("ENSG", keep="first")
        .reset_index(drop=True)
    )


def scan_string_links_for_best_hits(
    string_links_file,
    eg_map,
    allowed_by_dataset,
    protein_names,
    chunksize,
):
    best_by_dataset = make_empty_best_hits()
    eg_proteins = set(eg_map["string_protein_id"])
    allowed_union = set().union(*allowed_by_dataset.values())

    if not eg_proteins or not allowed_union:
        return best_by_dataset

    for chunk in pd.read_csv(
        string_links_file,
        sep=r"\s+",
        dtype={
            "protein1": "object",
            "protein2": "object",
            "combined_score": "float64",
        },
        chunksize=chunksize,
    ):
        # Keep only links from eGene proteins to any druggable target protein.
        chunk = chunk.loc[
            chunk["protein1"].isin(eg_proteins)
            & chunk["protein2"].isin(allowed_union),
            ["protein1", "protein2", "combined_score"],
        ]
        if chunk.empty:
            continue

        candidates = chunk.merge(
            eg_map,
            left_on="protein1",
            right_on="string_protein_id",
            how="inner",
        )
        candidates["combined_score"] = candidates["combined_score"] / 1000

        for dataset, allowed in allowed_by_dataset.items():
            best_chunk = get_best_hits_in_chunk(
                dataset,
                candidates.loc[candidates["protein2"].isin(allowed)],
                protein_names,
            )
            best_by_dataset[dataset] = merge_best_hits(
                best_by_dataset[dataset],
                best_chunk,
                dataset,
            )

    return best_by_dataset


best_by_dataset = scan_string_links_for_best_hits(
    snakemake.input.STRING_links_ref,
    eg_map,
    allowed_by_dataset,
    protein_names,
    int(snakemake.params.STRING_links_chunksize),
)


# =============================================================================
# 5. Merge STRING IAS summaries with direct druggability flags
# =============================================================================


def build_string_summary(egenes, best_by_dataset):
    string_summary = egenes.loc[:, ["ENSG"]].drop_duplicates()
    for dataset in DRUGGABLE_COLUMNS:
        score_column = f"max_IAS_by_{dataset}"
        gene_column = f"max_IAS_gene_by_{dataset}"
        string_summary = string_summary.merge(
            best_by_dataset[dataset].loc[:, ["ENSG", score_column, gene_column]],
            on="ENSG",
            how="left",
        )
    return string_summary


string_summary = build_string_summary(egenes, best_by_dataset)
output = output.merge(string_summary, on="ENSG", how="left")


# =============================================================================
# 6. Write final Excel table and run summary
# =============================================================================


def write_log(log_file, egenes, output, eg_map, druggable_sets, allowed_by_dataset):
    os.makedirs(os.path.dirname(log_file), exist_ok=True)
    with open(log_file, "w") as log:
        log.write(f"eGene rows: {len(egenes)}\n")
        log.write(f"output rows: {len(output)}\n")
        log.write(f"STRING-mapped eGenes: {eg_map['ENSG'].nunique()}\n")
        for dataset in DRUGGABLE_COLUMNS:
            log.write(
                f"{dataset} genes: {len(druggable_sets[dataset])}; "
                f"STRING proteins: {len(allowed_by_dataset[dataset])}\n"
            )


os.makedirs(os.path.dirname(snakemake.output[0]), exist_ok=True)
output.to_excel(snakemake.output[0], index=False)

if snakemake.log:
    write_log(
        snakemake.log[0],
        egenes,
        output,
        eg_map,
        druggable_sets,
        allowed_by_dataset,
    )
