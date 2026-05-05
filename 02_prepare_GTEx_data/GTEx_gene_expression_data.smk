
wildcard_constraints:
    gene_type = r"[^.]+"


configfile: "config.yaml"


rule all:
    input:
        expand(
            [
                "expression/{tissue}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz",
                "expression/{tissue}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz.tbi",
            ],
            tissue=config['GTEx_list'],
            gene_type=['lncRNA', 'protein_coding'],
        ),
        "annotation/gencode.v36.annotation.genes.tsv"


# 0. Download GTEx gene expression data

# rule download_GTEx_data:
#     input:
#         config['GTEx_data_download_links']
#     output:
#         directory("GTEx_data/")
#     log:
#         "GTEx_data/download.log"
#     params:
#         GTEx_data = [
#             "GTEx_Analysis_v8_eQTL_expression_matrices.tar",
#             "GTEx_Analysis_v8_eQTL_covariates.tar.gz"
#         ]
#     shell:
#         "cd {output[0]}; wget -i {input[0]} -o {log}; tar -xf {params.GTEx_data[0]}; tar -xzf {params.GTEx_data[1]}"



# 1. convert annotation from gencode v26 to v36

rule download_annotation:
    output:
        "annotation/gencode.v{version}.annotation.gtf.gz"
    params:
        url = lambda wildcard: (
            f"https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human"
            f"/release_{wildcard.version}/gencode.v{wildcard.version}.annotation.gtf.gz"
        )
    log:
        "annotation/gencode.v{version}.annotation.gtf.gz.log"
    shell:
        "wget {params.url} -O {output[0]} -o {log}"


rule simplify_gene_annotation:
    input:
        "annotation/gencode.v{version}.annotation.gtf.gz"
    output:
        "annotation/gencode.v{version}.annotation.genes.tsv"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/get_gene_data.py"


rule annotation_diff:
    input:
        "annotation/gencode.v26.annotation.genes.tsv",
        "annotation/gencode.v36.annotation.genes.tsv"
    output:
        "annotation/annotation_diff.gencode_v26_v36.txt",
        "annotation/annotation_diff.gencode_v26_v36.id_mapping.txt"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        versions = [26, 36]
    script:
        "scripts/annotation_diff.py"


with open(config['GTEx_expression_file_list']) as f_in:
    expression_files = dict(line.rstrip('\n').split('\t') for line in f_in)


def get_GTEx_normalized_expression_file(wildcard):
    return expression_files.get(wildcard.tissue)


rule convert_annotation:
    input:
        get_GTEx_normalized_expression_file,
        "annotation/annotation_diff.gencode_v26_v36.id_mapping.txt"
    output:
        "expression/{tissue}/expression.normalized.tsv"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/convert_annotation.py"


rule all_annotation_converted_expression:
    input:
        expand(
            "expression/{tissue}/expression.normalized.tsv",
            tissue=config['GTEx_list'],
        )


# 2. adjust expression


with open(config['GTEx_covariates_data']) as f_in:
    covariates_files = dict(line.rstrip('\n').split('\t') for line in f_in)


def get_GTEx_covariates_file(wildcard):
    return covariates_files.get(wildcard.tissue)


rule adjust_expression:
    input:
        "expression/{tissue}/expression.normalized.tsv",
        get_GTEx_covariates_file,
        config['GTEx_summary_file']
    output:
        "expression/{tissue}/expression.normalized.adjusted.tsv"
    container:
        "docker://treeslab/r-edger:latest"
    script:
        "scripts/adjust_expression.R"


rule all_adjusted_expression:
    input:
        expand(
            "expression/{tissue}/expression.normalized.adjusted.tsv",
            tissue=config['GTEx_list'],
        )


# 3. split expression data by "gene_type"

rule get_expression_file_by_gene_type:
    input:
        "expression/{tissue}/expression.normalized.adjusted.tsv",
        "annotation/gencode.v36.annotation.genes.tsv"
    output:
        "expression/{tissue}/expression.normalized.adjusted.{gene_type}.tsv"
    wildcard_constraints:
        gene_type = r"lncRNA|protein_coding"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/filter_expression_file_by_gene_type.py"


rule convert_to_QTLtools_format:
    input:
        "expression/{tissue}/expression.normalized.adjusted.{gene_type}.tsv",
        "annotation/gencode.v36.annotation.genes.tsv"
    output:
        "expression/{tissue}/expression.normalized.adjusted.{gene_type}.sorted.bed"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/convert_to_QTLtools_format.py"


rule index_the_input_for_QTLtools:
    input:
        "expression/{tissue}/expression.normalized.adjusted.{gene_type}.sorted.bed"
    output:
        "expression/{tissue}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz",
        "expression/{tissue}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz.tbi"
    container:
        "docker://treeslab/toolbox:0.3.0"
    shell:
        "bgzip {input[0]} && tabix {output[0]}"


rule all_qtltools_expression:
    input:
        expand(
            [
                "expression/{tissue}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz",
                "expression/{tissue}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz.tbi",
            ],
            tissue=config['GTEx_list'],
            gene_type=['lncRNA', 'protein_coding'],
        )
