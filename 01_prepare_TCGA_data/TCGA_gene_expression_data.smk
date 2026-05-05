import csv
from itertools import groupby
from operator import itemgetter


configfile: "config.yaml"


wildcard_constraints:
    cancer_type = r"[^.]+",
    gene_type = r"[^.]+"


rule all:
    input:
        expand(
            [
                "expression/{cancer_type}/expression.read_count.filtered.normalized.txt",
                "expression/{cancer_type}/{cancer_type}.clinical_data.txt",
            ],
            cancer_type=config['TCGA_list'],
        ),
        expand(
            [
                "expression/{cancer_type}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz",
                "expression/{cancer_type}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz.tbi",
            ],
            cancer_type=config['TCGA_list'],
            gene_type=['lncRNA', 'protein_coding'],
        ),
        "annotation/gencode.v36.annotation.genes.tsv"


with open(config['TCGA_star_gene_count_file_list']) as file_list:
    reader = csv.reader(file_list, delimiter='\t')

    expression_file_list = {}

    for cancer_type, gp in groupby(reader, key=itemgetter(0)):
        _, case_IDs, _, _, _, file_paths = zip(*gp)

        expression_file_list[cancer_type] = [list(case_IDs), list(file_paths)]


def get_expression_file_list(wildcards):
    return expression_file_list[wildcards.cancer_type][1]


rule collect_expression_data:
    input:
        get_expression_file_list
    output:
        "expression/{cancer_type}/expression.read_count.txt",
        "expression/{cancer_type}/expression.tpm.txt"
    params:
        case_IDs = lambda wildcards: expression_file_list[wildcards.cancer_type][0]
    script:
        "scripts/collect_expression_data.py"


rule filter_expression_data:
    input:
        read_count_file = "expression/{cancer_type}/expression.read_count.txt",
        tpm_file = "expression/{cancer_type}/expression.tpm.txt"
    output:
        filtered_read_count = "expression/{cancer_type}/expression.read_count.filtered.txt",
        filtered_tpm = "expression/{cancer_type}/expression.tpm.filtered.txt"
    script:
        "scripts/filter_expression_data.py"


rule TMM_inverse_normalization:
    input:
        "expression/{cancer_type}/expression.read_count.filtered.txt"
    output:
        "expression/{cancer_type}/expression.read_count.filtered.normalized.txt"
    log:
        "expression/{cancer_type}/expression.read_count.filtered.normalized.txt.log"
    container:
        "docker://treeslab/r-edger:latest"
    script:
        "scripts/TMM_inverse_normalization.R"


rule all_normalized_expression_data:
    input:
        expand(
            "expression/{cancer_type}/expression.read_count.filtered.normalized.txt",
            cancer_type=config['TCGA_list'],
        )


# get hidden factors (peer)

rule prepare_input_for_peer:
    input:
        "expression/{cancer_type}/expression.read_count.filtered.normalized.txt"
    output:
        "expression/{cancer_type}/expression.read_count.filtered.normalized.for_peer.csv",
        "expression/{cancer_type}/expression.read_count.filtered.normalized.for_peer.tsv"
    log:
        "expression/{cancer_type}/expression.read_count.filtered.normalized.for_peer.log"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/prepare_input_for_peer.py"


rule run_peer:
    input:
        "expression/{cancer_type}/expression.read_count.filtered.normalized.for_peer.csv"
    output:
        directory("expression/{cancer_type}/peers/"),
        "expression/{cancer_type}/peers/X.csv"
    log:
        "expression/{cancer_type}/peers.log"
    container:
        "docker://quay.io/biocontainers/peer:1.3--h503566f_1"
    params:
        N = 60
    shell:
        "peertool -f {input[0]} -n {params.N} -o {output[0]} --has_rownames --has_header 2>&1 > {log}"


rule get_hidden_factors:
    input:
        "expression/{cancer_type}/peers/",
        "expression/{cancer_type}/peers/X.csv",
        "expression/{cancer_type}/expression.read_count.filtered.normalized.for_peer.tsv"
    output:
        "expression/{cancer_type}/peers/X.tsv"
    log:
        "expression/{cancer_type}/peers/X.tsv.log"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/get_hidden_factors.py"


rule all_hidden_factors:
    input:
        expand(
            "expression/{cancer_type}/peers/X.tsv",
            cancer_type=config['TCGA_list'],
        )


rule get_clinical_data:
    input:
        config['TCGA_clinical_data'],
    output:
        "expression/{cancer_type}/{cancer_type}.clinical_data.txt"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        case_IDs = lambda wildcards: expression_file_list[wildcards.cancer_type][0]
    script:
        "scripts/get_clinical_data.py"


rule adjust_expression:
    input:
        expression = "expression/{cancer_type}/expression.read_count.filtered.normalized.for_peer.tsv",
        peers = "expression/{cancer_type}/peers/X.tsv",
        PCs = "impute2_results/{cancer_type}/{cancer_type}_hg38_update_pos_chr_HWE_PC5.loadings.tsv",
        clinical = "expression/{cancer_type}/{cancer_type}.clinical_data.txt"
    output:
        "expression/{cancer_type}/expression.read_count.filtered.normalized.adjusted.tsv"
    log:
        "expression/{cancer_type}/expression.read_count.filtered.normalized.adjusted.tsv.log"
    container:
        "docker://treeslab/r-edger:latest"
    script:
        "scripts/adjust_expression.R"


rule all_adjusted_expression:
    input:
        expand(
            "expression/{cancer_type}/expression.read_count.filtered.normalized.adjusted.tsv",
            cancer_type=config['TCGA_list'],
        )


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


rule get_expression_file_by_gene_type:
    input:
        "expression/{cancer_type}/expression.read_count.filtered.normalized.adjusted.tsv",
        "annotation/gencode.v36.annotation.genes.tsv"
    output:
        "expression/{cancer_type}/expression.normalized.adjusted.{gene_type}.tsv"
    wildcard_constraints:
        gene_type = r"lncRNA|protein_coding"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/filter_expression_file_by_gene_type.py"


rule convert_to_QTLtools_format:
    input:
        "expression/{cancer_type}/expression.normalized.adjusted.{gene_type}.tsv",
        "annotation/gencode.v36.annotation.genes.tsv"
    output:
        "expression/{cancer_type}/expression.normalized.adjusted.{gene_type}.sorted.bed"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/convert_to_QTLtools_format.py"


rule index_the_input_for_QTLtools:
    input:
        "expression/{cancer_type}/expression.normalized.adjusted.{gene_type}.sorted.bed"
    output:
        "expression/{cancer_type}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz",
        "expression/{cancer_type}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz.tbi"
    container:
        "docker://treeslab/toolbox:0.3.0"
    shell:
        "bgzip {input[0]} && tabix {output[0]}"


rule all_qtltools_expression:
    input:
        expand(
            [
                "expression/{cancer_type}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz",
                "expression/{cancer_type}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz.tbi",
            ],
            cancer_type=config['TCGA_list'],
            gene_type=['lncRNA', 'protein_coding'],
        )
