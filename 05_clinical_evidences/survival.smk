import csv
from itertools import groupby
from operator import itemgetter


wildcard_constraints:
    sample_id = r"[^.]+",
    chr_ = r'[0-9]+'


configfile: 'config.yaml'


rule all:
    input:
        expand(
            [
                "summary/{cancer_type}/{cancer_type}.{gene_type}.log_rank_test_with_covariates.txt",
                "summary/{cancer_type}/{cancer_type}.{gene_type}.Hazard_ratio_with_covariates.txt",
            ],
            cancer_type=config['TCGA_list'],
            gene_type=['lncRNA', 'protein_coding'],
        )


with open(config['TCGA_star_gene_count_file_list']) as file_list:
    reader = csv.reader(file_list, delimiter='\t')

    expression_file_list = {}

    for cancer_type, gp in groupby(reader, key=itemgetter(0)):
        _, case_IDs, _, _, _, file_paths = zip(*gp)

        expression_file_list[cancer_type] = [list(case_IDs), list(file_paths)]


rule get_survival_data:
    input:
        config['TCGA_clinical_data'],
    output:
        "expression/{cancer_type}/{cancer_type}.survival_data.txt"
    container:
        "docker://treeslab/toolbox:0.4.0"
    params:
        case_IDs = lambda wildcards: expression_file_list[wildcards.cancer_type][0]
    script:
        "scripts/get_survival_data.py"


rule all_survival_data:
    input:
        expand(
            "expression/{cancer_type}/{cancer_type}.survival_data.txt",
            cancer_type=config['TCGA_list'],
        )



rule calc_log_rank_test_with_covariates:
    input:
        expression_data = "expression/{cancer_type}/expression.read_count.filtered.normalized.txt",
        clinical_data = "expression/{cancer_type}/{cancer_type}.clinical_data.txt",
        survival_data = "expression/{cancer_type}/{cancer_type}.survival_data.txt",
    output:
        "summary/{cancer_type}/{cancer_type}.{gene_type}.log_rank_test_with_covariates.txt"
    log:
        "summary/{cancer_type}/{cancer_type}.{gene_type}.log_rank_test_with_covariates.txt.log"
    container:
        "docker://treeslab/r-survival:latest"
    script:
        "scripts/calc_log_rank_test_with_covariates.R"


rule all_log_rank_test_results:
    input:
        expand(
            "summary/{cancer_type}/{cancer_type}.{gene_type}.log_rank_test_with_covariates.txt",
            cancer_type=config['TCGA_list'],
            gene_type=['lncRNA', 'protein_coding'],
        )




rule calc_Hazard_ratio_with_covariates:
    input:
        expression_data = "expression/{cancer_type}/expression.read_count.filtered.normalized.txt",
        clinical_data = "expression/{cancer_type}/{cancer_type}.clinical_data.txt",
        survival_data = "expression/{cancer_type}/{cancer_type}.survival_data.txt",
    output:
        "summary/{cancer_type}/{cancer_type}.{gene_type}.Hazard_ratio_with_covariates.txt"
    log:
        "summary/{cancer_type}/{cancer_type}.{gene_type}.Hazard_ratio_with_covariates.txt.log"
    container:
        "docker://treeslab/r-survival:latest"
    script:
        "scripts/calc_Hazard_ratio_with_covariates.R"


rule all_hazard_ratio_results:
    input:
        expand(
            "summary/{cancer_type}/{cancer_type}.{gene_type}.Hazard_ratio_with_covariates.txt",
            cancer_type=config['TCGA_list'],
            gene_type=['lncRNA', 'protein_coding'],
        )



