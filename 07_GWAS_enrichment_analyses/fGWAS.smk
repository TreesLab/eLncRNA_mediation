
import re


wildcard_constraints:
    sample_id = r"[^.]+",


configfile: 'config.yaml'



rule all:
    input:
        expand(
            [
                "fGWAS_output/fGWAS_output/TCGA.{gene_type}.{gwas_id}.fGWAS_results.params",
                "fGWAS_output/fGWAS_output/TCGA.{gene_type}.{gwas_id}.fGWAS_results.llk",
            ],
            gene_type=['lncRNA', 'protein_coding'],
            gwas_id=config['GWAS_list'],
        ),
        expand(
            [
                "fGWAS_output/fGWAS_output/GTEx.{gene_type}.{gwas_id}.fGWAS_results.params",
                "fGWAS_output/fGWAS_output/GTEx.{gene_type}.{gwas_id}.fGWAS_results.llk",
            ],
            gene_type=['lncRNA', 'protein_coding'],
            gwas_id=config['GWAS_list'],
        )


# TCGA


rule create_SNP_ID_mapping_TCGA:
    input:
        expand(
            "SNPs/{sample_id}/{sample_id}.maf.txt",
            sample_id=config['TCGA_sample_list']
        )
    output:
        "fGWAS_output/SNP_ID_mappings/TCGA.SNP_ID_mappings.txt"
    shell:
        "cat {input} | awk -F'\t' '{{print $2\"\\t\"$1}}' | sort | uniq > {output[0]}"


rule prepare_annotation_table_TCGA:
    input:
        gwas = "GWAS/{gwas_id}.ma",
        eQTLs = expand(
            "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt",
            sample_id=config['TCGA_sample_list'],
            gene_type='{gene_type}'
        ),
        SNP_ID_mappings = "fGWAS_output/SNP_ID_mappings/TCGA.SNP_ID_mappings.txt"
    output:
        "fGWAS_output/annotation_table/TCGA.{gene_type}.{gwas_id}.gwas_summary.txt"
    container:
        "docker://treeslab/toolbox:0.4.0"
    params:
        sample_list = config['TCGA_sample_list']
    script:
        "scripts/prepare_annotation_table.py"


rule run_fGWAS_analysis_TCGA:
    input:
        "fGWAS_output/annotation_table/TCGA.{gene_type}.{gwas_id}.gwas_summary.txt"
    output:
        "fGWAS_output/fGWAS_output/TCGA.{gene_type}.{gwas_id}.fGWAS_results.params",
        "fGWAS_output/fGWAS_output/TCGA.{gene_type}.{gwas_id}.fGWAS_results.llk"
    container:
        "docker://quay.io/biocontainers/fgwas:0.3.6--ha172671_9"
    params:
        annotation_cols = '+'.join(config['TCGA_sample_list']),
        output_prefix = lambda wildcards, output: re.sub(r'\.params$', '', output[0])
    shell:
        "fgwas -i {input[0]} -w {params.annotation_cols} -o {params.output_prefix}"



# GTEx


rule create_SNP_ID_mapping_GTEx:
    input:
        expand(
            "SNPs/{sample_id}/{sample_id}.maf.txt",
            sample_id=config['GTEx_sample_list']
        )
    output:
        "fGWAS_output/SNP_ID_mappings/GTEx.SNP_ID_mappings.txt"
    shell:
        "cat {input} | awk -F'\t' '{{print $2\"\\t\"$1}}' | sort | uniq > {output[0]}"


rule prepare_annotation_table_GTEx:
    input:
        gwas = "GWAS/{gwas_id}.ma",
        eQTLs = expand(
            "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt",
            sample_id=config['GTEx_sample_list'],
            gene_type='{gene_type}'
        ),
        SNP_ID_mappings = "fGWAS_output/SNP_ID_mappings/GTEx.SNP_ID_mappings.txt"
    output:
        "fGWAS_output/annotation_table/GTEx.{gene_type}.{gwas_id}.gwas_summary.txt"
    container:
        "docker://treeslab/toolbox:0.4.0"
    params:
        sample_list = config['GTEx_sample_list']
    script:
        "scripts/prepare_annotation_table.py"


rule run_fGWAS_analysis_GTEx:
    input:
        "fGWAS_output/annotation_table/GTEx.{gene_type}.{gwas_id}.gwas_summary.txt"
    output:
        "fGWAS_output/fGWAS_output/GTEx.{gene_type}.{gwas_id}.fGWAS_results.params",
        "fGWAS_output/fGWAS_output/GTEx.{gene_type}.{gwas_id}.fGWAS_results.llk"
    container:
        "docker://quay.io/biocontainers/fgwas:0.3.6--ha172671_9"
    params:
        annotation_cols = '+'.join(config['GTEx_sample_list']),
        output_prefix = lambda wildcards, output: re.sub(r'\.params$', '', output[0])
    shell:
        "fgwas -i {input[0]} -w {params.annotation_cols} -o {params.output_prefix}"

