

wildcard_constraints:
    sample_id = r"[^.]+",


configfile: 'config.yaml'


rule all:
    input:
        expand(
            "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.filtered.mr_results.filtered.FDR.filtered.txt",
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
            gwas_id=config['GWAS_list'],
        )



# Get top indepent QTL

rule get_permute_cis_QTL:
    input:
        vcf = "SNPs/{sample_id}/{sample_id}.vcf.gz",
        bed = "expression/{sample_id}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz"
    output:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.cisQTL_permute.txt"
    log:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.cisQTL_permute.txt.log"
    container:
        "docker://naotokubota/qtltools:1.3.1"
    params:
        permute_N = 1000
    shell:
        "QTLtools cis --vcf {input.vcf} --bed {input.bed} --permute {params.permute_N} --out {output[0]} --log {log} > /dev/null 2>&1"


rule get_FDR_threshold:
    input:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.cisQTL_permute.txt"
    output:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.cisQTL_permute.thresholds.txt"
    log:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.cisQTL_permute.thresholds.txt.log"
    container:
        "docker://naotokubota/qtltools:1.3.1"
    params:
        output_prefix = lambda wildcards, input: input[0].rstrip('.txt')
    shell:
        "qtltools_runFDR_cis.R {input[0]} 0.05 {params.output_prefix} > {log} 2>&1"


rule get_conditional_cis_QTL:
    input:
        vcf = "SNPs/{sample_id}/{sample_id}.vcf.gz",
        bed = "expression/{sample_id}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz",
        threshold = "MR_output/{sample_id}/{sample_id}.{gene_type}.cisQTL_permute.thresholds.txt"
    output:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.cisQTL_conditional.txt"
    log:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.cisQTL_conditional.txt.log"
    container:
        "docker://naotokubota/qtltools:1.3.1"
    shell:
        "QTLtools cis"
        "  --vcf {input.vcf}"
        "  --bed {input.bed}"
        "  --mapping {input.threshold}"
        "  --out {output[0]}"
        "  --std-err"
        "  --log {log} > /dev/null 2>&1"


rule get_cis_conditional_top_variants:
    input:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.cisQTL_conditional.txt"
    output:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.cisQTL_conditional.top_variants.txt"
    shell:
        "cat {input[0]} | awk '$23==1' > {output[0]}"


rule all_cis_conditional_top_variants:
    input:
        expand(
            "MR_output/{sample_id}/{sample_id}.{gene_type}.cisQTL_conditional.top_variants.txt",
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
        )




# MR analysis

rule prepare_exposure_data:
    input:
        indep_QTLs = "MR_output/{sample_id}/{sample_id}.{gene_type}.cisQTL_conditional.top_variants.txt",
        SNP_info = "SNPs/{sample_id}/{sample_id}.maf.txt"
    output:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.exposure.txt"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/MR/prepare_exposure_data.py"


rule prepare_outcome_data:
    input:
        "GWAS/{gwas_id}.ma"
    output:
        "MR_output/gwas/{gwas_id}.outcome.txt.gz"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/MR/prepare_outcome_data.py"


rule harmonise_data:
    input:
        exposure = "MR_output/{sample_id}/{sample_id}.{gene_type}.exposure.txt",
        outcome = "MR_output/gwas/{gwas_id}.outcome.txt.gz"
    output:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.txt"
    log:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.txt.log"
    container:
        "docker://treeslab/mr_toolkit:latest"
    params:
        action = 1
    script:
        "scripts/MR/harmonize_data.R"


rule steiger_filtering:
    input:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.txt"
    output:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.filtered.txt"
    log:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.filtered.txt.log"
    container:
        "docker://treeslab/mr_toolkit:latest"
    script:
        "scripts/MR/steiger_filtering.R"


rule do_the_mr_analysis:
    input:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.filtered.txt"
    output:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.filtered.mr_results.txt"
    log:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.filtered.mr_results.txt.log"
    container:
        "docker://treeslab/mr_toolkit:latest"
    script:
        "scripts/MR/do_the_mr_analysis.R"


rule filter_mr_results:
    input:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.filtered.mr_results.txt"
    output:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.filtered.mr_results.filtered.txt"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/MR/filter_mr_results.py"


rule FDR_corrections:
    input:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.filtered.mr_results.filtered.txt"
    output:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.filtered.mr_results.filtered.FDR.txt"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/MR/FDR_corrections.py"


rule filter_FDR_corrected_mr_results:
    input:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.filtered.mr_results.filtered.FDR.txt"
    output:
        "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.filtered.mr_results.filtered.FDR.filtered.txt"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/MR/filter_FDR_corrected_mr_results.py"


rule all_filtered_FDR_corrected_mr_results:
    input:
        expand(
            "MR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.harmonized_data.filtered.mr_results.filtered.FDR.filtered.txt",
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
            gwas_id=config['GWAS_list'],
        )
