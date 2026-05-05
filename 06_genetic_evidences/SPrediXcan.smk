

wildcard_constraints:
    sample_id = r"[^.]+",
    chr_ = r'[0-9]+'


configfile: 'config.yaml'


rule all:
    input:
        expand(
            "SPrediXcan_output/SPrediXcan_1st/{sample_id}/{sample_id}.{gwas_id}.{gene_type}.BH_adjusted.filtered.csv",
            sample_id=config['sample_list'],
            gwas_id=config['GWAS_list'],
            gene_type=['lncRNA', 'protein_coding'],
        )



# SPrediXcan

rule run_SPrediXcan:
    input:
        model_db = "PredictDB/dbs/{sample_id}.{gene_type}.models.filtered_signif.db",
        gwas_file = "GWAS/{gwas_id}.ma",
        covariance = "PredictDB/models/covariances/{sample_id}.{gene_type}.covariances.txt"
    output:
        "SPrediXcan_output/SPrediXcan_1st/{sample_id}/{sample_id}.{gwas_id}.{gene_type}.csv"
    log:
        "SPrediXcan_output/SPrediXcan_1st/{sample_id}/{sample_id}.{gwas_id}.{gene_type}.csv.log"
    container:
        "docker://treeslab/metaxcan:latest"
    params:
        snp = "SNP",
        A1 = "A1",
        A2 = "A2",
        freq = "freq",
        beta = "BETA",
        se = "SE",
        pvalue = "P"
    shell:
        "SPrediXcan.py "
        "  --model_db_path {input.model_db}"
        "  --covariance {input.covariance}"
        "  --gwas_file {input.gwas_file}"
        "  --separator '\\t'"
        "  --keep_non_rsid"
        "  --snp_column {params.snp}"
        "  --effect_allele_column {params.A1}"
        "  --non_effect_allele_column {params.A2}"
        "  --freq_column {params.freq}"
        "  --beta_column {params.beta}"
        "  --se_column {params.se}"
        "  --pvalue_column {params.pvalue}"
        "  --output_file {output[0]}"
        "  --additional_output"
        # "  --verbosity 1"
        " 2> {log}"


rule adjust_p_values:
    input:
        "SPrediXcan_output/SPrediXcan_1st/{sample_id}/{sample_id}.{gwas_id}.{gene_type}.csv"
    output:
        "SPrediXcan_output/SPrediXcan_1st/{sample_id}/{sample_id}.{gwas_id}.{gene_type}.BH_adjusted.csv"
    container:
        "docker://treeslab/metaxcan:latest"
    script:
        "scripts/SPrediXcan/adjust_p_values.py"


rule filter_passed_results:
    input:
        "SPrediXcan_output/SPrediXcan_1st/{sample_id}/{sample_id}.{gwas_id}.{gene_type}.BH_adjusted.csv"
    output:
        "SPrediXcan_output/SPrediXcan_1st/{sample_id}/{sample_id}.{gwas_id}.{gene_type}.BH_adjusted.filtered.csv"
    container:
        "docker://treeslab/metaxcan:latest"
    script:
        "scripts/SPrediXcan/filter_passed_results.py"


rule all_filtered_SPrediXcan_results:
    input:
        expand(
            "SPrediXcan_output/SPrediXcan_1st/{sample_id}/{sample_id}.{gwas_id}.{gene_type}.BH_adjusted.filtered.csv",
            sample_id=config['sample_list'],
            gwas_id=config['GWAS_list'],
            gene_type=['lncRNA', 'protein_coding'],
        )
