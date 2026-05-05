
wildcard_constraints:
    sample_id = r"[^.]+",


configfile: 'config.yaml'


rule all:
    input:
        expand(
            [
                "coloc_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.coloc_abf.summary.txt",
                "coloc_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.coloc_abf.snp_posterior.txt",
            ],
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
            gwas_id=config['GWAS_list'],
        )



rule prepare_eQTL_summary_file:
    input:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt", # gene_id, rsID, beta, se
        "SNPs/{sample_id}/{sample_id}.maf.txt", # SNP_id, rsID, maf, N
    output:
        "coloc_output/{sample_id}/{sample_id}.{gene_type}.summary.txt", # gene_id, SNP_id, SNP_pos, beta, se, maf, N
        "coloc_output/{sample_id}/{sample_id}.{gene_type}.genes.txt"
    log:
        "coloc_output/{sample_id}/{sample_id}.{gene_type}.summary.txt.log"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/coloc/prepare_eQTL_summary_file.py"


rule get_gene_TSS_windows:
    input:
        "coloc_output/{sample_id}/{sample_id}.{gene_type}.genes.txt",
        "annotation/gencode.v36.annotation.genes.tsv",
    output:
        "coloc_output/{sample_id}/{sample_id}.{gene_type}.genes.windows.bed"
    log:
        "coloc_output/{sample_id}/{sample_id}.{gene_type}.genes.windows.bed.log"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/coloc/get_gene_TSS_windows.py"


rule all_gene_tss_windows:
    input:
        expand(
            "coloc_output/{sample_id}/{sample_id}.{gene_type}.genes.windows.bed",
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
        )


rule convert_GWAS_file_to_BED4_format:
    input:
        "GWAS/{gwas_id}.ma"
    output:
        "GWAS/{gwas_id}.ma.bed"
    shell:
        "cat {input[0]} | cut -f '1,4-' | sed '1d' "
        " | awk -F'_' '{{print $1\"\\t\"$2-1\"\\t\"$2\"\\t\"$0}}' "
        "> {output[0]}"


rule intersect_windows_and_GWAS:
    input:
        "coloc_output/{sample_id}/{sample_id}.{gene_type}.genes.windows.bed",
        "GWAS/{gwas_id}.ma.bed"
    output:
        "coloc_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.intersect_results.txt"
    container:
        "docker://treeslab/toolbox:0.4.0"
    shell:
        "bedtools intersect -wa -wb -a {input[0]} -b {input[1]} > {output[0]}"


rule get_GWAS_SNPs_in_genes:
    input:
        "coloc_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.intersect_results.txt"
    output:
        "coloc_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.summary.txt"
    log:
        "coloc_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.summary.txt.log"
    shell:
        "cat {input[0]} | cut -f '4,7-' "
        " | awk 'BEGIN{{FS=OFS=\"\\t\"; print \"gene_id\\tSNP_id\\tSNP_pos\\tmaf\\tbeta\\tse\\tp\\tN\"}}"
        "             {{print $1, $3, $2, $4, $5, $6, $7, $8}}' "
        "> {output[0]}"


rule do_the_coloc_analysis:
    input:
        eqtl = "coloc_output/{sample_id}/{sample_id}.{gene_type}.summary.txt",
        gwas = "coloc_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.summary.txt"
    output:
        summary = "coloc_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.coloc_abf.summary.txt",
        snp_posterior = "coloc_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.coloc_abf.snp_posterior.txt"
    log:
        "coloc_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.coloc_abf.log"
    container:
        "docker://treeslab/r-coloc:5.2.3"
    params:
        eqtl_type = "quant",
        gwas_type = "cc",
        min_overlap_snps = 1,
    script:
        "scripts/coloc/do_the_coloc_analysis.R"


rule all_coloc_results:
    input:
        expand(
            "coloc_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.coloc_abf.summary.txt",
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
            gwas_id=config['GWAS_list'],
        ),
        expand(
            "coloc_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.coloc_abf.snp_posterior.txt",
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
            gwas_id=config['GWAS_list'],
        )











