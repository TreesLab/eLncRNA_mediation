
wildcard_constraints:
    sample_id = r"[^.]+",
    gene_type = r"[^.]+",
    gene_type_1 = r"[^.]+",
    gene_type_2 = r"[^.]+"


configfile: 'config.yaml'


rule all:
    input:
        expand(
            [
                "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt",
                "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTLs.vcf",
            ],
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
        ),
        expand(
            "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.passed.txt",
            sample_id=config['sample_list'],
            gene_type_1='lncRNA',
            gene_type_2='protein_coding',
        ),
        expand(
            "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.passed.txt",
            sample_id=config['sample_list'],
            gene_type_1='protein_coding',
            gene_type_2='lncRNA',
        )


# SNPs/{sample_id}.vcf.gz = 
#   (TCGA) "impute2_results/{sample_id}/{sample_id}_hg38_update_pos_chr_HWE.fix_ref_alt.maf.vcf.gz"
#   (GTEx) "SNPs/{sample_id}/GTEx_v8.{sample_id}.filtered.HWE.fix_ref_alt.maf.vcf.gz"


# cis --nominal

rule predict_nominal_cis_QTLs:
    input:
        vcf = "SNPs/{sample_id}.vcf.gz",
        bed = "expression/{sample_id}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz",
    output:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.txt"
    log:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.txt.log"
    container:
        "docker://naotokubota/qtltools:1.3.1"
    shell:
        "QTLtools cis --vcf {input.vcf} --bed {input.bed} --nominal 1 --std-err --out {output[0]} --log {log} 2>&1 > /dev/null"


# cis --permute

rule run_cis_permute:
    input:
        vcf = "SNPs/{sample_id}.vcf.gz",
        bed = "expression/{sample_id}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz",
    output:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_permute.txt"
    log:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_permute.txt.log"
    container:
        "docker://naotokubota/qtltools:1.3.1"
    params:
        permute_N = 1000
    shell:
        "QTLtools cis --vcf {input.vcf} --bed {input.bed} --permute {params.permute_N} --out {output[0]} --log {log} 2>&1 > /dev/null"


rule get_FDR_threshold:
    input:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_permute.txt"
    output:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_permute.thresholds.txt"
    log:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_permute.thresholds.txt.log"
    container:
        "docker://naotokubota/qtltools:1.3.1"
    params:
        output_prefix = lambda wildcards, input: input[0].rstrip('.txt')
    shell:
        "qtltools_runFDR_cis.R {input[0]} 0.05 {params.output_prefix} 2>&1 > {log}"


# filter nominal cisQTL by permute threshold

rule filter_nominal_cis_QTLs:
    input:
        cisQTL = "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.txt",
        threshold = "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_permute.thresholds.txt"
    output:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt"
    log:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt.log"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/filter_nominal_cis_QTLs.py"


rule all_filtered_nominal_cis_QTLs:
    input:
        expand(
            "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt",
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding']
        )


rule add_custom_snp_id_to_cis_QTLs:
    input:
        cisQTL = "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt",
        SNP_info = "SNPs/{sample_id}/{sample_id}.maf.txt"
    output:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.with_custom_snp_id.tsv"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/add_custom_snp_id_to_cis_qtls.py"


rule all_filtered_nominal_cis_QTLs_with_custom_snp_id:
    input:
        expand(
            "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.with_custom_snp_id.tsv",
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding']
        )


# shrink VCF SNPs to QTLs

rule get_QTL_IDs:
    input:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt"
    output:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.SNPs.txt"
    shell:
        "cat {input[0]} | cut -d ' ' -f '8' | sort | uniq > {output[0]}"


rule shrink_SNPs_to_QTLs:
    input:
        vcf = "SNPs/{sample_id}.vcf.gz",
        SNPs = "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.SNPs.txt"
    output:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTLs.vcf"
    container:
        "docker://treeslab/toolbox:0.3.0"
    shell:
        "bcftools view {input[0]} -i ID=@{input[1]} -o {output[0]}"


rule all_cis_qtl_vcfs:
    input:
        expand(
            "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTLs.vcf",
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
        )


# trans --nominal

rule predict_nominal_trans_QTLs:
    input:
        vcf = "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_1}.cisQTLs.vcf",
        bed = "expression/{sample_id}/expression.normalized.adjusted.{gene_type_2}.sorted.bed.gz",
    output:
        "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.best.txt.gz",
        "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.txt.gz"
    log:
        "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.log"
    container:
        "docker://naotokubota/qtltools:1.3.1"
    params:
        output_prefix = lambda wildcards, output: output[0][:-12]
    shell:
        "QTLtools trans"
        " --vcf {input.vcf}"
        " --bed {input.bed}"
        " --nominal"
        " --threshold 0.05"
        " --window 1"
        " --out {params.output_prefix} --log {log} 2>&1 > /dev/null"


rule sort_trans_nominal_hits_by_pvalue:
    input:
        "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.txt.gz"
    output:
        "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.txt.gz",
        "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.p_values.txt"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/sort_trans_nominal_hits_by_pvalue.py"


rule run_trans_permute:
    input:
        vcf = "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_1}.cisQTLs.vcf",
        bed = "expression/{sample_id}/expression.normalized.adjusted.{gene_type_2}.sorted.bed.gz",
    output:
        "eQTLs/{sample_id}/{gene_type_1}/trans_permute/{sample_id}.{gene_type_2}.trans_permute.{seed}.best.txt.gz",
        "eQTLs/{sample_id}/{gene_type_1}/trans_permute/{sample_id}.{gene_type_2}.trans_permute.{seed}.hits.txt.gz"
    log:
        "eQTLs/{sample_id}/{gene_type_1}/trans_permute/{sample_id}.{gene_type_2}.trans_permute.{seed}.log"
    container:
        "docker://naotokubota/qtltools:1.3.1"
    params:
        output_prefix = lambda wildcards, output: output[0][:-12]
    shell:
        "QTLtools trans"
        " --vcf {input.vcf}"
        " --bed {input.bed}"
        " --permute"
        " --threshold 0.05"
        " --window 1"
        " --seed {wildcards.seed}"
        " --out {params.output_prefix} --log {log} 2>&1 > /dev/null"


rule get_trans_permute_pvalues:
    input:
        "eQTLs/{sample_id}/{gene_type_1}/trans_permute/{sample_id}.{gene_type_2}.trans_permute.{seed}.hits.txt.gz"
    output:
        temp("eQTLs/{sample_id}/{gene_type_1}/trans_permute/{sample_id}.{gene_type_2}.trans_permute.{seed}.p_values.txt")
    log:
        "eQTLs/{sample_id}/{gene_type_1}/trans_permute/{sample_id}.{gene_type_2}.trans_permute.{seed}.p_values.txt.log"
    shell:
        "zcat {input[0]} | cut -d ' ' -f '7' > {output[0]}"


rule get_FDR_for_trans_nominal_hits:
    input:
        "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.p_values.txt",
        "eQTLs/{sample_id}/{gene_type_1}/trans_permute/{sample_id}.{gene_type_2}.trans_permute.{seed}.p_values.txt"
    output:
        temp("eQTLs/{sample_id}/{gene_type_1}/trans_permute_FDR/{sample_id}.{gene_type_2}.trans_nominal_FDR.{seed}.txt")
    log:
        "eQTLs/{sample_id}/{gene_type_1}/trans_permute_FDR/{sample_id}.{gene_type_2}.trans_nominal_FDR.{seed}.txt.log"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/get_FDR_for_trans_nominal_hits.py"


num_iter = config['num_iter_trans_permute']

rule summarize_all_FDRs_of_trans_nominal:
    input:
        expand(
            "eQTLs/{sample_id}/{gene_type_1}/trans_permute_FDR/{sample_id}.{gene_type_2}.trans_nominal_FDR.{seed}.txt",
            sample_id='{sample_id}',
            gene_type_1='{gene_type_1}',
            gene_type_2='{gene_type_2}',
            seed=list(range(1, num_iter + 1))
        )
    output:
        "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.p_values.FDR_summary.txt",
        "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.p_values.FDRs.txt"
    log:
        "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.p_values.FDR_summary.txt.log"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/summarize_all_FDRs_of_trans_nominal.py"


rule get_passed_trans_QTLs:
    input:
        "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.txt.gz",
        "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.p_values.FDR_summary.txt",
    output:
        "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.passed.txt",
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/get_passed_trans_QTLs.py"


rule all_passed_trans_QTLs:
    input:
        expand(
            "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.passed.txt",
            sample_id=config['sample_list'],
            gene_type_1='lncRNA',
            gene_type_2='protein_coding',
        ),
        expand(
            "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.passed.txt",
            sample_id=config['sample_list'],
            gene_type_1='protein_coding',
            gene_type_2='lncRNA',
        ),


rule add_custom_snp_id_to_trans_QTLs:
    input:
        transQTL = "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.passed.txt",
        SNP_info = "SNPs/{sample_id}/{sample_id}.maf.txt"
    output:
        "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.passed.with_custom_snp_id.tsv"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/add_custom_snp_id_to_trans_qtls.py"


rule all_passed_trans_QTLs_with_custom_snp_id:
    input:
        expand(
            "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.passed.with_custom_snp_id.tsv",
            sample_id=config['sample_list'],
            gene_type_1='lncRNA',
            gene_type_2='protein_coding',
        ),
        expand(
            "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.passed.with_custom_snp_id.tsv",
            sample_id=config['sample_list'],
            gene_type_1='protein_coding',
            gene_type_2='lncRNA',
        ),
