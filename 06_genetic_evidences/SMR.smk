import re


wildcard_constraints:
    sample_id = r"[^.]+",


configfile: 'config.yaml'


rule all:
    input:
        expand(
            "SMR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.msmr",
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
            gwas_id=config['GWAS_list'],
        )



rule create_SNP_ID_mapping:
    input:
        "SNPs/{sample_id}/{sample_id}.maf.txt"
    output:
        "SMR_output/{sample_id}/{sample_id}.SNP_ID_mappings"
    shell:
        "cat {input[0]} | awk -F'\t' '{{print $2\"\\t\"$1}}' > {output[0]}"



# LD reference

rule convert_genotype_data_to_PLINK_format:
    input:
        "SNPs/{sample_id}/{sample_id}.vcf.gz"
    output:
        "SMR_output/{sample_id}/{sample_id}.tmp1.bed",
        "SMR_output/{sample_id}/{sample_id}.tmp1.bim",
        "SMR_output/{sample_id}/{sample_id}.tmp1.fam",
        "SMR_output/{sample_id}/{sample_id}.tmp1.dupvar"
    container:
        "docker://treeslab/toolbox:0.4.0"
    params:
        out_prefix = lambda wildcards, output: re.sub(r'\.bed', '', output[0])
    shell:
        "plink --vcf {input[0]} "
        "      --make-bed "
        "      --list-duplicate-vars suppress-first"
        "      --out {params.out_prefix} "
        "      --keep-allele-order "
        " > /dev/null"


rule remove_duplicate_vars:
    input:
        "SMR_output/{sample_id}/{sample_id}.tmp1.bed",
        "SMR_output/{sample_id}/{sample_id}.tmp1.bim",
        "SMR_output/{sample_id}/{sample_id}.tmp1.fam",
        "SMR_output/{sample_id}/{sample_id}.tmp1.dupvar"
    output:
        "SMR_output/{sample_id}/{sample_id}.tmp2.bed",
        "SMR_output/{sample_id}/{sample_id}.tmp2.bim",
        "SMR_output/{sample_id}/{sample_id}.tmp2.fam"
    container:
        "docker://treeslab/toolbox:0.4.0"
    params:
        in_prefix = lambda wildcards, input: re.sub(r'\.bed', '', input[0]),
        out_prefix = lambda wildcards, output: re.sub(r'\.bed', '', output[0])
    shell:
        "plink --bfile {params.in_prefix} "
        "      --exclude {input[3]} "
        "      --make-bed "
        "      --out {params.out_prefix} "
        "      --keep-allele-order "
        " > /dev/null"


rule update_SNP_IDs:
    input:
        "SMR_output/{sample_id}/{sample_id}.tmp2.bed",
        "SMR_output/{sample_id}/{sample_id}.tmp2.bim",
        "SMR_output/{sample_id}/{sample_id}.tmp2.fam",
        "SMR_output/{sample_id}/{sample_id}.SNP_ID_mappings"
    output:
        "SMR_output/{sample_id}/{sample_id}.bed",
        "SMR_output/{sample_id}/{sample_id}.bim",
        "SMR_output/{sample_id}/{sample_id}.fam"
    container:
        "docker://treeslab/toolbox:0.4.0"
    params:
        in_prefix = lambda wildcards, input: re.sub(r'\.bed', '', input[0]),
        out_prefix = lambda wildcards, output: re.sub(r'\.bed', '', output[0])
    shell:
        "plink --bfile {params.in_prefix} "
        "      --update-name {input[3]} "
        "      --make-bed "
        "      --out {params.out_prefix} "
        "      --keep-allele-order "
        " > /dev/null"


rule all_ld_reference_files:
    input:
        expand(
            [
                "SMR_output/{sample_id}/{sample_id}.bed",
                "SMR_output/{sample_id}/{sample_id}.bim",
                "SMR_output/{sample_id}/{sample_id}.fam",
            ],
            sample_id=config['sample_list'],
        )



# eQTLs

rule prepare_eQTL_data:
    input:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt",
        "SMR_output/{sample_id}/{sample_id}.SNP_ID_mappings"
    output:
        "SMR_output/{sample_id}/{sample_id}.{gene_type}.cisQTLs.qtltools_n_fmt.txt"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/SMR/prepare_eQTL_data.py"


rule create_MAF_patch_file:
    input:
        "SNPs/{sample_id}/{sample_id}.maf.txt"
    output:
        "SMR_output/{sample_id}/{sample_id}.maf.esi"
    shell:
        "cat {input[0]} "
        " | awk 'BEGIN{{FS=OFS=\"\\t\"}}{{split($1,a,\"_\"); chr=a[1]; sub(/^chr/, \"\", chr); print chr, $1, 0, a[2], a[4], a[3], $3}}' "
        " > {output[0]}"


rule convert_eQTL_data_to_BESD_format:
    input:
        "SMR_output/{sample_id}/{sample_id}.{gene_type}.cisQTLs.qtltools_n_fmt.txt",
        "SMR_output/{sample_id}/{sample_id}.maf.esi"
    output:
        "SMR_output/{sample_id}/{sample_id}.{gene_type}.cisQTLs.besd"
    log:
        "SMR_output/{sample_id}/{sample_id}.{gene_type}.cisQTLs.log"
    container:
        "docker://treeslab/mr_toolkit:latest"
    params:
        out_prefix = lambda wildcards, output: re.sub(r'\.besd', '', output[0])
    shell:
        "smr --eqtl-summary {input[0]} --qtltools-nominal-format --make-besd --out {params.out_prefix} > {log} 2>&1 && "
        "smr --beqtl-summary {params.out_prefix} --update-esi {input[1]} >> {log} 2>&1"


rule all_besd_files:
    input:
        expand(
            "SMR_output/{sample_id}/{sample_id}.{gene_type}.cisQTLs.besd",
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
        )



# SMR

rule run_SMR:
    input:
        LD_bed = "SMR_output/{sample_id}/{sample_id}.bed",
        LD_bim = "SMR_output/{sample_id}/{sample_id}.bim",
        LD_fam = "SMR_output/{sample_id}/{sample_id}.fam",
        eQTL = "SMR_output/{sample_id}/{sample_id}.{gene_type}.cisQTLs.besd", # eQTL
        gwas = "GWAS/{gwas_id}.ma"
    output:
        "SMR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.msmr"
    log:
        "SMR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.msmr.log"
    container:
        "docker://treeslab/mr_toolkit:latest"
    threads: 30
    params:
        LD_prefix = lambda wildcards, input: re.sub(r'\.bed$', '', input.LD_bed),
        eQTL_prefix = lambda wildcards, input: re.sub(r'\.besd', '', input.eQTL),
        out_prefix = lambda wildcards, output: re.sub(r'\.msmr', '', output[0])
    shell:
        "smr --smr-multi "
        "    --bfile {params.LD_prefix} "
        "    --gwas-summary {input.gwas} "
        "    --beqtl-summary {params.eQTL_prefix} "
        "    --diff-freq 0.9 "
        "    --diff-freq-prop 0.1 "
        "    --out {params.out_prefix} "
        "    --thread-num {threads}"
        " > {log}"


rule all_SMR_results:
    input:
        expand(
            "SMR_output/{sample_id}/{sample_id}.{gene_type}.{gwas_id}.msmr",
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
            gwas_id=config['GWAS_list'],
        )
