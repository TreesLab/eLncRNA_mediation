
import re


wildcard_constraints:
    tissue = r"[^.]+"


configfile: "config.yaml"


rule all:
    input:
        expand(
            [
                "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.fix_ref_alt.maf.vcf.gz",
                "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.fix_ref_alt.maf.txt",
            ],
            tissue=config['GTEx_list'],
        )


# 0. download GTEx SNV file

# GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.vcf.gz (protected)



rule get_subject_IDs:
    input:
        config['GTEx_summary_file']
    output:
        "sample_IDs/{tissue}.sample_IDs"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/get_subject_IDs.py"


rule retain_SNPs_in_VCF:
    input:
        config['GTEx_SNV_file']
    output:
        "SNPs/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.SNPs.vcf.gz"
    container:
        "docker://treeslab/toolbox:0.3.0"
    threads: 30
    shell:
        "bcftools view -v snps {input[0]} | bcftools annotate -x FORMAT,INFO | bcftools view -O z -o {output[0]} --threads {threads}"


rule split_VCF_by_tissues:
    input:
        "SNPs/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.SNPs.vcf.gz",
        "sample_IDs/{tissue}.sample_IDs"
    output:
        # protected("SNPs/{tissue}/GTEx_v8.{tissue}.vcf.gz")
        "SNPs/{tissue}/GTEx_v8.{tissue}.vcf.gz"
    container:
        "docker://treeslab/toolbox:0.3.0"
    threads: 30
    shell:
        "bcftools view -S {input[1]} {input[0]} | bcftools view -O z -o {output[0]} --threads {threads}"


rule all_split_vcfs:
    input:
        expand(
            "SNPs/{tissue}/GTEx_v8.{tissue}.vcf.gz",
            tissue=config['GTEx_list'],
        )


rule filter_SNPs_by_MAF:
    input:
        "SNPs/{tissue}/GTEx_v8.{tissue}.vcf.gz"
    output:
        "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.vcf.gz"
    container:
        "docker://treeslab/toolbox:0.3.0"
    threads: 30
    shell:
        "bcftools view --min-af 0.05:minor {input[0]} | bcftools view -O z -o {output[0]} --threads {threads}"


rule filter_SNPs_by_HWE_and_missing_genotype_rate:
    input:
        "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.vcf.gz"
    output:
        "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.bed",
        "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.vcf.gz",
        "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.vcf.gz.tbi"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        output_prefix = lambda wildcards, output: re.sub(r'\.bed$', '', output[0])
    shell:
        "plink --vcf {input[0]} "
        "      --hwe 0.000001 "
        "      --geno 0.05 "
        "      --make-bed "
        "      --recode vcf-fid bgz "
        "      --output-chr chrM "
        "      --out {params.output_prefix} "
        "      --silent; "
        "tabix {output[1]}"


rule all_hwe_filtered_vcfs:
    input:
        expand(
            [
                "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.vcf.gz",
                "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.vcf.gz.tbi",
            ],
            tissue=config['GTEx_list'],
        )


# fix ref & alt

rule fix_REF_ALT_for_SNPs_vcf_files:
    input:
        "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.vcf.gz"
    output:
        "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.fix_ref_alt.vcf.gz"
    log:
        "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.fix_ref_alt.vcf.gz.log"
    container:
        "docker://treeslab/toolbox:0.3.0"
    params:
        genome = config['genome']
    shell:
        # "bcftools norm -c ws -f {params.genome} {input[0]} -o {output[0]} -O z"
        "bcftools +fixref {input[0]} -Oz -o {output[0]} -- -f {params.genome} -m flip-all 2> {log}"


rule all_ref_alt_fixed_vcfs:
    input:
        expand(
            "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.fix_ref_alt.vcf.gz",
            tissue=config['GTEx_list'],
        )


rule calc_MAF:
    input:
        "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.fix_ref_alt.vcf.gz"
    output:
        "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.fix_ref_alt.maf.vcf.gz"
    container:
        "docker://treeslab/toolbox:0.3.0"
    shell:
        "bcftools +fill-tags {input[0]} --output {output[0]} -Oz -- -t MAF"


rule parse_MAF:
    input:
        "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.fix_ref_alt.maf.vcf.gz"
    output:
        "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.fix_ref_alt.maf.txt"
    shell:
        "zcat {input[0]} | grep -v '^#' "
        " | awk -F'\t' '{{print $1\"_\"$2\"_\"$4\"_\"$5\"\t\"$3\"\t\"$8\"\t\"(NF-9)}}' | sed -r 's/PR.*MAF=//g' "
        " > {output[0]}"


rule all_maf_tables:
    input:
        expand(
            [
                "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.fix_ref_alt.maf.vcf.gz",
                "SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.fix_ref_alt.maf.txt",
            ],
            tissue=config['GTEx_list'],
        )
