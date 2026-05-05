
import re


wildcard_constraints:
    sample_id = r"[^.]+",


configfile: 'config.yaml'


# use `LDSC/download_LD_references.sh` to prepare 1000G LD refereneces first.


rule all:
    input:
        expand(
            "LDSC_output/partitioned_heritability/{sample_id}/{gene_type}/{sample_id}.{gene_type}.{gwas_id}.partitioned_heritability.results",
            sample_id=config['TCGA_sample_list'] + config['GTEx_sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
            gwas_id=config['GWAS_list'],
        )


rule prepare_eQTLs_bed_files:
    input:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.txt"
    output:
        "LDSC_output/annot_files/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.bed"
    shell:
        "cat {input[0]} | awk -F'\t' '{{print $9\"\t\"$10-1\"\t\"$10}}' "
        " | sed -r 's/^chr//g' | awk '{{print \"chr\"$0}}' "
        " | sort -k1,1 -k2,2n | uniq"
        "> {output[0]}"


rule make_annotation_file:
    input:
        eQTLs_bed = "LDSC_output/annot_files/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.bed",
        LD_bim = "LDSC/1000G_EUR_Phase3_plink/1000G.EUR.QC.{chr_}.bim"
    output:
        "LDSC_output/annot_files/{sample_id}/{gene_type}/{sample_id}.{gene_type}.eqtl.{chr_}.annot.gz"
    container:
        "docker://quay.io/biocontainers/ldsc:1.0.1--py_0"
    shell:
        "python LDSC/make_annot.py "
        "   --bed-file {input.eQTLs_bed} "
        "   --bimfile {input.LD_bim} "
        "   --annot-file {output[0]}"


rule split_SNP_list_by_chrom:
    input:
        LD_bim = "LDSC/1000G_EUR_Phase3_plink/1000G.EUR.QC.{chr_}.bim",
        hm_snps = "LDSC/w_hm3.snplist"
    output:
        "LDSC_output/SNPs_list/w_hm3.snplist.{chr_}",
        "LDSC_output/SNPs_list/w_hm3.snplist_allele.{chr_}"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/split_SNP_list_by_chrom.py"


rule build_eQTL_LD_file:
    input:
        annot_file = "LDSC_output/annot_files/{sample_id}/{gene_type}/{sample_id}.{gene_type}.eqtl.{chr_}.annot.gz",
        LD_bim = "LDSC/1000G_EUR_Phase3_plink/1000G.EUR.QC.{chr_}.bim",
        SNP_list = "LDSC_output/SNPs_list/w_hm3.snplist.{chr_}"
    output:
        "LDSC_output/ldscores/{sample_id}/{gene_type}/{sample_id}.{gene_type}.eqtl.{chr_}.l2.ldscore.gz",
        "LDSC_output/ldscores/{sample_id}/{gene_type}/{sample_id}.{gene_type}.eqtl.{chr_}.l2.M",
        "LDSC_output/ldscores/{sample_id}/{gene_type}/{sample_id}.{gene_type}.eqtl.{chr_}.l2.M_5_50"
    container:
        "docker://quay.io/biocontainers/ldsc:1.0.1--py_0"
    params:
        LD_bfile_prefix = lambda wildcards, input: re.sub(r'\.bim$', '', input.LD_bim),
        output_prefix = lambda wildcards, output: re.sub(r'\.l2\.M$', '', output[1])
    shell:
        "ldsc.py "
        "   --l2 "
        "   --bfile {params.LD_bfile_prefix} "
        "   --ld-wind-cm 1 "
        "   --annot {input.annot_file} "
        "   --thin-annot "
        "   --out {params.output_prefix} "
        "   --print-snps {input.SNP_list}"


rule prepate_sumstats:
    input:
        LD_bim = "LDSC/1000G_EUR_Phase3_plink/1000G.EUR.QC.{chr_}.bim",
        gwas = "GWAS/{gwas_id}.ma",
    output:
        "LDSC_output/sumstats_input_chr/{gwas_id}/{gwas_id}.{chr_}.sumstats.txt"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/prepare_sumstats.py"


rule munge_sumstats:
    input:
        sumstats = "LDSC_output/sumstats_input_chr/{gwas_id}/{gwas_id}.{chr_}.sumstats.txt",
        SNP_allele = "LDSC_output/SNPs_list/w_hm3.snplist_allele.{chr_}"
    output:
        "LDSC_output/sumstats_input_chr_formatted/{gwas_id}/{gwas_id}.{chr_}.formatted.sumstats.gz"
    container:
        "docker://quay.io/biocontainers/ldsc:1.0.1--py_0"
    params:
        output_prefix = lambda wildcards, output: re.sub(r'\.sumstats\.gz$', '', output[0])
    shell:
        "munge_sumstats.py "
        "   --sumstats {input.sumstats} "
        "   --merge-alleles {input.SNP_allele} "
        "   --out {params.output_prefix}"


rule merge_munged_sumstats:
    input:
        expand(
            "LDSC_output/sumstats_input_chr_formatted/{gwas_id}/{gwas_id}.{chr_}.formatted.sumstats.gz",
            gwas_id='{gwas_id}',
            chr_=range(1, 23),
        )
    output:
        "LDSC_output/sumstats_input_chr_formatted/{gwas_id}/{gwas_id}.formatted.sumstats.gz"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/merge_munged_sumstats.py"


rule compute_partitioned_heritability:
    input:
        h2 = "LDSC_output/sumstats_input_chr_formatted/{gwas_id}/{gwas_id}.formatted.sumstats.gz",
        eqtl_ldscores = expand(
            [
                "LDSC_output/ldscores/{sample_id}/{gene_type}/{sample_id}.{gene_type}.eqtl.{chr_}.l2.ldscore.gz",
                "LDSC_output/ldscores/{sample_id}/{gene_type}/{sample_id}.{gene_type}.eqtl.{chr_}.l2.M_5_50",
            ],
            sample_id='{sample_id}',
            gene_type='{gene_type}',
            chr_=range(1, 23),
        ),
        baseline_ldscores = expand(
            [
                "LDSC/baseline_v1.2/baseline.{chr_}.l2.ldscore.gz",
                "LDSC/baseline_v1.2/baseline.{chr_}.l2.M_5_50",
            ],
            chr_=range(1, 23),
        ),
        weights = expand(
            "LDSC/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.{chr_}.l2.ldscore.gz",
            chr_=range(1, 23),
        ),
        frq = expand(
            "LDSC/1000G_Phase3_frq/1000G.EUR.QC.{chr_}.frq",
            chr_=range(1, 23),
        )
    output:
        results = "LDSC_output/partitioned_heritability/{sample_id}/{gene_type}/{sample_id}.{gene_type}.{gwas_id}.partitioned_heritability.results"
    log:
        "LDSC_output/partitioned_heritability/{sample_id}/{gene_type}/{sample_id}.{gene_type}.{gwas_id}.partitioned_heritability.log"
    container:
        "docker://quay.io/biocontainers/ldsc:1.0.1--py_0"
    params:
        ref_ld_chr = lambda wildcards, input: (
            re.sub(r'1\.l2\.ldscore\.gz$', '', input.eqtl_ldscores[0]) + ',' +
            re.sub(r'1\.l2\.ldscore\.gz$', '', input.baseline_ldscores[0])
        ),
        w_ld_chr = lambda wildcards, input: re.sub(r'1\.l2\.ldscore\.gz$', '', input.weights[0]),
        frqfile_chr = lambda wildcards, input: re.sub(r'1\.frq$', '', input.frq[0]),
        output_prefix = lambda wildcards, output: re.sub(r'\.results$', '', output.results)
    shell:
        "ldsc.py "
        "   --h2 {input.h2} "
        "   --ref-ld-chr {params.ref_ld_chr} "
        "   --w-ld-chr {params.w_ld_chr} "
        "   --overlap-annot "
        "   --print-coefficients "
        "   --frqfile-chr {params.frqfile_chr} "
        "   --out {params.output_prefix}"


