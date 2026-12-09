
wildcard_constraints:
    sample_id = r"[^.]+",


configfile: 'config.yaml'


rule all:
    input:
        expand(
            "trios/{sample_id}/trios.top_variants.merged_results.mediation_types.txt",
            sample_id=config['sample_list'],
        )


# "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt"
# "eQTLs/{sample_id}/{gene_type_1}/{sample_id}.{gene_type_2}.trans_QTL_nominal.hits.sorted.passed.txt"



# preprocessing

rule preprocess_vcf_to_binary:
    input:
        vcf = "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTLs.vcf"
    output:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTLs.dosage.rds"
    log:
        "eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTLs.dosage.rds.log"
    container:
        "docker://treeslab/r-cit:2.3.2-3"
    script:
        "scripts/preprocess_vcf_to_binary.R"


rule preprocess_expression_to_binary:
    input:
        bed = "expression/{sample_id}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz",
    output:
        "expression/{sample_id}/expression.normalized.adjusted.{gene_type}.matrix.rds"
    log:
        "expression/{sample_id}/expression.normalized.adjusted.{gene_type}.matrix.rds.log"
    container:
        "docker://treeslab/r-cit:2.3.2-3"
    resources:
        io_heavy = 1
    script:
        "scripts/preprocess_bed_to_binary.R"



# lnc-eQTL–eLncRNA–eGene

rule get_trios__lnc_eQTL_eLncRNA_eGene:
    input:
        "eQTLs/{sample_id}/lncRNA/{sample_id}.lncRNA.cisQTL_nominal.pass_threshold.txt",
        "eQTLs/{sample_id}/lncRNA/{sample_id}.protein_coding.trans_QTL_nominal.hits.sorted.passed.txt"
    output:
        "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.txt"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/get_trios.py"


rule get_top_variant_trios__lnc_eQTL_eLncRNA_eGene:
    input:
        "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.txt"
    output:
        "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.top_variants.txt"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/get_top_variant_trios.py"


rule run_BN_analysis__lnc_eQTL_eLncRNA_eGene:
    input:
        trios = "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.top_variants.txt",
        vcf_rds = "eQTLs/{sample_id}/lncRNA/{sample_id}.lncRNA.cisQTLs.dosage.rds",
        cis_genes_rds = "expression/{sample_id}/expression.normalized.adjusted.lncRNA.matrix.rds",
        trans_genes_rds = "expression/{sample_id}/expression.normalized.adjusted.protein_coding.matrix.rds",
    output:
        "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.top_variants.bn_results.txt"
    log:
        "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.top_variants.bn_results.txt.log"
    container:
        "docker://treeslab/r-cit:2.3.2-3"
    script:
        "scripts/run_bnlearn.R"


rule calc_correlation__lnc_eQTL_eLncRNA_eGene:
    input:
        trios = "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.top_variants.txt",
        vcf = "eQTLs/{sample_id}/lncRNA/{sample_id}.lncRNA.cisQTLs.vcf",
        cis_genes = "expression/{sample_id}/expression.normalized.adjusted.lncRNA.sorted.bed.gz",
        trans_genes = "expression/{sample_id}/expression.normalized.adjusted.protein_coding.sorted.bed.gz",
    output:
        "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.top_variants.correlations.txt"
    log:
        "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.top_variants.correlations.txt.log"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/calc_correlation_lncRNA_gene_over_SNP.py"


rule summarize_results__lnc_eQTL_eLncRNA_eGene:
    input:
        bn_results = "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.top_variants.bn_results.txt",
        corr_results = "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.top_variants.correlations.txt",
    output:
        "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.top_variants.all_results.txt"
    log:
        "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.top_variants.all_results.txt.log"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/summarize_results.py"


rule all_lnc_eQTL_eLncRNA_eGene_results:
    input:
        expand(
            "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.top_variants.all_results.txt",
            sample_id=config['sample_list'],
        )



# pc-eQTL–eGene–eLncRNA

rule get_trios__pc_eQTL_eGene_eLncRNA:
    input:
        "eQTLs/{sample_id}/protein_coding/{sample_id}.protein_coding.cisQTL_nominal.pass_threshold.txt",
        "eQTLs/{sample_id}/protein_coding/{sample_id}.lncRNA.trans_QTL_nominal.hits.sorted.passed.txt"
    output:
        "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.txt"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/get_trios.py"


rule get_top_variant_trios__pc_eQTL_eGene_eLncRNA:
    input:
        "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.txt"
    output:
        "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.top_variants.txt"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/get_top_variant_trios.py"


rule run_BN_analysis__pc_eQTL_eGene_eLncRNA:
    input:
        trios = "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.top_variants.txt",
        vcf_rds = "eQTLs/{sample_id}/protein_coding/{sample_id}.protein_coding.cisQTLs.dosage.rds",
        cis_genes_rds = "expression/{sample_id}/expression.normalized.adjusted.protein_coding.matrix.rds",
        trans_genes_rds = "expression/{sample_id}/expression.normalized.adjusted.lncRNA.matrix.rds",
    output:
        "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.top_variants.bn_results.txt"
    log:
        "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.top_variants.bn_results.txt.log"
    container:
        "docker://treeslab/r-cit:2.3.2-3"
    script:
        "scripts/run_bnlearn.R"


rule calc_correlation__pc_eQTL_eGene_eLncRNA:
    input:
        trios = "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.top_variants.txt",
        vcf = "eQTLs/{sample_id}/protein_coding/{sample_id}.protein_coding.cisQTLs.vcf",
        cis_genes = "expression/{sample_id}/expression.normalized.adjusted.protein_coding.sorted.bed.gz",
        trans_genes = "expression/{sample_id}/expression.normalized.adjusted.lncRNA.sorted.bed.gz",
    output:
        "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.top_variants.correlations.txt"
    log:
        "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.top_variants.correlations.txt.log"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/calc_correlation_lncRNA_gene_over_SNP.py"


rule summarize_results__pc_eQTL_eGene_eLncRNA:
    input:
        bn_results = "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.top_variants.bn_results.txt",
        corr_results = "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.top_variants.correlations.txt",
    output:
        "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.top_variants.all_results.txt"
    log:
        "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.top_variants.all_results.txt.log"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/summarize_results.py"


rule all_pc_eQTL_eGene_eLncRNA_results:
    input:
        expand(
            "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.top_variants.all_results.txt",
            sample_id=config['sample_list'],
        )



# summarize mediation types

rule merge_results:
    input:
        "trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.top_variants.all_results.txt",
        "trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.top_variants.all_results.txt"
    output:
        "trios/{sample_id}/trios.top_variants.merged_results.txt"
    log:
        "trios/{sample_id}/trios.top_variants.merged_results.txt.log"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/merged_results.py"



rule summarize_mediation_types:
    input:
        "trios/{sample_id}/trios.top_variants.merged_results.txt"
    output:
        "trios/{sample_id}/trios.top_variants.merged_results.mediation_types.txt"
    container:
        "docker://treeslab/toolbox:0.3.0"
    script:
        "scripts/summarize_mediation_types.py"



rule all_mediation_results:
    input:
        expand(
            "trios/{sample_id}/trios.top_variants.merged_results.mediation_types.txt",
            sample_id=config['sample_list']
        )
