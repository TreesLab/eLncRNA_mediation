

wildcard_constraints:
    sample_id = r"[^.]+",


configfile: 'config.yaml'


rule all:
    input:
        expand(
            [
                "PredictDB/dbs/{sample_id}.{gene_type}.models.filtered_signif.db",
                "PredictDB/models/covariances/{sample_id}.{gene_type}.covariances.txt",
            ],
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
        )



# Preparation

## expression

rule generate_expression_input_files:
    input:
        "expression/{sample_id}/expression.normalized.adjusted.{gene_type}.sorted.bed.gz"
    output:
        "PredictDB/training_data/expression/{sample_id}.{gene_type}.expression.normalized.adjusted.transposed.tsv"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/PredictDB/generate_expression_input_files.py"


## SNP annotation

rule generate_snp_annotation_input_file:
    input:
        "SNPs/{sample_id}/{sample_id}.vcf.gz"
    output:
        "PredictDB/training_data/snp_annot/{sample_id}.snp_annotation.txt"
    log:
        "PredictDB/training_data/snp_annot/{sample_id}.snp_annotation.txt.log"
    shell:
        "zcat {input[0]} | grep -v '^##' | cut -f '-5' "
        " | awk 'BEGIN{{FS=OFS=\"\\t\"; print \"chr\\tpos\\tid\\tref\\talt\\tsnp_id\\tfake_rs_id\"}}"
        "        {{if(NR>1){{sub(/^chr/, \"\", $1); $1=\"chr\"$1; ID=$1\"_\"$2\"_\"$4\"_\"$5; print $1, $2, ID, $4, $5, $3, ID}}}}' "
        " > {output[0]} 2> {log}"


rule split_snp_annotation_files:
    input:
        "PredictDB/training_data/snp_annot/{sample_id}.snp_annotation.txt"
    output:
        directory("PredictDB/training_data/snp_annot/{sample_id}.snp_annot"),
        expand(
            "PredictDB/training_data/snp_annot/{sample_id}.snp_annot/snp_annot.{chrom}.txt",
            sample_id='{sample_id}',
            chrom=[f'chr{i}' for i in range(1, 23)]
        )
    log:
        "PredictDB/training_data/snp_annot/{sample_id}.snp_annot.log"
    container:
        "docker://treeslab/toolbox:0.4.0"
    params:
        out_prefix = 'snp_annot'
    shell:
        "mkdir -p {output[0]} && "
        "python scripts/PredictDB/split_snp_annot_by_chr.py {input[0]} {output[0]}/{params.out_prefix} 2> {log}"


## genotype

rule generate_genotype_input_file:
    input:
        "SNPs/{sample_id}/{sample_id}.vcf.gz"
    output:
        "PredictDB/training_data/genotype/{sample_id}.genotype.txt"
    log:
        "PredictDB/training_data/genotype/{sample_id}.genotype.txt.log"
    container:
        "docker://treeslab/toolbox:0.4.0"
    shell:
        "zcat {input[0]} | grep -v '^##' "
        " | python scripts/PredictDB/generate_genotype_input_file.py "
        " > {output[0]} 2> {log}"


rule split_genotype_files:
    input:
        "PredictDB/training_data/genotype/{sample_id}.genotype.txt"
    output:
        directory("PredictDB/training_data/genotype/{sample_id}.genotype"),
        expand(
            "PredictDB/training_data/genotype/{sample_id}.genotype/genotype.{chrom}.txt",
            sample_id='{sample_id}',
            chrom=[f'chr{i}' for i in range(1, 23)]
        )
    log:
        "PredictDB/training_data/genotype/{sample_id}.genotype.log"
    container:
        "docker://treeslab/toolbox:0.4.0"
    params:
        out_prefix = 'genotype'
    shell:
        "mkdir -p {output[0]} && python scripts/PredictDB/split_genotype_by_chr.py {input[0]} {output[0]}/{params.out_prefix} 2> {log}"



# Training weights

rule train_the_model:
    input:
        snp_annot_file = "PredictDB/training_data/snp_annot/{sample_id}.snp_annot/snp_annot.{chrom}.txt",
        gene_annot_file = "annotation/gencode.v36.annotation.genes.tsv",
        genotype_file = "PredictDB/training_data/genotype/{sample_id}.genotype/genotype.{chrom}.txt",
        expression_file = "PredictDB/training_data/expression/{sample_id}.{gene_type}.expression.normalized.adjusted.transposed.tsv",
    output:
        model_summary_file = "PredictDB/models/summary/{sample_id}.{gene_type}.{chrom}.model_summaries.txt",
        weights_file = "PredictDB/models/weights/{sample_id}.{gene_type}.{chrom}.weights.txt",
        tiss_chr_summ_f = "PredictDB/models/summary/{sample_id}.{gene_type}.{chrom}.summary.txt",
        covariance_file = "PredictDB/models/covariances/{sample_id}.{gene_type}.{chrom}.covariances.txt",
    log:
        "PredictDB/logs/train_the_model/{sample_id}.{gene_type}.{chrom}.log"
    container:
        "docker://treeslab/predictdb:latest"
    params:
        chrom = lambda wildcards: wildcards.chrom
    shell:
        "Rscript scripts/PredictDB/train_the_model.R "
        " {input.snp_annot_file} {input.gene_annot_file} {input.genotype_file} {input.expression_file} {params.chrom}"
        " {output.model_summary_file} {output.weights_file} {output.tiss_chr_summ_f} {output.covariance_file} > {log}"



# Create database

rule merge_model_summaries:
    input:
        expand(
            "PredictDB/models/summary/{sample_id}.{gene_type}.{chrom}.model_summaries.txt",
            sample_id='{sample_id}',
            gene_type='{gene_type}',
            chrom=[f'chr{i}' for i in range(1, 23)]
        )
    output:
        "PredictDB/models/summary/{sample_id}.{gene_type}.model_summaries.txt"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/PredictDB/concat_tables.py"


rule merge_weights:
    input:
        expand(
            "PredictDB/models/weights/{sample_id}.{gene_type}.{chrom}.weights.txt",
            sample_id='{sample_id}',
            gene_type='{gene_type}',
            chrom=[f'chr{i}' for i in range(1, 23)]
        )
    output:
        "PredictDB/models/weights/{sample_id}.{gene_type}.weights.txt"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/PredictDB/concat_tables.py"


rule merge_tissue_summaries:
    input:
        expand(
            "PredictDB/models/summary/{sample_id}.{gene_type}.{chrom}.summary.txt",
            sample_id='{sample_id}',
            gene_type='{gene_type}',
            chrom=[f'chr{i}' for i in range(1, 23)]
        )
    output:
        "PredictDB/models/summary/{sample_id}.{gene_type}.summary.txt"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/PredictDB/concat_tables.py"


rule merge_covariances:
    input:
        expand(
            "PredictDB/models/covariances/{sample_id}.{gene_type}.{chrom}.covariances.txt",
            sample_id='{sample_id}',
            gene_type='{gene_type}',
            chrom=[f'chr{i}' for i in range(1, 23)]
        )
    output:
        "PredictDB/models/covariances/{sample_id}.{gene_type}.covariances.txt"
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/PredictDB/concat_tables.py"


rule all_predictdb_model_components:
    input:
        expand(
            [
                "PredictDB/models/summary/{sample_id}.{gene_type}.model_summaries.txt",
                "PredictDB/models/weights/{sample_id}.{gene_type}.weights.txt",
                "PredictDB/models/summary/{sample_id}.{gene_type}.summary.txt",
                "PredictDB/models/covariances/{sample_id}.{gene_type}.covariances.txt",
            ],
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
        )


rule create_database:
    input:
        model_summary_file = "PredictDB/models/summary/{sample_id}.{gene_type}.model_summaries.txt",
        weights_file = "PredictDB/models/weights/{sample_id}.{gene_type}.weights.txt",
        tiss_chr_summ_f = "PredictDB/models/summary/{sample_id}.{gene_type}.summary.txt"
    output:
        "PredictDB/dbs/{sample_id}.{gene_type}.models.db"
    container:
        "docker://treeslab/predictdb:latest"
    shell:
        "Rscript scripts/PredictDB/create_database.R {input.model_summary_file} {input.weights_file} {input.tiss_chr_summ_f} {output[0]}"


rule filter_database:
    input:
        "PredictDB/dbs/{sample_id}.{gene_type}.models.db"
    output:
        "PredictDB/dbs/{sample_id}.{gene_type}.models.filtered_signif.db"
    container:
        "docker://treeslab/predictdb:latest"
    shell:
        "Rscript scripts/PredictDB/filter_database.R {input[0]} {output[0]}"


rule all_filtered_databases:
    input:
        expand(
            "PredictDB/dbs/{sample_id}.{gene_type}.models.filtered_signif.db",
            sample_id=config['sample_list'],
            gene_type=['lncRNA', 'protein_coding'],
        )










