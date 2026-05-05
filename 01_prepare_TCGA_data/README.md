# 01_prepare_TCGA_data

## Purpose

Prepare TCGA expression, genotype, clinical, and annotation files for downstream analyses.

## Required inputs

Check `config.yaml` before running.

| Path | Description |
| --- | --- |
| `refs/TCGA_birdseed_file_list.txt` | List of TCGA birdseed genotype files. |
| `refs/TCGA_star_gene_count_file_list.txt` | List of TCGA STAR gene count files. |
| `refs/TCGA_clinic_Cell2018.txt` | TCGA clinical table. |
| Reference files for imputation/liftover | Files used by the SNP processing workflow. |

## Main workflows

| Snakefile | Purpose |
| --- | --- |
| `TCGA_gene_expression_data.smk` | Prepare expression, covariates, clinical data, gene annotation, and QTLtools BED files. |
| `TCGA_SNPs_data.smk` | Prepare imputed and filtered TCGA genotype files and MAF tables. |

## Main outputs

| Path | Description |
| --- | --- |
| `expression/{TCGA}/expression.normalized.adjusted.*.sorted.bed.gz` | Expression BED files for QTLtools. |
| `expression/{TCGA}/{TCGA}.clinical_data.txt` | Cancer-specific clinical covariates. |
| `impute2_results/{TCGA}/{TCGA}_hg38_update_pos_chr_HWE.fix_ref_alt.maf.vcf.gz` | Filtered TCGA genotype VCF. |
| `impute2_results/{TCGA}/{TCGA}_hg38_update_pos_chr_HWE.fix_ref_alt.maf.txt` | MAF table. |
| `annotation/gencode.v36.annotation.genes.tsv` | Simplified gene annotation. |

## Usage

```bash
snakemake -s TCGA_SNPs_data.smk --use-apptainer --cores 8
snakemake -s TCGA_gene_expression_data.smk --use-apptainer --cores 8
```

To list available aggregate targets:

```bash
snakemake -s TCGA_SNPs_data.smk --list-rules | grep '^all'
snakemake -s TCGA_gene_expression_data.smk --list-rules | grep '^all'
```

To run a specific checkpoint target:

```bash
snakemake -s TCGA_SNPs_data.smk all_maf_tables --use-apptainer --cores 8
snakemake -s TCGA_gene_expression_data.smk all_qtltools_expression --use-apptainer --cores 8
```

## Notes

This step is the main source of TCGA inputs for later steps. Make sure sample names in `config.yaml` match the expected `TCGA-*` IDs.
