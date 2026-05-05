# 02_prepare_GTEx_data

## Purpose

Prepare GTEx tissue expression, genotype, covariate, and annotation files for downstream analyses.

## Required inputs

Check `config.yaml` before running.

| Path | Description |
| --- | --- |
| `refs/GTEx_data_download_links.txt` | Download links for GTEx expression/covariate files, if downloading inside the workflow. |
| `refs/GTEx_v8.expression_data.file_list.txt` | List mapping tissues to GTEx expression files. |
| `refs/GTEx_v8.covariates_data.file_list.txt` | List mapping tissues to GTEx covariate files. |
| `refs/GTEx_v8_summary.tsv` | GTEx sample/tissue metadata. |
| `GTEx_data/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.vcf.gz` | GTEx WGS VCF. |

## Main workflows

| Snakefile | Purpose |
| --- | --- |
| `GTEx_gene_expression_data.smk` | Prepare tissue expression, covariates, annotation, and QTLtools BED files. |
| `GTEx_SNPs_data.smk` | Prepare tissue-level filtered genotype VCF and MAF tables. |

## Main outputs

| Path | Description |
| --- | --- |
| `expression/{tissue}/expression.normalized.adjusted.*.sorted.bed.gz` | Tissue expression BED files for QTLtools. |
| `SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.fix_ref_alt.maf.vcf.gz` | Filtered tissue genotype VCF. |
| `SNPs/{tissue}/GTEx_v8.{tissue}.filtered.HWE.fix_ref_alt.maf.txt` | MAF table. |
| `annotation/gencode.v36.annotation.genes.tsv` | Simplified gene annotation. |

## Usage

```bash
snakemake -s GTEx_SNPs_data.smk --use-apptainer --cores 8
snakemake -s GTEx_gene_expression_data.smk --use-apptainer --cores 8
```

To list available aggregate targets:

```bash
snakemake -s GTEx_SNPs_data.smk --list-rules | grep '^all'
snakemake -s GTEx_gene_expression_data.smk --list-rules | grep '^all'
```

To run a specific checkpoint target:

```bash
snakemake -s GTEx_SNPs_data.smk all_maf_tables --use-apptainer --cores 8
snakemake -s GTEx_gene_expression_data.smk all_qtltools_expression --use-apptainer --cores 8
```

## Notes

GTEx protected data may need to be downloaded manually before running the workflow.
