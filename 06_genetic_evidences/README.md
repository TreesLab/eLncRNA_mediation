# 06_genetic_evidences

## Purpose

Evaluate genetic evidence using MR, coloc, SMR, PredictDB, and SPrediXcan workflows.

## Required inputs

Use `prepare_input.py` to create hard links from earlier steps and from the GWAS directory.

| Path | Description |
| --- | --- |
| `SNPs/{sample_id}/{sample_id}.vcf.gz` | Filtered genotype VCF. |
| `SNPs/{sample_id}/{sample_id}.maf.txt` | MAF table. |
| `expression/{sample_id}/expression.normalized.adjusted.*.sorted.bed.gz` | Expression BED files. |
| `eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt` | Filtered cis-eQTLs. |
| `annotation/gencode.v36.annotation.genes.tsv` | Gene annotation. |
| `GWAS/{gwas_id}.ma` | GWAS summary statistics. |

## Main workflows

| Snakefile | Purpose |
| --- | --- |
| `MR.smk` | Run MR analysis. |
| `coloc.smk` | Run coloc analysis. |
| `SMR.smk` | Run SMR analysis. |
| `PredictDB.smk` | Train and filter PredictDB models. |
| `SPrediXcan.smk` | Run SPrediXcan using PredictDB models. |

Useful aggregate targets:

| Snakefile | Example targets |
| --- | --- |
| `MR.smk` | `all_cis_conditional_top_variants`, `all_filtered_FDR_corrected_mr_results` |
| `coloc.smk` | `all_gene_tss_windows`, `all_coloc_results` |
| `SMR.smk` | `all_ld_reference_files`, `all_besd_files`, `all_SMR_results` |
| `PredictDB.smk` | `all_predictdb_model_components`, `all_filtered_databases` |
| `SPrediXcan.smk` | `all_filtered_SPrediXcan_results` |

## Main outputs

| Path | Description |
| --- | --- |
| `MR_output/{sample_id}/` | MR harmonized data and filtered MR results. |
| `coloc_output/{sample_id}/` | coloc summary and SNP posterior files. |
| `SMR_output/{sample_id}/` | SMR result files. |
| `PredictDB/dbs/*.models.filtered_signif.db` | Filtered PredictDB model databases. |
| `SPrediXcan_output/SPrediXcan_1st/{sample_id}/` | SPrediXcan results and adjusted/filtered results. |

## Usage

```bash
python prepare_input.py
snakemake -s MR.smk --use-apptainer --cores 8
snakemake -s coloc.smk --use-apptainer --cores 8
snakemake -s SMR.smk --use-apptainer --cores 8
snakemake -s PredictDB.smk --use-apptainer --cores 8
snakemake -s SPrediXcan.smk --use-apptainer --cores 8
```

To list available aggregate targets:

```bash
snakemake -s MR.smk --list-rules | grep '^all'
snakemake -s coloc.smk --list-rules | grep '^all'
snakemake -s SMR.smk --list-rules | grep '^all'
snakemake -s PredictDB.smk --list-rules | grep '^all'
snakemake -s SPrediXcan.smk --list-rules | grep '^all'
```

To run a specific checkpoint target:

```bash
snakemake -s MR.smk all_cis_conditional_top_variants --use-apptainer --cores 8
snakemake -s PredictDB.smk all_predictdb_model_components --use-apptainer --cores 8
```

## Notes

`prepare_input.py` uses hard links, so files must be on the same filesystem as the source outputs. Confirm that `config.yaml` sample IDs and GWAS IDs match the available input files before running.
