# 07_GWAS_enrichment_analyses

## Purpose

Run GWAS enrichment analyses using eQTL-derived annotations and GWAS summary statistics.

## Required inputs

Use `prepare_input.py` or hard links to collect inputs from earlier steps before running. Check `config.yaml` before running.

| Path | Description |
| --- | --- |
| `GWAS/{gwas_id}.ma` | GWAS summary statistics. |
| `SNPs/{sample_id}/{sample_id}.maf.txt` | MAF tables used to map SNP IDs for fGWAS. |
| `eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.txt` | cis-eQTL tables used to build LDSC annotations. |
| `eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt` | FDR-filtered cis-eQTL tables used to build fGWAS annotation tables. |
| `LDSC/1000G_*`, `LDSC/baseline_v1.2/`, `LDSC/w_hm3.snplist` | LD reference files prepared with `LDSC/download_LD_references.sh`. |

## Main workflows

| Snakefile | Purpose |
| --- | --- |
| `LDSC.smk` | Build eQTL annotations and run partitioned heritability analysis with LDSC. |
| `fGWAS.smk` | Test GWAS enrichment in TCGA and GTEx eQTL annotations with fGWAS. |

Useful aggregate targets:

| Snakefile | Example targets |
| --- | --- |
| `LDSC.smk` | `all` |
| `fGWAS.smk` | `all` |

## Main outputs

| Path | Description |
| --- | --- |
| `LDSC_output/partitioned_heritability/{sample_id}/{gene_type}/{sample_id}.{gene_type}.{gwas_id}.partitioned_heritability.results` | LDSC partitioned heritability results. |
| `LDSC_output/ldscores/{sample_id}/{gene_type}/{sample_id}.{gene_type}.eqtl.{chr_}.l2.ldscore.gz` | eQTL annotation LD score files. |
| `fGWAS_output/annotation_table/{cohort}.{gene_type}.{gwas_id}.gwas_summary.txt` | fGWAS input table with annotation columns. |
| `fGWAS_output/fGWAS_output/{cohort}.{gene_type}.{gwas_id}.fGWAS_results.params` | fGWAS parameter estimates. |
| `fGWAS_output/fGWAS_output/{cohort}.{gene_type}.{gwas_id}.fGWAS_results.llk` | fGWAS likelihood output. |

## Usage

Prepare LDSC reference files before running `LDSC.smk`:

```bash
cd LDSC
./download_LD_references.sh
cd ..
```

Run the workflows:

```bash
snakemake -s LDSC.smk --use-apptainer --cores 8
snakemake -s fGWAS.smk --use-apptainer --cores 8
```

To list available aggregate targets:

```bash
snakemake -s LDSC.smk --list-rules | grep '^all'
snakemake -s fGWAS.smk --list-rules | grep '^all'
```

## Notes

Confirm that sample IDs and GWAS IDs in `config.yaml` match the linked input files. LDSC reference files are large and should be downloaded once under `LDSC/`.
