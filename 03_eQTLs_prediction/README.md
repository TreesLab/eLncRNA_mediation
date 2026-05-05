# 03_eQTLs_prediction

## Purpose

Run cis- and trans-eQTL prediction using prepared TCGA and GTEx expression/genotype files.

## Required inputs

Use `prepare_input.py` to create hard links from steps 01 and 02.

| Path | Description |
| --- | --- |
| `SNPs/{sample_id}.vcf.gz` | Filtered genotype VCF. |
| `expression/{sample_id}/expression.normalized.adjusted.lncRNA.sorted.bed.gz` | lncRNA expression BED. |
| `expression/{sample_id}/expression.normalized.adjusted.protein_coding.sorted.bed.gz` | Protein-coding expression BED. |

## Main workflow

| Snakefile | Purpose |
| --- | --- |
| `eQTLs_prediction.smk` | Run cis- and trans-eQTL prediction. |

Useful aggregate targets:

| Target | Description |
| --- | --- |
| `all_filtered_nominal_cis_QTLs` | FDR-filtered cis-eQTL tables. |
| `all_cis_qtl_vcfs` | VCF files restricted to cis-QTL variants. |
| `all_passed_trans_QTLs` | FDR-filtered trans-eQTL tables. |

## Main outputs

| Path | Description |
| --- | --- |
| `eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt` | FDR-filtered cis-eQTLs. |
| `eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTLs.vcf` | VCF restricted to cis-QTL variants. |
| `eQTLs/{sample_id}/{gene_type}/{sample_id}.{target_gene_type}.trans_QTL_nominal.hits.sorted.passed.txt` | FDR-filtered trans-eQTLs. |

## Usage

```bash
python prepare_input.py
snakemake -s eQTLs_prediction.smk --use-apptainer --cores 8
```

To list available aggregate targets:

```bash
snakemake -s eQTLs_prediction.smk --list-rules | grep '^all'
```

To run a specific checkpoint target:

```bash
snakemake -s eQTLs_prediction.smk all_cis_qtl_vcfs --use-apptainer --cores 8
snakemake -s eQTLs_prediction.smk all_passed_trans_QTLs --use-apptainer --cores 8
```

## Notes

`prepare_input.py` uses hard links, so files must be on the same filesystem as the source outputs.
