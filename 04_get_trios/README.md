# 04_get_trios

## Purpose

Build candidate lncRNA-SNP-gene regulatory trios from cis- and trans-eQTL results.

## Required inputs

Use `prepare_input.py` to create hard links from step 03.

| Path | Description |
| --- | --- |
| `eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTLs.vcf` | cis-QTL variants. |
| `eQTLs/{sample_id}/{gene_type}/{sample_id}.{gene_type}.cisQTL_nominal.pass_threshold.txt` | Filtered cis-eQTL table. |
| `eQTLs/{sample_id}/{gene_type}/{sample_id}.{target_gene_type}.trans_QTL_nominal.hits.sorted.passed.txt` | Filtered trans-eQTL table. |
| `expression/{sample_id}/expression.normalized.adjusted.*.sorted.bed.gz` | Expression BED files used for correlation checks. |

## Main workflow

| Snakefile | Purpose |
| --- | --- |
| `get_trios.smk` | Build and summarize candidate regulatory trios. |

Useful aggregate targets:

| Target | Description |
| --- | --- |
| `all_lnc_eQTL_eLncRNA_eGene_results` | Results for the lnc-eQTL–eLncRNA–eGene branch. |
| `all_pc_eQTL_eGene_eLncRNA_results` | Results for the pc-eQTL–eGene–eLncRNA branch. |
| `all_mediation_results` | Final merged mediation summaries. |

## Main outputs

| Path | Description |
| --- | --- |
| `trios/{sample_id}/trios.lnc-eQTL_eLncRNA_eGene.top_variants.all_results.txt` | Summarized lnc-eQTL–eLncRNA–eGene trios. |
| `trios/{sample_id}/trios.pc-eQTL_eGene_eLncRNA.top_variants.all_results.txt` | Summarized pc-eQTL–eGene–eLncRNA trios. |
| `trios/{sample_id}/trios.top_variants.merged_results.mediation_types.txt` | Merged mediation summary. |

Scripts that reference the previous branch targets, filenames, or branch-specific TSV columns need to use the updated names.

## Usage

```bash
python prepare_input.py
snakemake -s get_trios.smk --use-apptainer --cores 8
```

To list available aggregate targets:

```bash
snakemake -s get_trios.smk --list-rules | grep '^all'
```

To run a specific checkpoint target:

```bash
snakemake -s get_trios.smk all_lnc_eQTL_eLncRNA_eGene_results --use-apptainer --cores 8
snakemake -s get_trios.smk all_mediation_results --use-apptainer --cores 8
```

## Notes

`prepare_input.py` uses hard links, so files must be on the same filesystem as the source outputs.
