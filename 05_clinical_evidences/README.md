# 05_clinical_evidences

## Purpose

Evaluate clinical and survival evidence for genes using TCGA expression and clinical data.

## Required inputs

Use `prepare_input.py` to create hard links from step 01. Some reference files are still expected under `refs/`.

| Path | Description |
| --- | --- |
| `expression/{TCGA}/expression.read_count.filtered.normalized.txt` | Normalized expression matrix. |
| `expression/{TCGA}/{TCGA}.clinical_data.txt` | Cancer-specific clinical covariates. |
| `refs/TCGA_star_gene_count_file_list.txt` | STAR count file list used to map TCGA projects. |
| `refs/TCGA_clinic_Cell2018.txt` | Clinical/survival source table. |

## Main workflow

| Snakefile | Purpose |
| --- | --- |
| `survival.smk` | Run log-rank tests and Cox hazard ratio analyses with covariates. |

Useful aggregate targets:

| Target | Description |
| --- | --- |
| `all_survival_data` | Survival tables prepared from clinical data. |
| `all_log_rank_test_results` | Log-rank test results. |
| `all_hazard_ratio_results` | Cox hazard ratio results. |

## Main outputs

| Path | Description |
| --- | --- |
| `expression/{TCGA}/{TCGA}.survival_data.txt` | Survival table prepared from clinical data. |
| `summary/{TCGA}/{TCGA}.{gene_type}.log_rank_test_with_covariates.txt` | Log-rank test results. |
| `summary/{TCGA}/{TCGA}.{gene_type}.Hazard_ratio_with_covariates.txt` | Cox hazard ratio results. |

## Usage

```bash
python prepare_input.py
snakemake -s survival.smk --use-apptainer --cores 8
```

To list available aggregate targets:

```bash
snakemake -s survival.smk --list-rules | grep '^all'
```

To run a specific checkpoint target:

```bash
snakemake -s survival.smk all_survival_data --use-apptainer --cores 8
snakemake -s survival.smk all_log_rank_test_results --use-apptainer --cores 8
```

## Notes

The R scripts require the survival-related R packages provided by the configured container/environment.
