# Conditional association analysis of COLCA1 and competing mediators

## Run with prepared inputs

Run from this analysis directory with Snakemake and Python 3.12. Place the
seven prepared files at the paths below, then run:

```sh
python -m pip install -r requirements.txt
snakemake --cores 1
```

The `assess_COLCA1` rule writes `results/COLCA1_results.tsv` and
`results/COLCA1_diagnostics.tsv`. The script uses fixed paths relative to
the analysis directory, so `config.yaml` has no settings. To run the same
analysis directly, use `python code/colca.py`.

## Prepared inputs

All seven files can be produced by the `prepare_study_inputs` rule
(`code/prepare.py`) in the additional confounder-adjustment analysis.
If using its Snakemake workflow, copy the four files from
`reproduced_results/.work/sample_cache/` into this analysis's `cache/` folder
and the three `original_*.tsv` files from `reproduced_results/.work/source_tables/`
into this analysis's `results/` folder.

| Path | Required fields |
| --- | --- |
| `cache/colontransverse.expr.npz` | `X` (gene-by-sample TPM matrix), `genes`, and `samples`. Include COLCA1, POU2AF2, POU2AF3, and the eight target genes. Expression sample IDs are mapped to GTEx donor IDs. |
| `cache/colontransverse.geno.npz` | `G` (SNP-by-sample dosage matrix), `snps`, and `samples` (GTEx donor IDs). Include the branch A lead SNP for each target. |
| `cache/colontransverse.cov.tsv` | Donor ID in the first column, followed by the original GTEx covariates. |
| `cache/colontransverse.cells.tsv` | Donor ID in the first column, followed by numeric cell composition estimates. |
| `results/original_axes.tsv` | `axis_id`, `key`, `L_symbol`, `E`, `E_symbol`, `tissue`. Used to select COLCA1 axes in GTEx transverse colon. |
| `results/original_trios.tsv` | `axis_id`, `branch`, `SNP`. The script uses the branch A lead QTL for each target. |
| `results/original_tiers.tsv` | `L`, `E`, `direction_tier`. Used to select COLCA1 targets in Tier 2-1. |

The three tables are derived from Table S3 (Additional file 4) and Table S5
(Additional file 6). The four cache files also require GTEx subject-level
expression, genotype and covariate data and tissue-specific cell composition
estimates. Obtain those inputs separately. This analysis runs conditional
regression in Python using the prepared files.

## Models and outputs

For each of eight downstream eGenes, the script fits a COLCA1 model with the
original covariates and lead QTL, a COLCA1 model that also adjusts for cell
composition, and a joint model with COLCA1, POU2AF2 and POU2AF3 with the same
additional adjustment. All three models for a target use the same complete
cases. The output records standardized coefficients, HC3 confidence
intervals and P values, with BH adjustment within each model across the
coefficients tested for that model. The diagnostics report partial
correlations among the candidate mediators and the joint predictor
condition number.
