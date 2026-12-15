# Matched-null analysis of coordinated post-GWAS support

## Requirements and execution

Run from this analysis directory with Snakemake and the Python dependencies.
The script was tested with Python 3.10 and the versions in `requirements.txt`.

```sh
python -m pip install -r requirements.txt
snakemake --cores 1
```

Set `table_s1`, `table_s3`, and `table_s4` in [config.yaml](config.yaml) to
the paths of the downloaded workbooks. The `assess_matched_null_support` rule
writes the workbook, pair audit, and NumPy archive to `matched_null_results/`.
The default is 1,000,000 null replicates per dataset and method. To use a
smaller run and save its results separately, use
`snakemake --cores 1 --config permutations=1000 output_dir=check_results`.

To run the script directly:

```sh
python Matched_null_postGWAS_support.py \
  --table-s1 "inputs/Additional file 2_TableS1_lead_molQTLs.xlsx" \
  --table-s3 "inputs/Additional file 4_TableS3_All_trios_BN_PCT_bidirectional.xlsx" \
  --table-s4 "inputs/Additional file 5_TableS4_Genetic_clinicial_evidence.xlsx" \
  --output-dir "matched_null_results"
```

The direct command writes to the current directory when `--output-dir` is
omitted. Use `--permutations` to change the number of null replicates.

This analysis tests whether inferred eLncRNA-mediated pairs show more coordinated post-GWAS support than expected after matching on anchor locus, lead cis-QTL strengths, and expression correlation. It evaluates GTEx and TCGA separately for COLOC, S-PrediXcan, MR, and SMR/HEIDI.

## Inputs

Download the three Excel workbooks below from the article's supplementary materials. The script reads them directly.

| Argument | Workbook | Worksheets and data |
| --- | --- | --- |
| `--table-s1` | Additional file 2 (Table S1) | `lncRNA_TCGA`, `lncRNA_GTEx`, `PCG_TCGA`, and `PCG_GTEx` provide gene IDs (A) and paired `lead lnc-eQTL SNP_id (hg38)` or `lead pc-eQTL SNP_id (hg38)` and `nominal P` blocks. Keep the group headings in row 1, matching tissue headings in row 2, and data from row 3. |
| `--table-s3` | Additional file 4 (Table S3) | `lnc-eQTL_eLncRNA_eGene` and `pc-eQTL_eGene_eLncRNA` supply tissue (A), anchor SNP (B), cis and trans gene IDs (D and F), and pre-adjustment Spearman correlation (L) from row 3. The first sheet uses the eLncRNA as cis and the second uses the eGene as cis. `BN+PCT+bidirectional inference` supplies eLncRNA ID (A), eGene ID (C), tissue (E), and mediation flag (I) from row 6. |
| `--table-s4` | Additional file 5 (Table S4) | `Post-GWAS (4 analyses)` supplies dataset (B), gene ID (E), and the COLOC, S-PrediXcan, MR, and SMR/HEIDI pass flags (H–K) from row 3. |

Keep the worksheet layout of the revised workbooks. The script checks for 6,664 tissue-level eLncRNA-mediated labels without conflict in Table S3. In Table S4, a method value of `1` records a pass.

## Analysis

1. Define each candidate pair by dataset, eLncRNA ID, and eGene ID. Label a pair as eLncRNA-mediated if it has a conflict-free mediation inference in at least one tissue.
2. Rank lead cis-QTLs by nominal P value within each tissue and gene type. For each pair and tissue, take the median absolute pre-adjustment Spearman correlation across available trios. Among tissues with complete matching variables, choose the one with the highest correlation measure, breaking ties alphabetically. Choose the anchor from constructed trios in that tissue by highest QTL rank, breaking ties by SNP ID and then trio type.
3. Within each dataset, group complete pairs by the anchor's GRCh38 1 Mb bin, each QTL rank split at 0.5, and absolute correlation split at the dataset median. For each method, count a gene as supported if it has any recorded pass in that dataset. An absent pass provides no evidence of a tested negative.
4. Compute the observed odds ratio from the four support categories among mediated pairs. Sample null category counts from multivariate hypergeometric distributions using seed `20261202`, preserving the number of mediated pairs in each stratum and retaining fixed contributions. Compute the upper-tail empirical P value as `(b + 1) / (B + 1)`, where `b` counts null odds ratios at least as large as observed and `B` is the number of replicates. Apply Benjamini–Hochberg correction across the eight dataset–method tests.

## Outputs and reproducibility

| File | Contents |
| --- | --- |
| `matched_null_results.xlsx` | `Results` contains observed support counts, odds ratios, null percentiles, empirical P values, and BH FDR. `Coverage` summarizes eligible and exchangeable pairs and strata. `Methods` records analysis settings. |
| `matched_null_pair_audit.csv.gz` | One row per candidate pair, with its mediation flag, matching information, support categories, and stratum assignment where available. |
| `matched_null_null_or.npz` | Eight NumPy arrays containing the null odds ratios for each dataset–method combination. |

Using the revised workbooks and the package versions in `requirements.txt`, the full 1,000,000-replicate run reproduced the coverage, observed odds ratios, null percentiles, empirical P values, and BH FDR in the `Matched-null analysis` worksheet of Additional file 5 (Table S4) to the precision stored in Excel.
