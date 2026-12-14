# Covariate-adjusted analysis of coordinated clinical support

This analysis asks whether the eGene in an inferred eLncRNA–eGene pair is more likely to have clinical support when the eLncRNA also has support, after adjusting for cancer type and the absolute correlation between the pair's expression profiles. It analyzes TCGA and GTEx pairs separately for differential expression (DE), overall survival (OS), and progression-free interval (PFI).

## Inputs

Obtain both Excel workbooks from the article's supplementary materials. Download them separately and pass their paths to the script. Keep the original worksheet names and column layout.

| Supplementary file | Argument | Worksheets and contents used |
| --- | --- | --- |
| Additional file 5 (Table S4) | `--table-s4` | `DEG (GEPIA3)` provides differential expression evidence. `OS_PFI (unicox)` provides survival evidence. The script reads gene IDs from column A, cancer labels from D–S in row 2, and the corresponding effect and significance values from the blocks below. |
| Additional file 6 (Table S5) | `--table-s5` | `Tiered axes` provides the eLncRNA ID (A), eGene ID (G), tissue (M), dataset code (N), mapped cancer types (O), and pair correlation (P) from row 4 onward. Dataset codes 1 and 2 correspond to TCGA and GTEx, respectively. |

In Table S4, the effect and significance columns are D–S and T–AI for DE and OS on their respective worksheets. The PFI hazard ratios are in AJ–AY and their P values are in AZ–BO on the survival worksheet. The script matches the gene IDs and cancer labels as stored in the two workbooks.

## Run

From this directory, install the Python dependencies and run the script. The workbook names below are examples. Substitute the paths to your downloaded files.

The versions in `requirements.txt` were tested with Python 3.10 using synthetic workbooks.

```sh
python -m pip install -r requirements.txt
python "Covariate-adjusted analysis of coordinated clinical support.py" \
  --table-s4 "inputs/Table S4.xlsx" \
  --table-s5 "inputs/Table S5.xlsx" \
  --output-dir results
```

Omit `--output-dir` to write the results next to the script. Run the script with `--help` to see all options and the default workbook names.

## Analysis

1. Expand Table S5 entries that map to multiple cancer types into one record per cancer type. For each dataset, eLncRNA–eGene pair, and cancer type, use the largest absolute correlation across the mapped tissues.
2. Use Table S4 to classify clinical support separately for each gene, cancer type, and method. DE requires a significance value below 0.05 and an absolute effect value greater than 1. OS and PFI require a significance value below 0.05. All three methods require finite numeric effect and significance values. Each model uses pairs with an available support classification for both genes.
3. Fit a logistic regression for each dataset and method using `Y ~ L + rho + C(cancer)`. Here, `Y` is the eGene support indicator, `L` is the eLncRNA support indicator, `rho` is the absolute correlation selected in step 1, and `C(cancer)` adds cancer-type fixed effects.
4. Report the adjusted odds ratio for `L`, its 95% Wald confidence interval, and its two-sided P value using standard errors clustered by eLncRNA and eGene. Apply the Benjamini–Hochberg false discovery rate correction across all dataset–method tests together.

## Outputs

| File | Contents |
| --- | --- |
| `clinical_results.csv` | One row per dataset and method. It reports eligible and complete record counts, numbers of distinct eLncRNAs, eGenes, and cancer types among complete records, counts for the four combinations of support, adjusted odds ratios with 95% confidence intervals, P values, BH-adjusted P values, and model convergence. |
| `clinical_audit.csv.gz` | Gzip-compressed CSV with one row for each complete dataset, pair, cancer type, and method combination used in the models. It includes `rho` and the binary support indicators `L` and `Y`. |
