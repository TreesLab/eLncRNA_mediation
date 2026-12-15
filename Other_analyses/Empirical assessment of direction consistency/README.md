# Empirical assessment of direction consistency

## Requirements and execution

The analysis was tested with Python 3.10 and the package versions in `requirements.txt`. A C++11 compiler is also required. The script compiles its permutation engine in a temporary directory and uses `g++` by default. To use another compiler, set `CXX` to its executable name or path, for example `export CXX=clang++`. Use a compiler installation with access to the C++ standard library headers.

Run from this analysis directory with Snakemake. Place the downloaded workbook
at the `table_s5` path in [config.yaml](config.yaml), or supply its path with
`--config "table_s5=/path/to/Table S5.xlsx"`.

```sh
python -m pip install -r requirements.txt
snakemake --cores 1
```

The `assess_direction_consistency` rule writes `direction_consistency_results.xlsx`.
Set `output_file` to change the workbook path. To run the script directly:

```sh
python "Empirical assessment of direction consistency.py" \
  "inputs/Additional file 6_TableS5_Tiered eLncRNA-eGene-cancer axes_new.xlsx" \
  "direction_consistency_results.xlsx"
```

The first positional argument is the Table S5 path. The second is the output Excel path. Use `--help` to see the command syntax.

This analysis uses permutation testing to assess whether direction consistency among inferred eLncRNA–eGene–cancer axes exceeds the expectation under random assignment of expression-correlation signs within each tissue and QTL data source.

## Input

Download Additional file 6 (Table S5) from the article's supplementary materials. The script reads the active worksheet, which must be `Tiered axes`. Use the revised workbook and keep its worksheet layout and row order. The script uses the reported evidence tiers, Spearman correlations, and genetic and clinical evidence to reconstruct each record's consistency classification and check it against Table S5.

The script reads cell values from row 4 onward in the active `Tiered axes` sheet.

| Data | Excel columns |
| --- | --- |
| Pair, stratum and cancer | A (eLncRNA ID), G (eGene ID), M (tissue), N (QTL data source), O (matched cancer), P (Spearman correlation). |
| Genetic evidence | U and AG (cancer labels), W/Y/AA and AI/AK/AM (S-PrediXcan, MR, and SMR effects), BF and BH (supported methods), in eLncRNA and eGene order. |
| eLncRNA clinical evidence | AO–AQ and AR–AT (survival evidence blocks), AR/AU (DE effects), AV (DE significance flag). |
| eGene clinical evidence | AV–AX and AY–BA (survival evidence blocks), AY/BB (DE effects), BC (DE significance flag). |
| Tier and validation | BE (eligible tier), BK (reported consistency types). |

## Analysis

1. Define each axis by eLncRNA ID, eGene ID, and matched TCGA cancer type. Assign the highest eligible tier before assessing direction consistency. Evaluate LUAD and LUSC separately in the primary analysis.
2. Define each permutation unit by eLncRNA ID, eGene ID, tissue, and QTL data source. Shuffle Spearman correlation signs without replacement within each tissue and QTL data source. Keep all genetic and clinical evidence fixed, and use the same shuffled sign for repeated records from the same unit.
3. Reassess direction consistency for each record and count unique consistent axes. Run 1,000,000 permutations with seed `20261127`. Calculate the upper-tail empirical P value as `(b + 1) / (B + 1)`, where `b` counts permutations with at least as many consistent axes as observed and `B` is the total number of permutations.
4. Report six analyses covering all eligible Tier 1–3 axes, the Tier 1–2 and Tier 3 subsets, genetic evidence for both genes (G–G), the pooled lung sensitivity analysis, and combinations with at least one directional genetic association. Colocalization evidence supplies no association direction.

## Outputs and reproducibility

| Worksheet | Contents |
| --- | --- |
| `Permutation results` | One row per analysis, with eligible and observed counts, observed rates, null distribution summaries, observed-to-expected ratios, empirical P values, and the number of permutations. |
| `Permutation distribution` | Frequency of each direction-consistent axis count for each analysis across the permutations. |

These worksheets correspond to the summary and frequency blocks in the `Permutation` worksheet of Additional file 6 (Table S5). The revised Table S5 yields 641 direction-consistent axes among 899 eligible axes in the primary analysis. Different C++ standard library implementations can produce different random draws with the same seed. The null frequencies and empirical P values can therefore vary slightly across environments.
