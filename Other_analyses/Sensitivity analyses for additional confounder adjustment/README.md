# Additional confounder-adjustment sensitivity analyses

## Run the statistical analysis

Run from this directory with Snakemake, Python 3.12, and R available.
Place the study inputs under `inputs/` and the hg38-to-hg19 chain under `cache/`
as shown below.

```sh
python -m pip install -r requirements.txt
snakemake --cores 1
```

The statistical outputs are written to `reproduced_results/results/`. Edit
[config.yaml](config.yaml) or set `--config output_dir=/path/to/output` to
change the output root. Use
`snakemake --cores 1 assess_colca1` to run only the preparation and conditional
association steps.

This workflow re-evaluates the reported eLncRNA-mediated regulatory axes using
a baseline reconstructed from TPM and models with additional covariates. It
also runs conditional regression for COLCA1 and competing mediators. The
code corresponds to the 2026-12-04 results, which use continuous Age for
BRCA. Obtain the study inputs or the companion results separately.

The recorded BN runtime used R 4.6.1 and bnlearn 5.2.1. Install bnlearn in an
R library. If needed, set `CONFOUND_RSCRIPT` to the Rscript executable and
`CONFOUND_R_LIBRARY` to the directory containing the installed package. By
default, inference uses `Rscript` on PATH and adds the analysis folder's
`r_lib/` to the standard R library search path.

## Study inputs

```text
inputs/
  additional_files/
    Additional file 4_TableS3_All_trios_BN_PCT_bidirectional.xlsx
    Additional file 6_TableS5_Tiered eLncRNA-eGene-cancer axes_new.xlsx
  TCGA_covariates.zip
  GTEx_covariates.zip
  TCGA_tpm_lnc.zip
  TCGA_tpm_pc.zip
  GTEx_tpm_1.zip
  GTEx_tpm_2.zip
  GTEx_tpm_3.zip
  genotyped data_subset.zip
  GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt
  GTEx cell composition/
    Cellular deconvolution of GTEx tissues powers discovery of disease and cell-type associated regulatory variants/
      Data4_17.zip
  TCGA_ESTIMATE_scores.csv
  TCGA ABSOLUTE purity/
    TCGA_mastercalls.abs_tables_JSedit.fixed.txt
  TCGASubtype.20170308.tsv
  TCGA somatic CNA/
    TCGA_mastercalls.abs_segtabs.fixed.txt.zip
cache/
  hg38ToHg19.over.chain.gz
```

- Table S3 supplies the original axes and lead-QTL trios. Table S5 supplies
  tier annotations and hg38 gene coordinates.
- The TCGA and GTEx archives supply the original covariates, TPM matrices
  and lead-QTL genotypes. The GTEx sample attributes link the cell
  composition estimates from `Data4_17.zip` to tissues and donors.
- The TCGA inputs supply ESTIMATE immune and stromal scores, ABSOLUTE tumor
  purity, molecular subtypes and segmented copy numbers. The hg38-to-hg19
  chain file lets `cna.py` map gene coordinates to the CNA data.

Use `--config input_dir=/path/to/inputs`, `additional_files=/path/to/workbooks`,
or `chain=/path/to/hg38ToHg19.over.chain.gz` to override the settings in
`config.yaml`. When `additional_files` is unset, the workbooks are read from
`additional_files/` inside `input_dir`. The workbook basenames match the layout above. The deposited Table S3
branch worksheets are `lnc-eQTL_eLncRNA_eGene` and `pc-eQTL_eGene_eLncRNA`.
The legacy names `lncQTL_eLncRNA_eGene` and `eQTL_eGene_eLncRNA` are also accepted.

## Statistical workflow and intermediate files

| Rule | Inputs | Outputs |
| --- | --- | --- |
| `prepare_study_inputs` | Table S3 (`BN+PCT+bidirectional inference` and both branch sheets), Table S5 (`Tiered axes`), original covariates, TPM, genotype archives, GTEx sample attributes and cell estimates, TCGA ESTIMATE, purity and subtype data. | Original axes, lead trios, tiers, GRCh38 coordinates, cell source table, and sample-level caches under `.work/source_tables/` and `.work/sample_cache/` in the output directory. |
| `map_copy_numbers` | Gene coordinates from preparation, hg38-to-hg19 chain, ESTIMATE patient IDs, and segmented CNA. | Gene mapping and copy numbers under `.work/copy_numbers/`. |
| `infer_and_score_branches` | Original axes and trios, sample caches, and copy number matrix. | Per-tissue branch and unavailable-axis tables under `.work/inference/`. The Python script calls `score_bn.R`, which reads the BN metadata and binary inputs under `.work/inference/bn/`. |
| `summarize_retention` | Original axes, trios and tiers, and per-tissue branch and unavailable-axis tables. | `summary.tsv`, `axis_results.tsv`, `branch_results.tsv.gz`, and `tier_retention.tsv`. |
| `assess_colca1` | Original axes, trios and tiers, and the GTEx transverse-colon expression, genotype, covariate and cell composition caches. | `COLCA1_results.tsv` and `COLCA1_diagnostics.tsv`. |

See the [input schemas](input_files_columns.md) for the required columns,
worksheet positions, archive members, and intermediate data layouts.

## Build and verify the report

Run `snakemake --cores 1 report` with the same configuration as the statistical
workflow. This optional target requires Node.js with `@oai/artifact-tool` available
to `code/build_results.mjs`, plus `lxml` and the spreadsheet formatting helper.

```sh
python -m pip install lxml
export CONFOUND_SPREADSHEET_TOOLS=/path/to/spreadsheets/container_tools
snakemake --cores 1 report
```

The report uses the statistical results in `output_dir/results/` by default.
To use companion result files, set `report_results_dir` in `config.yaml` or
pass `--config report_results_dir=/path/to/results`. That directory must contain `summary.tsv`, `axis_results.tsv`,
`branch_results.tsv.gz`, `tier_retention.tsv`, and `COLCA1_results.tsv`.
With those inputs, the report starts at `prepare_report_data`.

| Rule | Inputs and outputs |
| --- | --- |
| `prepare_report_data` | Reads the five statistical result tables and writes `workbook_data.json`. |
| `build_report_workbook` | Reads the JSON, writes the unformatted workbook under `.work/report_build/`, and saves the PNG previews to `previews/`. |
| `format_report_workbook` | Uses the unformatted workbook and `set_default_font.py` from `CONFOUND_SPREADSHEET_TOOLS` to create `deliverables/confound_results_final.xlsx`. |
| `reconcile_report` | Verifies the workbook against the JSON and writes `audit/final_report_reconciliation.json`. |

All paths in the table are relative to the output directory.

## Direct script entry points

The equivalent statistical commands for the original fixed layout are
`python code/prepare.py`, `python code/cna.py`, `python code/infer.py`,
`python code/summarize.py`, and `python code/colca.py`, in that order.
With this interface, outputs are relative to the analysis folder under
`cache/` and `results/`. Use `CONFOUND_INPUT_DIR` and
`CONFOUND_ADDITIONAL_FILES` to select a different input location.

## Verify, aggregate or rerun BRCA from the archived results

`run_final.py` expects the companion `results/` directory at the analysis
root. Run `verify` using the copy of the script in the original full-result
release, where `SHA256.json` is present. For `aggregate` and `rerun-brca`, use
an output directory that does not yet exist.

```sh
python code/run_final.py verify
python code/run_final.py aggregate --output-dir NEW_SUMMARY_DIR
python code/run_final.py rerun-brca --cache-dir CACHE_DIR --output-dir NEW_BRCA_DIR
```

`aggregate` regenerates summaries from the archived per-tissue branch results.
`rerun-brca` reruns the five corrected BRCA models before regenerating the
summaries. Its cache directory must contain `brca.expr.npz`, `brca.geno.npz`,
`brca.cov.tsv`, `tcga.cna.tsv.gz`, `tcga.extra.tsv` and `tcga.subtypes.tsv`.
Run `python code/run_final.py --help` for the runtime and path options.
