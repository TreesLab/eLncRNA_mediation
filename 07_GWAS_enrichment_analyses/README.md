# Figure 2 GWAS enrichment workflow

Run from the `07_GWAS_enrichment_analyses/` directory. Make the input directories available at the paths below and set any external input paths and tool executables in [config.yaml](config.yaml).

```bash
snakemake --cores 4 --dry-run
snakemake --cores 4 --rerun-incomplete
```

The full workflow needs the GTEx and TCGA tissue and GWAS lists, cis-QTL tables, GWAS summary statistics for both tools, the S-LDSC reference files and the Table S2 workbook when its audit is enabled. Snakemake writes to `results/` next to the `Snakefile`. Its primary outputs are `results/sldsc_results.tsv`, `results/fgwas_results.tsv` and `results/model_status.tsv`.

The default target prepares shared QTL positions, runs the S-LDSC and fgwas branches, and summarizes both sets of fits. The historical source and Table S2 audit runs independently. For a single branch or an intermediate result, use one of the [named targets](#named-targets).

## Previous step 07 workflow

To retrieve the previous `LDSC.smk` and `fGWAS.smk` workflows and their preparation scripts, run this command from the project repository root. Replace the destination with an existing directory outside the current workflow.

```bash
git archive 4f0382c -- 07_GWAS_enrichment_analyses | tar -xf - -C /path/to/archive
```

## Environment

Install Snakemake 9, NumPy and openpyxl in the workflow's Python environment. Link the LDSC installation to `tools/ldsc/`, its compatible Python environment to `tools/ldsc-env/`, and the fgwas 0.3.6 executable to `tools/fgwas`. Alternatively, set `paths.ldsc`, `tools.ldsc_python` and `tools.fgwas` to the installed paths in `config.yaml`.

On the first dry run in `separate` mode, the plan includes a reference-mapping checkpoint. Snakemake determines whether to add the `mapping_unknown` LD score jobs after it reads the completed mapping metadata.

## Inputs

The default paths in `config.yaml` are relative to the workflow directory. Link `input/qtl/` to the directory containing `GTEx/` and `TCGA/`, `input/gwas/` to the directory of fgwas `.ma` files, and the folders under `reference/ldsc/` to their corresponding reference directories. Use `input/nominal_beds/` for the `nominal_all` mode. Existing files on a shared volume can also be used by setting the corresponding paths in `config.yaml` or a `--configfile` override.

The batch lists and formatted S-LDSC GWAS summary statistics still use `runs_LDSC/`. The historical audit sources still use `runs_LDSC/`, `runs_fgwas/` and `runsR_2025/` where available.

| Step | Required inputs and format |
| --- | --- |
| Select tissues and GWAS | Project lists `CGS.txt`, `GTEx_list.txt` and `TCGA_list.txt` under `runs_LDSC/runs_R/input/`, with whitespace-separated IDs. `CGS32` is excluded. TCGA tissue IDs use the list's spelling, for example `TCGA-LUAD`. |
| Collect QTL positions | For each selected tissue, the `lncRNA` and `protein_coding` tables under `input/qtl/DATASET/eQTLs/TISSUE/GENE_TYPE/`, named `TISSUE.GENE_TYPE.cisQTL_nominal.pass_threshold.txt[.gz]`. The QTLtools chromosome, position and nominal P value are read from columns 9, 10 and 12. |
| Map the S-LDSC reference and project annotations | Per-chromosome PLINK `.bim` files and either the dbSNP153 inputs under `reference/dbsnp153/` or a custom TSV (optionally gzipped) with `SNP`, `CHR` and `BP38`. The custom path can use `{chr}`. When available, `reference/hg19ToHg38.over.chain.gz` is used as a fallback as defined by the analysis. The projection also reads the QTL positions from the previous step. |
| Calculate LD scores and run S-LDSC | Projected annotations, per-chromosome PLINK `.bed`, `.bim` and `.fam` files, HapMap3 SNP lists, baseline v1.2 annotations and LD scores, weights and allele frequencies. GWAS input is the LDSC-formatted `runs_LDSC/runs_R/output/sumstats_input_chr_formatted/GWAS.formatted.sumstats.gz`, with SNP IDs, sample sizes and Z scores. |
| Prepare GWAS and run fgwas | `input/gwas/GWAS.ma` with `SNP`, `b`, `se`, `freq` and `n`. The `SNP` field carries the GRCh38 chromosome, position and alleles. The fit uses the sorted GWAS cache and the shared QTL positions. |
| Audit historical results | `input/audit/table_s2.xlsx` with the `fgwas` and `s-LDSC` worksheets. The audit compares their entries against historical model files where available. Set `audit.skip_table_s2: true` to run only the historical command audit. |
| Summarize fits | The selected combinations from the workflow manifest and completed fits from both branches. The final tables use the original result columns and model status labels. |

The configurable input and tool paths have their default values in `config.yaml`. For file prefixes that precede a chromosome number, retain the trailing period. The optional `paths.reference_map` and `paths.reference_cache` entries are unset by default. To reuse existing reference mappings, set `paths.reference_cache` to a prior `reference_map/` directory. The analysis verifies its source fingerprints before reusing cached mappings.

## Models

The default annotation uses positions from the preselected `pass_threshold` rows. The workflow takes the union of autosomal SNP positions for each tissue and gene type. All fgwas models for a tissue and GWAS use the same set of valid GWAS SNPs.

| Model | S-LDSC terms in addition to baseline v1.2 | fgwas terms |
| --- | --- | --- |
| S1 | lncQTL | lncQTL |
| S2 | pc-eQTL | pc-eQTL |
| S3 | lncQTL and pc-eQTL | lncQTL and pc-eQTL |

When `annotation.unmapped_reference` is `separate` and some reference SNPs lack a GRCh38 mapping, every S-LDSC model includes the `mapping_unknown` covariate. A joint model with identical annotations on the SNPs used for fitting is recorded as `not_identifiable`.

## Named targets

| Target | Output and prerequisites |
| --- | --- |
| `all` (default) | Audit reports and the three summary tables. These run the steps needed by both analysis branches. |
| `all_audit` | Historical command reports and, when enabled, the Table S2 comparison and its summary. |
| `all_annotations` | Shared QTL positions, reference mappings, projected annotations and per-tissue QC. |
| `all_ldscores` | QTL LD scores and, when needed, `mapping_unknown` LD scores. This target uses the projected annotations. |
| `all_sldsc` | Per-model S-LDSC outputs and status files. This target uses the LD scores and the formatted GWAS summary statistics. |
| `all_fgwas` | Per-model fgwas outputs and status files. This target uses the QTL positions and the sorted GWAS cache. |
| `summarize_results` | The three summary tables. This target runs missing jobs for both branches. |

Use `snakemake --cores 4 all_fgwas` to run only fgwas. For a pilot run, use a separate copy of the workflow directory and set the following selection in its `config.yaml`.

```yaml
selection:
  dataset: GTEx
  tissue: [lung]
  gwas: [CGS01]
  models: [S3]
```

Use a separate workflow directory for a different tissue or GWAS selection or QTL source mode. Within the same selection, change `selection.models` to request a different set of models. Use `--forcerun fit_sldsc fit_fgwas` to revalidate the raw model outputs through the original analysis code.

If you already have results from an older configuration, keep its input paths in a `--configfile` override to resume with the same recorded settings. Use a separate working copy when switching to paths that resolve to different inputs. The batch driver checks the recorded settings before reusing `results/`.

## Output layout

All paths below are relative to `results/`.

- `manifest.tsv` records the selected combinations, and `config.json` records the scientific settings.
- `canonical/`, `reference_map/`, `annotation_qc/`, `prep/` and `gwas_cache/` store prepared inputs and QC.
- `ldscore_jobs/`, `sldsc/` and `fgwas/` store the raw tool outputs, model status files and logs. `workflow/` stores Snakemake completion records.

## Implementation and verification

The Snakefile declares dependencies and calls step-specific scripts in `scripts/`. Those scripts use the existing analysis functions in `batch_nominal_all_enrichment.py` and `batch_joint_sldsc.py`. The numbered Python entry points still accept `--root` and `--output` when run directly. The first Snakemake version extracted reusable functions from the batch driver and added the selected model set to the fgwas context checkpoint. The current rules show the full LD score paths where they are produced and consumed. LDSC receives the shared prefixes derived from the declared input files.

Local validation used isolated copies of the workflow directory, synthetic GTEx lung QTL and `CGS01` GWAS files, reference fixtures spanning all 22 autosomes, and mock LDSC and fgwas executables. The full `snakemake --cores 8` run with S1–S3 and one unmapped reference SNP produced an identical manifest, annotation QC table and three summary tables when compared byte for byte with `batch_nominal_all_enrichment.py --stage all` on the same synthetic inputs. The default target and all five named `all_*` targets reported their outputs up to date on a subsequent dry run.

A second run from a separate working copy used an S3-only configuration, a synthetic Table S2 workbook and a fully mapped reference. It generated the audit tables, omitted the `mapping_unknown` LD score jobs and recorded the mock GWAS with identical annotations as `not_identifiable` for fgwas S3.

The current path and prefix declarations were checked with another full synthetic run using `snakemake --cores 8`. Its manifest, annotation QC table and three summary tables again matched the legacy driver byte for byte. The recorded LDSC commands used the expected chromosome-specific PLINK and SNP-list paths and the expected reference prefixes. Dry runs of `all_annotations`, `all_sldsc` and `all_fgwas` with GTEx lung and TCGA-LUAD fixtures scheduled exactly those two dataset and tissue pairs.

The fixed `results/` layout was verified from a fresh copy of the workflow directory with the synthetic GTEx lung and `CGS01` inputs. Intermediate files and summary tables were written under `results/`. The manifest, annotation QC table and three summary tables matched the prior layout byte for byte. A subsequent dry run reported all requested files up to date.

The workflow-relative input layout was verified in another full `snakemake --cores 8` run. The GTEx lung and `CGS01` fixtures were accessed through local directory symlinks, with the mock fgwas executable at its default relative path and the QTL and reference-map sources set individually. The manifest, annotation QC and three result tables matched the prior layout byte for byte. A subsequent dry run scheduled no jobs.

After moving the input and tool defaults into `config.yaml`, the same synthetic run again matched all five tables byte for byte. A separate `all_fgwas` run with `--configfile` used both the GWAS directory and executable specified in the override file.

The shorter defaults under `input/`, `reference/` and `tools/` were verified in an isolated GTEx lung and `CGS01` run with linked fixtures, mock executables, synthetic dbSNP records and a synthetic Table S2 workbook. The manifest, annotation QC and three summary tables matched the prior layout byte for byte. A separate `all_fgwas --configfile` run confirmed that existing external QTL, GWAS and executable paths can still be supplied directly.

Validation on the research host still requires the study inputs at the documented paths, the original Table S2 workbook and historical results, and the real LDSC and fgwas executables.
