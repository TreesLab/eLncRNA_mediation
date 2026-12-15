# Input files and required fields

See the [workflow README](README.md) for the directory layout and commands.
For Excel workbooks, preserve the column positions and the first data row.
Store calculated values in any formula cells used by the analysis.

## Original study inputs

### Table S3 and Table S5

| Workbook and sheet | First data row | Required Excel columns |
| --- | --- | --- |
| Table S3, `BN+PCT+bidirectional inference` | 6 | A–B (eLncRNA ID and symbol), C–D (eGene ID and symbol), E (tissue), F–G (original branch A and B classifications), I (mediation flag, retains numeric 1), L (original dual-branch consistency). |
| Table S3, `lnc-eQTL_eLncRNA_eGene` and `pc-eQTL_eGene_eLncRNA` | 3 | A (tissue), B–C (lead and original SNP IDs), D and F (cis and trans gene IDs), K (original BN classification), L–M (Spearman correlation and nominal P value), O–P (partial correlation and nominal P value), R (original BN/PCT classification). Branch A starts with the eLncRNA QTL and branch B starts with the eGene QTL. The legacy names are `lncQTL_eLncRNA_eGene` and `eQTL_eGene_eLncRNA`. |
| Table S5, `Tiered axes` | 4 | A–F (eLncRNA ID, symbol, chromosome, start, end and strand), G–L (the same fields for the eGene), M (tissue), O (matched cancer type), P (original expression correlation), BD (cancer-axis label), BE (evidence tier), BJ (direction-consistency tier), BK (consistency type). |

Preparation joins the tables by normalized tissue name and both gene IDs.
It assigns an `axis_id` to each of the 6,664 retained axes.

### Sample-level archives

| Input | Required contents |
| --- | --- |
| `TCGA_covariates.zip`, `GTEx_covariates.zip` | One headered TSV `.txt` member per tissue. The first column names the covariates and the remaining column headings contain sample IDs. Preparation transposes the tables. BRCA's continuous age field is `Age`. |
| `TCGA_tpm_lnc.zip`, `TCGA_tpm_pc.zip` | One headered TSV per tissue with gene IDs in the first column and TPM in sample columns. The two members for each tissue must have identical sample IDs and order. |
| `GTEx_tpm_1.zip`, `GTEx_tpm_2.zip`, `GTEx_tpm_3.zip` | Gzip-compressed GCT files by tissue. The header is on line 3 and the sample headings start with `GTEX-`. The second and third data columns contain the source Ensembl ID and gene symbol. TPM fields are numeric. The match to analysis gene IDs ignores the Ensembl version suffix. |
| `genotyped data_subset.zip` | Tissue-specific `.vcf.gz` members. Required fields are `CHROM`, `POS`, `ID`, `REF`, `ALT`, and sample names and calls from column 10 onward. `GT` is the first field of each sample call. Allele indices are summed and a call containing `.` is treated as missing. The VCF ID or `chr<CHROM>_<POS>_<REF>_<ALT>` is matched to the lead SNP. |

Keep the study archive member names because preparation uses them to identify
tissues.

### Cell composition, tumor characteristics and copy number

| Input | Required contents |
| --- | --- |
| `GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt` | TSV with `SAMPID` and `SMTSD` (sample ID and tissue). |
| `Data4_17.zip` | CSV members `Data4.csv`, `Data5.csv`, `Data6.csv`, `Data7.csv`, `Data8.csv`, `Data10.csv`, `Data11.csv`, `Data12.csv`, `Data13.csv`, `Data15.csv`, `Data16.csv`. Use `Input.Sample` to identify samples. Include `P.value`, which is dropped. Other columns contain numeric cell composition estimates. |
| `TCGA_ESTIMATE_scores.csv` | `Patient_ID`, `StromalScore`, `ImmuneScore` for preparation. Copy number mapping uses `Patient_ID`. |
| `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` | TSV with `call status`, `array`, `purity`. Retains `called` records of sample type `01` and takes the patient ID from `array`. |
| `TCGASubtype.20170308.tsv` | `pan.samplesID` (patient ID or type `01` sample barcode) and `Subtype_mRNA` (mRNA subtype). |
| `TCGA_mastercalls.abs_segtabs.fixed.txt.zip` | The first ZIP member is a TSV with `Sample`, `Chromosome`, `Start`, `End`, and `Modal_Total_CN`. `Sample` contains the patient ID and sample type. The analysis retains `01` and treats both segment endpoints as inclusive. |
| `hg38ToHg19.over.chain.gz` | Gzip-compressed hg38-to-hg19 chain. Counting the `chain` token as field 1, fields 3 and 6 identify the hg38 chromosome and start. Fields 8–11 identify the hg19 chromosome, chromosome length, strand and start. Block rows include alignment length and, on three-field rows, gaps on both sides. |

## Prepared inputs and statistical outputs

| File | Required fields and source |
| --- | --- |
| `gene_coordinates_hg38.tsv` | Preparation writes `gene`, `chrom`, `start`, `end`, `strand`, `symbol`. Copy number mapping reads all except `symbol`. Chromosomes omit `chr`. Coordinates are 1-based, with `start` as the positive-strand TSS and `end` as the negative-strand TSS. |
| `original_axes.tsv` | Preparation writes `axis_id`, `key`, `L`, `E`, and additional annotations. COLCA1 also uses `tissue`, `L_symbol`, and `E_symbol`. The `original_A`, `original_B`, and `original_dual_consistent` annotations are passed through to the report. |
| `original_trios.tsv` | Preparation writes `axis_id`, `key`, `branch` (`A` or `B`), `SNP`, `original_SNP`, and additional annotations. Keep one row per axis and branch. `original_SNP` also aids the VCF match during preparation. |
| `original_tiers.tsv` | Preparation writes `axis_id`, `L`, `E`, `cancer`, `cancer_axis`, `evidence_tier`, `direction_tier`, `original_pair_rho`, and consistency annotations. COLCA1 filters by `L` and `direction_tier`, then takes the target IDs from `E`. |
| `<tissue>.expr.npz` | Preparation writes `X` (gene-by-sample TPM), `genes`, `samples`, `symbols`, and GTEx `source_gene_ids`. Inference and COLCA1 use `X`, `genes`, and `samples`. The transverse-colon cache must include COLCA1, POU2AF2, POU2AF3, and eight target genes. |
| `<tissue>.geno.npz` | Preparation writes `G` (SNP-by-sample dosage), `snps`, and `samples`. |
| `<tissue>.cov.tsv` | Preparation writes sample ID as the first field and one column per original covariate. Numeric columns are used as numeric values and categorical columns are expanded as indicators. BRCA `Age` is numeric. |
| `<tissue>.cells.tsv` | Preparation writes donor ID as the first field, followed by numeric cell estimates with a `cell_` prefix. Tissues without the file cannot be assessed with cell composition adjustment. |
| `tcga.extra.tsv`, `tcga.subtypes.tsv` | Preparation writes patient IDs as the index. The extra covariates are `StromalScore`, `ImmuneScore`, and `ABSOLUTE_purity`. The subtype file has one data column containing the mRNA subtype. |
| `tcga.cna.tsv.gz` | Copy number mapping writes patient IDs as the index and analysis gene IDs as column names. The values are raw copy numbers. Inference applies `log2(1 + copy number)`. |
| `<tissue>.bn.meta.tsv` | Inference writes `axis_id`, `key`, `branch`, `model`, `n`, `covariate_rank`, `rho`, `p`, `partial_rho`, `partial_p`, `cis_QTL_r`. The R scorer uses `n` to read the matching binary record. |
| `<tissue>.bn.bin` | Inference writes little-endian 64-bit floats in metadata order. Each record has `n` standardized genotypes, `n` cis expression residuals, and `n` trans expression residuals. |
| `<tissue>.branches.tsv` | The R scorer appends `bge_m1`, `bge_m2`, `bge_m3`, `posterior_m1`, `posterior_m2`, and `posterior_m3` to the BN metadata. Summarization uses the branch labels, sample sizes, correlation and PCT fields, and posterior probabilities grouped by `axis_id` and `model`. |
| `<tissue>.unavailable.tsv` | Inference writes `axis_id`, `key`, `reason`. Summarization uses the reason, when present, to explain why the M0 model cannot be assessed. |

Matrices must follow their feature and sample arrays. Sample joins use TCGA
patient IDs and GTEx donor IDs. The prepared GTEx expression columns retain
sample IDs, which inference and COLCA1 map to donors.

## Report inputs

The five result tables may come from the statistical workflow or a companion
result directory. Preserve the column order for workbook export.

| File | Required fields |
| --- | --- |
| `summary.tsv` | `group`, `model`, `baseline`, `original_axes`, `assessable_axes`, `baseline_L_to_E`, `adjusted_L_to_E`, `retained_L_to_E`, `retention_rate`, `flipped_to_E_to_L`, `changed_to_independent`, `changed_to_conflict`, `lost_PCT`, `original_axes_adjusted_L_to_E`. |
| `axis_results.tsv` | `Index`, original axis fields, `dataset`, `unassessable_reason`, and a classification, `<model>_n` and `<model>_rho` for each model (`M0`, `M1`, `M2`, `M0s`, `M3`). The report drops `Index`. |
| `branch_results.tsv.gz` | Combined per-tissue BN and PCT branch results with the `<tissue>.branches.tsv` schema above. |
| `tier_retention.tsv` | `dataset`, `model`, `annotation`, `tier`, `original_unique_axes`, `assessable_unique_axes`, `baseline_unique_axes`, `retained_unique_axes`, `retention_rate`, `retained_with_tier_downgrade`. |
| `COLCA1_results.tsv` | `axis_id`, `tissue`, `eGene`, `eGene_symbol`, `SNP`, `model`, `predictor`, `n`, `beta`, `CI_lower`, `CI_upper`, `P`, `residual_df`, `BH_q`. |

The report expects 6,664 axis rows and 19,176 branch-model rows.
`prepare_report.py` writes `workbook_data.json` with six tables (`Tissues`,
`Summary`, `Axes`, `Branches`, `Tiers`, `COLCA1`), each with `columns` and
`data` arrays. Missing entries are JSON `null`. The workbook orders the
sheets as `Summary`, `Tissues`, `Axes`, `Branches`, `Tiers`, `COLCA1`,
`Methods`. Tabular data begin at B6. Formatting also reads
`set_default_font.py` from the spreadsheet tools directory, and reconciliation
checks the workbook's values against the JSON.

## Companion result commands

| Command | Required inputs |
| --- | --- |
| `run_final.py verify` | `SHA256.json`, mapping release-relative paths to SHA-256 digests, the files it lists, and `results/axis_results.tsv` with `key` and `M0` for the BRCA checks. |
| `run_final.py aggregate` | The three `original_*.tsv` files, per-tissue branch results, and any per-tissue unavailable-axis tables, using the schemas above. |
| `run_final.py rerun-brca` | The same companion results and a cache with `brca.expr.npz`, `brca.geno.npz`, `brca.cov.tsv`, `tcga.cna.tsv.gz`, `tcga.extra.tsv`, and `tcga.subtypes.tsv`. BRCA's `Age` field must be numeric or blank. |
