# Simulation-based assessment of unequal lncRNA/PCG detection power

## Run the study

Open a shell in this analysis directory, alongside the `Snakefile`. The
extracted `power_imbalance_code_data/` directory must be present. It includes
the reference genotype panel, frozen study plans, and analysis code.
Install Snakemake and start Docker with support for `linux/amd64` containers.
The first build requires internet access.

Prepare the [vendor dependencies](power_imbalance_code_data/benchmark/VENDOR.md) before building the image.

```sh
docker build --platform linux/amd64 -t elncrna-benchmark:20261111 power_imbalance_code_data/benchmark
snakemake --cores 2
```

The default target runs both studies and writes to `reproduced_results/`.
Choose an individual target to run one study, check one paired repetition,
or audit the completed studies:

```sh
snakemake --cores 2 primary
snakemake --cores 2 background_sensitivity
snakemake --cores 2 profile --config output_dir=profile_results
snakemake --cores 2 audit
```

To use a different output directory, edit [config.yaml](config.yaml) or set
`--config output_dir=my_results`. Start with a fresh directory when switching from the legacy runner or changing inputs.
To resume after interruption, repeat the same command and output setting with
`--rerun-incomplete`. Keep the hidden `.work/` directory to retain QTL
permutation checkpoints. Verified archives are stored in each study's
`archives/` directory. Allow space for all retained archives and active
datasets. QTL discovery requires at least 10 GiB of free workspace when each
job starts and requests two cores. Increase parallelism according to
available memory and disk space.

## Study design

Each repetition contains 350 individuals and 30 candidate lncRNA–protein-coding
gene pairs: ten forward-mediated pairs, ten reverse-mediated pairs, and ten
pairs with shared genetic effects and no transcript mediation. Three paired
conditions use the same latent data. The lncRNA and protein-coding gene
measurement reliabilities are respectively 0.9/0.9, 0.5/0.9, and 0.9/0.5.
These are prespecified simulation settings. The `primary` target runs 100
paired repetitions with 2,000 background transcripts. The
`background_sensitivity` target runs 10 paired repetitions with 5,000
background transcripts.
The `profile` target processes only the first primary repetition, with all three
conditions.

## Workflow and inputs

| Rule | Required inputs and outputs |
| --- | --- |
| `prepare_study` | Reads the supplied stage plan, benchmark settings, reference VCF and SNP annotation. Checks the software environment and writes the validated plan and environment record. |
| `simulate_condition` | Uses the validated plan and reference genotype files to write simulated genotypes, expression, candidate IDs and ground-truth tables for one condition. |
| `discover_qtls` | Reads the simulated genotype VCF and the two adjusted expression BEDs. Produces significant cis-QTL records and the A and B trio tables. |
| `predict_regulation` | Reads observed expression, genotypes, candidate IDs and the QTL and trio files. Writes pair-level predictions. |
| `score_condition` | Reads predictions, simulated genotypes and candidate ground truth. Writes the joined scoring table and dataset completion record. |
| `verify_and_archive_pair` | Uses outputs from all three conditions. Checks the equality of latent inputs and the unchanged transcript class's cis-QTL records, verifies all archive members, and writes the archive, index, and calibration, impact and measurement-audit TSVs. |
| `summarize_power_study` | Reads all archived repetitions and their three metrics TSVs for one study. Produces QTL detection and direction metrics, paired contrasts, pooled accuracy and 4,000-resample bootstrap intervals. |
| `audit` | Reads both studies' completion records, summaries, archive indices and archives. Checks the paired results and compares candidate expression matrices across background sizes. |

### File formats and required fields

Paths below are relative to `power_imbalance_code_data/` for supplied
inputs, or to one condition's working directory for generated files.

| File | Required fields or structure |
| --- | --- |
| `plans/<stage>/STUDY_PLAN.json`, `benchmark/config.yaml` | The frozen plan supplies `purpose`, `repetitions`, `conditions` and `configuration`. The benchmark settings supply the genotype, simulation, QTL and benchmark sections used by the study configuration. |
| `reference/reference.GRCh38.vcf.gz` | GRCh38 VCF with unique sample and variant IDs and biallelic SNPs with diploid `GT` hard calls. Missing variant IDs are represented by chromosome, position and alleles for the annotation join. |
| `reference/reference.snps.tsv` | `snp_id` and `region_id`, with one annotation row per SNP identifier. |
| `data/genotypes.vcf`, expression BEDs and expression TSVs | Simulated VCF uses the same genotype format. BEDs have `#chr`, `start`, `end`, `pid`, `gid`, `strand` and sample columns. Expression TSVs start with `pid`, followed by the same sample IDs. |
| `data/candidates.tsv`, `data/ground_truth.tsv` | Both identify pairs by `eLncRNA` and `eGene`. Scoring also uses `scenario`, `case`, `truth_direction`, `causal_snps_L` and `causal_snps_E` from the truth table. |
| `data/background_ground_truth.tsv`, `data/measurement_audit.tsv` | Background calibration uses `gene_id`, `kind` and `genetic_effect_present`. Measurement summaries use `pid`, `kind`, `target_reliability`, `latent_variance`, `realized_error_variance` and `realized_variance_component_reliability`. |
| `data/covariates.tsv` and `data/expression_sem.tsv` | Paired checks compare the files' bytes across conditions. The covariate matrix starts with `id`, then sample columns. The latent expression matrix starts with `pid`, then sample columns. The archive also retains `expression_observed.tsv` for the background-size audit. |
| `qtl_0.05/{A,B}.trios.tsv` and `*.cis.significant.txt` | Trio TSVs use `var_id`, `phe_id_cis` and `phe_id_trans`. Significant cis files use the original 16-field QTLtools layout, with transcript ID in field 1 and variant ID in field 8. |
| `predictions.tsv` and `predictions_with_truth_FOR_SCORING_ONLY.tsv` | Predictions identify `eLncRNA`, `eGene`, `method` and `prediction`. Scoring and calibration also use `eligible`, `qtl_detected_L`, `qtl_detected_E`, `branches_constructed`, `branches_passing_pct`, `branch_A_snp`, `branch_B_snp` and `complementary_state`. The joined table adds the truth fields. |
| `replicate_metrics/repNNN.{calibration,impact,audit}.tsv` | All include `repetition`, `condition` and `background_transcripts`. Calibration groups by `population`, `case` and `kind` and uses `qtl_detection_rate` and `null_detection_rate`. Impact groups by `case` and `method` and uses branch fractions, direction rates, and `n_candidates`, `directional_calls`, `correct_direction`, `wrong_direction` and `false_mediation` for pooled accuracy. The audit table carries the grouped measurement-reliability summaries. |
| `archive_index/repNNN.json`, `archives/repNNN.tar.zst` | The index includes archive name, byte size, SHA-256, member checksums, validation and pairing records. The audit reads the candidates and latent, observed, normalized and adjusted expression matrices from the archive. |

## Results

Each study writes `RUN_COMPLETED.json`, `AGGREGATION_VERIFIED.json`,
`power_calibration.tsv`, `power_impact.tsv`, paired differences, and their
repetition-level tables to its own output directory. The final audit writes
`reproducibility/FINAL_VALIDATION.json` and the background-candidate
matrix checks.

Open [`power_imbalance_results.xlsx`](power_imbalance_results.xlsx) at
**Full Summary** for the supplied results. The root `Snakefile` is the
entry point for this study. The nested `benchmark/Snakefile` is the
general benchmark workflow and uses its example configuration by default.
