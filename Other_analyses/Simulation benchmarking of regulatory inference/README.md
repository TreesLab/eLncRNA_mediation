# Simulation benchmarking of regulatory inference

## Run the benchmark

Open a shell in this analysis directory, alongside this README and the
`Snakefile`. The extracted `benchmark_code_data/` directory must be present.
It includes the benchmark code and the 1000 Genomes Project GRCh38 European
reference panel. The runner reads `reference.GRCh38.vcf.gz` and
`reference.snps.tsv` from `benchmark_code_data/reference/`.

Install Snakemake on the host and start Docker with support for
`linux/amd64` containers. The first image build needs internet access.
Allow 16 GB of memory for the documented two-core run and approximately
45 GB of free space on the output filesystem for results and scratch data.

Prepare the [vendor dependencies](benchmark_code_data/benchmark/VENDOR.md) before building the image.

```sh
docker build --platform linux/amd64 -t elncrna-benchmark:20261111 benchmark_code_data/benchmark
snakemake --cores 2 --dry-run
snakemake --cores 2
```

The default output directory is `reproduced_results/`. For the first
staged run, choose a fresh directory if it already contains results from the
original runner. Use `profile` to run just the first dataset with the same
simulation and inference settings as the full benchmark:

```sh
snakemake --cores 2 profile --config output_dir=profile_results
```

Use `--cores` to set the total CPU allocation. Each QTL discovery job
requests two cores. Increase concurrency only when the host has enough
memory and disk space for multiple datasets. To choose a different output
directory, edit [config.yaml](config.yaml) or set `--config output_dir=my_results`.

After an interruption, repeat the command with the same output directory
and add `--rerun-incomplete`. Keep the output directory and its hidden
`.work/` folder so the QTL stage can reuse completed permutation
checkpoints. Completed replicate archives remain under `raw/archives/`.

## Workflow and outputs

The root `Snakefile` specifies the following stages in the pinned Docker
environment. The four dataset-level stages run for each of 100 independently
seeded datasets.

| Rule | Inputs and outputs |
| --- | --- |
| `prepare_study` | Checks the reference inputs, frozen study settings, and installed tools. Writes the study plan and environment record. |
| `simulate_dataset` | Uses the reference genotypes and the dataset seed to generate observed genotypes and expression for 350 individuals, 130 candidate pairs across 13 scenarios, and the ground-truth table. |
| `discover_qtls` | Uses simulated genotypes and adjusted expression to discover cis and trans QTLs. Writes the significant cis QTLs and the two complementary trio tables. |
| `predict_regulation` | Uses observed data and the QTL results to produce predictions from BN, BN + PCT, the full complementary-trio framework, Spearman association with BH correction, and MRPC-LOND. |
| `score_and_archive_dataset` | Compares predictions with ground truth. Writes per-dataset scores and QTL detection counts, then verifies the raw archive before releasing the working files. |
| `summarize_benchmark` | Uses the 100 completed datasets to produce counts, rates and bootstrap confidence intervals. |
| `audit` | Checks the archived data, rebuilds the pair-level predictions and ground-truth tables, and verifies the aggregate results. |

Each stage calls the existing analysis functions through
[`run_stage.py`](benchmark_code_data/helper/run_stage.py). The nested
`benchmark/Snakefile` and `benchmark/run_benchmark.sh` run the general
benchmark CLI with its example configuration by default.

The primary run writes `RUN_COMPLETED.json` and four tables under
`results/`: `replicate_results.tsv`, `qtl_detection_replicates.tsv`,
`statistics.tsv`, and `counts.tsv`. It also retains per-dataset archives
for auditing.

Run the independent audit with the same output directory:

```sh
snakemake --cores 2 audit
```

For a custom directory, append `--config output_dir=my_results`. If the
primary outputs are missing, Snakemake runs the benchmark first. The audit
rechecks the per-dataset archives, rebuilds the prediction and ground-truth
tables under `results/`, checks the aggregate statistics, and writes
`reproducibility/FINAL_INDEPENDENT_AUDIT.json`.

To explore the supplied results, open
[`benchmark_results.xlsx`](benchmark_results.xlsx) at the **Summary**
worksheet. For the frozen simulation design, reference provenance and
optional Excel generation, see the
[package documentation](benchmark_code_data/README.txt).
