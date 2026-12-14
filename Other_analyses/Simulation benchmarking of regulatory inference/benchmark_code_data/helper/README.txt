FIVE-METHOD SIMULATION BENCHMARK
Reviewer 2, Point 4

MAIN FILES
method_benchmark_results.xlsx: English result tables, 95% intervals, replicate
counts, QTL diagnostics and the complete study design. Start with Summary.
method_benchmark_code_data.zip: this executable source/reference package.
These two files are the submission/shareable deliverables. The large raw archive
directory retained on the analysis machine does not need to be uploaded.

WHAT WAS COMPARED
BN alone, BN plus PCT, the full complementary-trio framework, a Spearman/BH
association baseline, and official MRPC-LOND. MRPC is the relevant eQTL-anchored
network method used by Kvamme et al. (2025), Genetics, iyaf064,
https://doi.org/10.1093/genetics/iyaf064
Full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC12135172/
This package uses MRPC 3.2.0, whereas that paper used 3.0.0. It does not claim to
replicate the paper's complete GTEx analysis or its PrC screening pipeline.

FROZEN DESIGN
100 independently seeded datasets, N=350, 130 candidate pairs per dataset:
13 structural scenarios x 10 pairs. Each of low LD, high LD, pleiotropy and
confounding includes forward mediation, reverse mediation and a nonmediation
control. An independent-null scenario is included. The exact machine-readable
protocol is STUDY_PLAN.json; the complete executable configuration is
benchmark/bench/reviewer_benchmark.py:configuration(). The base config.yaml is
the inherited technical fixture configuration and is NOT the production protocol.

All five methods see the same prespecified candidate-pair universe. The four
directional methods use the same original discovered QTL trios. Association is
tested over all 130 candidates without a QTL gate and does not infer direction.
Candidates without a discovered QTL or a direction call remain in evaluation
denominators. Truth is joined only after observed-data predictions are written.

The public GRCh38 European genotype reference (503 people, 2,400 SNPs, 24 windows
across 22 autosomes) is included, with provenance and checksums. N=350 people
are sampled without replacement within each dataset. Datasets can reuse people
and loci from the reference. Inference never receives the latent confounder U.
The original cis/trans permutation settings, BGe selection, PCT and complementary
consistency rules are retained. See Study Design in the workbook for coefficients,
measured covariates, expression preprocessing and method-specific branch rules.
Full denotes regulatory-axis inference through complementary-trio consistency.
Downstream GWAS annotations and disease-evidence tiers are outside this benchmark.

HOW TO READ FALSE DISCOVERIES AND DIRECTION ACCURACY
Structural-edge FDR is the mean of 100 per-dataset false discovery proportions:
  noncausal calls / max(all calls, 1).
Directional FDR additionally counts incorrectly oriented true mediated edges:
  (noncausal calls + wrong-direction calls) / max(all calls, 1).
A dataset with no calls contributes FDP=0, not an excluded observation.
Orientation accuracy is pooled correct directions / directed calls ON TRULY
MEDIATED PAIRS. Null calls have no true direction and are evaluated separately.
Correct-direction sensitivity uses ALL truly mediated pairs, including failures.
Directional precision includes all calls, including null errors, in its denominator.
All direction metrics are NA for Association. Undefined ratios are NA, not zero.

Association calls in nonmediation controls can be genuine marginal associations
created by LD, pleiotropy or confounding. Its structural-edge FDP therefore measures
noncausal REGULATORY PROXIES, not false statistical associations. Statistical-
association FDR is separately provided and counts independent-null calls only.
BH adjustment is applied across all 130 candidates. A subset-specific FDR need
not equal the nominal 0.05 threshold. Mean directional FDR is not generally one
minus pooled directional precision because dataset call counts differ.

Uncertainty: 4,000 whole-dataset cluster bootstrap samples. Shared resampled IDs
across methods within each stratum preserve the paired design. Boundary zero
errors and zero-width bootstrap intervals do not prove population error rates zero.
Grouped FDR depends on the prespecified artificial case mixture (8 mediated and
5 nonmediated cases). Results are controlled local-locus simulations at one sample
size and threshold set, not estimates of real GTEx/TCGA axis-level error rates.
The original trans --window 1 bp setting permits local genes; this is not a distant-
trans or genome-wide network benchmark. No claim of nominal causal-axis FDR control
or universal superiority of the full framework is made.

REPRODUCE THE NUMERIC ANALYSIS
Requires Docker with Linux containers, an internet connection for the first image
build, at least 16 GB available container RAM and about 45 GB free disk. Six workers
use up to ten CPU cores. Reduce --workers if needed; this changes scheduling only.
The full permutation run may take approximately 1-2 hours on the analysis machine;
other machines may differ. No commercial runtime is required for numerical results.

1. Extract this archive and open a shell in the extracted package root.
2. Build the exact locked environment:
   docker build -t elncrna-benchmark:20261111 benchmark
3. Run the 30 tests (Linux shell, package root):
   docker run --rm --entrypoint python \
     -v "$PWD/benchmark:/opt/benchmark" \
     elncrna-benchmark:20261111 -m pytest tests -q
4. Create an empty output directory, then run:
   mkdir -p reproduced_results
   docker run --rm --cpus 10 --memory 16g \
     -e PYTHONPATH=/opt/benchmark -e OPENBLAS_NUM_THREADS=1 \
     -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
     -v "$PWD/benchmark:/opt/benchmark" \
     -v "$PWD/helper:/helper:ro" -v "$PWD/reference:/reference:ro" \
     -v "$PWD/reproduced_results:/deliver" \
     -v elncrna-method-reproduction:/scratch \
     --entrypoint python elncrna-benchmark:20261111 \
     /helper/run_native.py --workers 6
5. Reuse exactly the same mounts to run /helper/audit_final.py instead of
   /helper/run_native.py --workers 6. Then run /helper/prepare_report.py if desired.
   The final independent audit expects all 100 datasets and validates raw archive
   checksums, selected structural inputs, classifications and aggregate results.
   The audit_aggregation.py helper separately verifies edge cases with known counts.

Windows PowerShell alternative after building the image:
  & ./helper/run_analysis.ps1 -ProjectRoot (Get-Location).Path \
      -OutputRoot 'D:/your_chosen_output' -Workers 6
The backslash above represents a displayed continuation; put the command on one
line in PowerShell, or use PowerShell's backtick continuation character.

Resume after interruption by repeating the same run command and mounts. Completed
datasets and per-permutation checkpoints are content-bound. The runner refuses
changed configurations. Every raw dataset is losslessly compressed and all archive
members are byte-verified before its owned native scratch directory is removed.
Original results are retained on the mounted output disk. Do not delete the Docker
scratch volume until an interrupted run has resumed or you no longer need it.

NUMERICAL OUTPUTS
results/replicate_results.tsv: 6,500 replicate-case-method rows, including counts.
results/qtl_detection_replicates.tsv: 2,600 replicate-case-transcript-class rows.
results/statistics.tsv: 900 case/group-method-metric point estimates and intervals.
results/counts.tsv: 90 case/group-method aggregate count rows.
results/five_method_pair_predictions.tsv: 65,000 observed-data method predictions.
results/ground_truth_pairs.tsv: 13,000 structural ground-truth pair records.
To verify scoring quickly without repeating QTL discovery, mount this extracted
package at /deliver and run /helper/rescore_tables.py /deliver in the same Docker
environment. This rebuilds all replicate counts and summaries from pair tables.
STUDY_PLAN.json: immutable protocol, seeds, reference hash and eligibility rules.
RUN_COMPLETED.json: emitted only after 100 datasets and final aggregation complete.
reproducibility/: test report, environment, independent audit and aggregation checks.
reproducibility/raw_archive_inventory.tsv: per-dataset raw-archive checksums,
sizes, analytical signatures and verification status. Detailed raw member manifests
and the large tar.zst files remain on the analysis machine; both are regenerated
by the included runner from the included inputs.

WORKBOOK GENERATION
The numerical TSVs are authoritative and can be analyzed with ordinary Python/R.
helper/prepare_report.py prepares English typed workbook tables.
helper/build_workbook.mjs formats the workbook using @oai/artifact-tool. That
optional presentation step requires the Codex bundled artifact-tool runtime and
is not required to reproduce any numerical inference, scoring or uncertainty.
helper/verify_workbook.py checks exported cells and types against the typed payload.

SOURCE AND SOFTWARE
Original framework: https://github.com/TreesLab/eLncRNA_mediation
Original commit 507be82477080a2919467260f56500b0f50caf8b.
QTLtools 1.3.1, bnlearn 4.9, ppcor 1.1, MRPC 3.2.0. Complete locked dependencies
and immutable base Docker image digests are in benchmark/Dockerfile and environment
lock files. SOURCE_MAPPING.tsv and source_manifest.json identify reused original
procedures. The focused extension adds symmetric reverse-direction pleiotropy,
the frozen 13-case study and the common-candidate association comparator. Existing
power-imbalance and real-data threshold sensitivity analyses were not modified.

PACKAGE INTEGRITY
MANIFEST.sha256.json lists SHA-256 for every bundled file except the manifest itself.
The package builder verifies every ZIP entry after writing the archive. Validation
records describe checks actually performed; they do not establish real-axis error
rates or guarantee a reviewer will accept the manuscript.
