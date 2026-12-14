# Additional confounder-adjustment sensitivity analyses

Source release: 2026-12-04, including continuous Age encoding for BRCA.
This archive contains the final analysis, reporting and verification code.
Study inputs, participant-level data and generated results are supplied
separately through the study's data and results releases.

## Environment

Use Python 3.12 with python -m pip install -r requirements.txt.
The recorded BN runtime used R 4.6.1 and bnlearn 5.2.1. Install bnlearn
in the standard R library or set CONFOUND_R_LIBRARY to its library directory.
Set CONFOUND_RSCRIPT to the Rscript executable if it is not on PATH.
The Excel reporting tools additionally use @oai/artifact-tool and lxml.
format_results.py expects CONFOUND_SPREADSHEET_TOOLS to point to the bundled
spreadsheets/container_tools directory. These tools are not needed to run
the statistical scripts.

## Inputs and analysis

Configure CONFOUND_INPUT_DIR for the study input directory and
CONFOUND_ADDITIONAL_FILES for the folder containing the Table S3 and S5
workbooks. The defaults are inputs/ and inputs/additional_files/.
Keep the original input filenames and subdirectories expected by prepare.py
and cna.py. Consult those scripts for the data and reference files required
by each step, including expression and genotype inputs and clinical covariates.

Use a fresh working copy for analysis. Create cache/ and results/ before
running the preparation scripts. cna.py also requires the
hg38ToHg19.over.chain.gz file in cache/. The statistical entry points are:

    python code/prepare.py
    python code/cna.py
    python code/infer.py
    python code/summarize.py
    python code/colca.py

The statistical scripts retain the original processing and inference logic.
Only the default locations of study inputs and Rscript were changed for
release. The retained baseline was reconstructed from TPM inputs.
This archive covers the additional-confounder analysis.

## Reusing the final result files

run_final.py provides verify, aggregate, and rerun-brca entry points.
To use these with the archived results, place the companion results/ folder
at the archive root. The verify command should be run from the original
full-result release directory, which contains that release's SHA256.json.
For aggregate or rerun-brca, pass --output-dir pointing to a new directory.

    python code/run_final.py aggregate --output-dir NEW_SUMMARY_DIR
    python code/run_final.py rerun-brca --cache-dir CACHE_DIR --output-dir NEW_BRCA_DIR

The second command only reruns the corrected BRCA models. The cache must
contain brca.expr.npz, brca.geno.npz, brca.cov.tsv, tcga.cna.tsv.gz,
tcga.extra.tsv and tcga.subtypes.tsv. Run python code/run_final.py --help
for the runtime and path options.

## Code map

prepare.py and cna.py prepare data and local CNA covariates.
infer.py and score_bn.R fit the sensitivity models and BN scores.
summarize.py aggregates classifications and retention estimates.
colca.py runs the COLCA1 conditional regression.
prepare_report.py, build_results.mjs and format_results.py build the report.
verify_release.py checks the workbook against the typed report data and requires
the companion workbook_data.json and deliverables/confound_results_final.xlsx.
run_final.py orchestrates verification, summary regeneration and BRCA reproduction.
