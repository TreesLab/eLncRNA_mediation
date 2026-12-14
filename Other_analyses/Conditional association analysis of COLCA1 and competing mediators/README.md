# Conditional association analysis of COLCA1 and competing mediators

This package contains the code for the GTEx transverse-colon analysis of
COLCA1, POU2AF2 and POU2AF3 in the 2026-12-04 final results release.
The analysis entry point, code/colca.py, is unchanged from that release.
code/infer.py and code/prepare.py provide its shared normalization, covariate
design, residualization and sample-ID helpers. Local input-path defaults were
made portable in the two shared scripts.

## Run with prepared inputs

Use Python 3.12 and install the recorded package versions:

    python -m pip install -r requirements.txt

In a fresh working directory, place the prepared study files under these
relative paths:

    cache/colontransverse.expr.npz
    cache/colontransverse.geno.npz
    cache/colontransverse.cov.tsv
    cache/colontransverse.cells.tsv
    results/original_axes.tsv
    results/original_trios.tsv
    results/original_tiers.tsv

The cache inputs provide expression, lead-QTL genotypes, original covariates,
and GTEx tissue-specific cell composition. The three tables identify the
reported axes, the branch-A lead QTL, and the Tier 2-1 target set. The archive
does not include participant-level data, prepared inputs or result tables.

    python code/colca.py

This command writes results/COLCA1_results.tsv and
results/COLCA1_diagnostics.tsv. It uses Python only. There is no R or BN scoring
step in this analysis.

## Models and outputs

For each of eight downstream eGenes, the script fits a COLCA1 model with the
original covariates and lead QTL, a COLCA1 model that also adjusts for cell
composition, and a joint model with COLCA1, POU2AF2 and POU2AF3 with the same
additional adjustment. All three models for a target use the same complete
cases. The output records standardized coefficients, HC3 confidence
intervals and P values, with BH adjustment within each model across the
coefficients tested for that model. The diagnostics report partial
correlations among the candidate mediators and the joint predictor
condition number.
