"""Fit the selected S-LDSC models for one tissue and GWAS."""

from pathlib import Path

from workflow import analysis, finish_fit, rule_args


args = rule_args(snakemake)
args.ldsc_python = str(snakemake.input.python)
args.ldsc = Path(snakemake.input.ldsc[0])
args.baseline = Path(snakemake.params.baseline)
args.weights = Path(snakemake.params.weights)
args.frq = Path(snakemake.params.frequency)
sample = snakemake.wildcards
status = analysis.sldsc_context(args, sample.dataset, sample.tissue, sample.gwas)
finish_fit(args, status, snakemake.output.completion, "S-LDSC")
