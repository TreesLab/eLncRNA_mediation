"""Fit the selected fgwas models for one tissue and GWAS."""

from workflow import analysis, finish_fit, rule_args


args = rule_args(snakemake)
args.fgwas = str(snakemake.input.fgwas)
sample = snakemake.wildcards
status = analysis.fgwas_context(args, sample.dataset, sample.tissue, sample.gwas)
finish_fit(args, status, snakemake.output.completion, "fgwas")
