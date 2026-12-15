"""Harmonize and sort a GWAS for reuse across fgwas fits."""

from workflow import analysis, rule_args


analysis.sorted_gwas(rule_args(snakemake), snakemake.wildcards.gwas)
