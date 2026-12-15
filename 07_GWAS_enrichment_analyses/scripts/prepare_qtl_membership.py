"""Collect GRCh38 QTL positions for one dataset and tissue."""

from workflow import analysis, rule_args


analysis.membership(rule_args(snakemake), snakemake.wildcards.dataset, snakemake.wildcards.tissue)
