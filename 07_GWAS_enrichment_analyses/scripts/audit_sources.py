"""Audit the original analysis commands and, when enabled, Table S2."""

from workflow import analysis, rule_args


analysis.audit(rule_args(snakemake, stage="audit"))
