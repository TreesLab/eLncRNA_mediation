"""Collect fits and check that every selected model has a usable status."""

from pathlib import Path

from workflow import analysis, rule_args


tasks = analysis.common.read_tsv(Path(snakemake.input.selection))
states = analysis.collect(rule_args(snakemake), tasks)
invalid = [state for state in states if state["status"] not in {"ok", "not_identifiable"}]
if invalid:
    first = invalid[0]
    raise RuntimeError(
        f"Could not summarize {len(invalid)} model results. First issue: "
        f"{first['tool']}/{first['GWAS']}/{first['dataset']}/{first['tissue']}/{first['model']} "
        f"({first['status']}: {first['message']})"
    )
