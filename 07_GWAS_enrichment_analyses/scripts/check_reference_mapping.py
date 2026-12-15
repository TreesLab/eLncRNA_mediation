"""Record whether the reference needs an unknown-mapping covariate."""

from pathlib import Path

from workflow import analysis, rule_args


args = rule_args(snakemake)
analysis.common.write_json(
    Path(snakemake.output.mapping), {"has_unknown": analysis.has_unknown_reference(args)}
)
