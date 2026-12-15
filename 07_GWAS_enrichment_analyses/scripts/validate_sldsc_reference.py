"""Check the baseline reference once before fitting S-LDSC models."""

from pathlib import Path

from workflow import analysis


columns, fingerprints = analysis.common.check_prefix(Path(snakemake.params.baseline))
analysis.common.write_json(
    Path(snakemake.output.validation), {"columns": columns, "baseline": fingerprints}
)
