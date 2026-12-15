"""Record the selected tissue and GWAS combinations before preparing inputs."""

from pathlib import Path

from workflow import analysis, rule_args


args = rule_args(snakemake, stage="prepare")
_, _, tasks = analysis.select_contexts(args)
if not tasks:
    raise ValueError("The selection contains no tissue and GWAS combinations")

# The original manifest remains available to check the selection on subsequent runs.
manifest = args.output / "manifest.tsv"
if manifest.exists() and analysis.common.read_tsv(manifest) != tasks:
    raise ValueError("Run from a separate workflow directory when changing the tissue or GWAS selection")

analysis.write_analysis_config(args)
analysis.common.write_tsv(manifest, tasks)
analysis.common.write_tsv(Path(snakemake.output.selection), tasks)
