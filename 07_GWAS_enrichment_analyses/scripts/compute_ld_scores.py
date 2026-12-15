"""Run LDSC for one chromosome and annotation."""

from pathlib import Path

from workflow import analysis, rule_args


args = rule_args(snakemake)
args.ldsc_python = str(snakemake.input.python)
args.ldsc = Path(snakemake.input.ldsc[0])
args.bfile = Path(snakemake.params.bfile)
args.print_snps = Path(snakemake.params.print_snps)
dataset, tissue, kind = snakemake.params.annotation
status = analysis.ldscore_job(args, dataset, tissue, kind, int(snakemake.wildcards.chrom))
if status == "failed":
    raise RuntimeError("LD score calculation failed. See console.log under ldscore_jobs/.")
