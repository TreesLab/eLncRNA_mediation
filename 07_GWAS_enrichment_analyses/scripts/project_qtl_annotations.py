"""Project tissue QTL positions onto SNPs in the S-LDSC reference."""

from workflow import analysis, rule_args


analysis.project_annotations(
    rule_args(snakemake), [(snakemake.wildcards.dataset, snakemake.wildcards.tissue)],
    write_unknown=False,
)
