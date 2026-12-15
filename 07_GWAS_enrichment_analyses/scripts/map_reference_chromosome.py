"""Map reference SNPs and write the optional unknown-mapping annotation."""

from workflow import analysis, rule_args


args = rule_args(snakemake)
chrom = int(snakemake.wildcards.chrom)
mapping, signature = analysis.reference_map(args, chrom)
if args.unmapped_reference == "separate":
    analysis.write_unknown_annotation(args, chrom, mapping, signature)
