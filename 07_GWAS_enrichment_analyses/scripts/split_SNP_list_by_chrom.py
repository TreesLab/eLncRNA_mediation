import pandas as pd


LD_bim = pd.read_csv(
    snakemake.input.LD_bim,
    sep='\t',
    dtype='object',
    header=None,
    usecols=[1],
    names=['SNP']
)

hm_snps = pd.read_csv(
    snakemake.input.hm_snps,
    sep='\t',
    dtype='object'
)


SNP_list = LD_bim.merge(hm_snps, on='SNP', how='inner')

SNP_list[['SNP']].to_csv(snakemake.output[0], sep='\t', index=False, header=False)
SNP_list.to_csv(snakemake.output[1], sep='\t', index=False)
