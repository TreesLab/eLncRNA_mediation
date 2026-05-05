import pandas as pd


eQTLs_df = pd.read_csv(
    snakemake.input[0],
    sep=' ',
    usecols=[0, 7, 9, 11, 13, 14],
    names=['gene_id', 'rs_ID', 'SNP_pos', 'p', 'beta', 'se']
)

maf_df = pd.read_csv(
    snakemake.input[1],
    sep='\t',
    names=['SNP_id', 'rs_ID', 'maf', 'N']
)


merged_df = eQTLs_df.merge(maf_df, on='rs_ID',  how='left')
merged_df = merged_df[[
    'gene_id',
    'SNP_id',
    'SNP_pos',
    'maf',
    'beta',
    'se',
    'p',
    'N',
]]

merged_df.to_csv(snakemake.output[0], sep='\t', index=False)
merged_df[['gene_id']].drop_duplicates().to_csv(snakemake.output[1], sep='\t', index=False)
