import pandas as pd
# import re


# read expression data
df = pd.read_csv(snakemake.input[0], sep='\t', dtype='object')

# read gene annotation
gene_df = pd.read_csv(snakemake.input[1], sep='\t', dtype='object')
gene_df = gene_df.astype({'start': int, 'end': int})

gene_df = gene_df.assign(TSS=gene_df['start'])
gene_df.loc[gene_df['strand'] == '-', 'TSS'] = gene_df.loc[gene_df['strand'] == '-', 'end']
gene_df.loc[:, 'end'] = gene_df.loc[:, 'TSS']
gene_df.loc[:, 'start'] = gene_df.loc[:, 'end'] - 1
gene_df = gene_df[[
    'chr',
    'start',
    'end',
    'gene_id',
    'gene_name',
    'strand'
]]
gene_df = gene_df.rename(
    {
        'chr': '#Chr',
        'gene_id': 'pid',
        'gene_name': 'gid'
    },
    axis=1
)


# remove the starting "chr" for consistancy with the SNP data
# gene_df.loc[:, '#Chr'] = gene_df['#Chr'].apply(lambda x: re.sub(r'^chr', '', x))


merged_df = gene_df.merge(df.rename({'gene_id': 'pid'}, axis=1), on=['pid'], how='right')
merged_df = merged_df.sort_values(['#Chr', 'start'])
merged_df.to_csv(snakemake.output[0], sep='\t', index=False)
