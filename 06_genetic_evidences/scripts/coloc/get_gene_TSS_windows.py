import pandas as pd


eQTLs_genes = pd.read_csv(snakemake.input[0], sep='\t')
genes_annotation = pd.read_csv(snakemake.input[1], sep='\t')


windows_df = eQTLs_genes.merge(genes_annotation, on='gene_id', how='left')

windows_df = windows_df.assign(TSS=windows_df['start'])
windows_df.loc[windows_df['strand'] == '-', 'TSS'] = windows_df['end']

windows_df = windows_df.assign(TSS_start=windows_df['TSS'] - 1e6, TSS_end=windows_df['TSS'] + 1e6)
windows_df.loc[windows_df['TSS_start'] < 0, 'TSS_start'] = 0

windows_df = windows_df[[
    'chr',
    'TSS_start',
    'TSS_end',
    'gene_id',
]]
windows_df = windows_df.astype(
    {
        'TSS_start': 'int',
        'TSS_end': 'int'
    }
)


windows_df.to_csv(snakemake.output[0], sep='\t', index=False, header=False)
