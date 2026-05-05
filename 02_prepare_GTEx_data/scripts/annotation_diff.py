import pandas as pd

df = pd.read_csv(snakemake.input[0], sep='\t', dtype='object')
df2 = pd.read_csv(snakemake.input[1], sep='\t', dtype='object')

suffixes = [f'_v{ver}' for ver in snakemake.params.versions]

merged_df = df.merge(df2, on='gene_id_no_ver', suffixes=suffixes)
merged_df.to_csv(snakemake.output[0], sep='\t', index=False)
merged_df[[f'gene_id{suffixes[0]}', f'gene_id{suffixes[1]}']].to_csv(snakemake.output[1], sep='\t', index=False)
