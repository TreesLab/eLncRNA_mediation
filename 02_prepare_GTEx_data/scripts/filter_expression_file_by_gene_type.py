import pandas as pd

anno_df = pd.read_csv(snakemake.input[1], sep='\t', dtype='object', usecols=['gene_id', 'gene_type'])
genes_of_the_type = anno_df[anno_df['gene_type'].str.contains(snakemake.wildcards.gene_type, regex=False)][['gene_id']]

df = pd.read_csv(snakemake.input[0], sep='\t', dtype='object')

filtered_df = df.merge(genes_of_the_type, on='gene_id')
filtered_df.to_csv(snakemake.output[0], sep='\t', index=False)
