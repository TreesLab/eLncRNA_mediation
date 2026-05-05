import pandas as pd


df = pd.read_csv(snakemake.input[0], sep='\t', dtype='object')

df = df[(df['method'] == 'Wald ratio') | (df['method'] == 'Inverse variance weighted')]

df.to_csv(snakemake.output[0], sep='\t', index=False, na_rep='NA')
