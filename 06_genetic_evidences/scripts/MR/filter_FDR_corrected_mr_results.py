import pandas as pd

df = pd.read_csv(snakemake.input[0], sep='\t', dtype='object')

df = df[df['pval_BH'].astype(float) < 0.05]

df.to_csv(snakemake.output[0], sep='\t', index=False)
