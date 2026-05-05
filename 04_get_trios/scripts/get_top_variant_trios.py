import pandas as pd

df = pd.read_csv(snakemake.input[0], sep='\t')

df = df[df['best_hit'] == 1]

df.to_csv(snakemake.output[0], sep='\t', index=False)
