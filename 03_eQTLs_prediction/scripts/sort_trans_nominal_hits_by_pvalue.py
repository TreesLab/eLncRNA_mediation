import pandas as pd


df = pd.read_csv(snakemake.input[0], sep=' ', header=None, engine='pyarrow')
df = df.sort_values(6, ignore_index=True)
df.to_csv(snakemake.output[0], sep=' ', index=False, header=False)
df[6].to_csv(snakemake.output[1], sep=' ', index=False, header=False)
