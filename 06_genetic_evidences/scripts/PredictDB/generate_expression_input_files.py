import pandas as pd
import re

df = pd.read_csv(snakemake.input[0], sep='\t', dtype='object', index_col=[3], header=[0])
df = df.iloc[:, 5:]
df.columns = [re.sub(r'-', '_', c) for c in df.columns]
df = df.transpose()

df.iloc[0:0].to_csv(snakemake.output[0], sep='\t', index=False)
df.to_csv(snakemake.output[0], sep='\t', header=False, mode='a')
