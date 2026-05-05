import pandas as pd


df = pd.read_csv(snakemake.input[0], sep=',')

# df = df[(df['pvalue'] < 0.05) & (df['best_gwas_p'] < 1e-5)]
df = df[df['pvalue_BH'] < 0.05]

df.to_csv(snakemake.output[0], sep=',', index=False)
