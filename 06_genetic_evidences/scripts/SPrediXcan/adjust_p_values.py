import pandas as pd
from scipy.stats import false_discovery_control


df = pd.read_csv(snakemake.input[0], sep=',')

df = df.assign(pvalue_BH=(
    false_discovery_control(df['pvalue'], method='bh') 
    if not df.empty else pd.Series(dtype=float)
))

df.to_csv(snakemake.output[0], sep=',', index=False)
