import pandas as pd
import numpy as np
from scipy.stats import false_discovery_control


df = pd.read_csv(snakemake.input[0], sep='\t')

df = df.assign(pval_BH=np.nan)
df.loc[df['pval'].notna(), 'pval_BH'] = false_discovery_control(df['pval'].dropna(), method='bh')

df.to_csv(snakemake.output[0], sep='\t', index=False, na_rep='NA')
