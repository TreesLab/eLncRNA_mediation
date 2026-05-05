import pandas as pd
import numpy as np


eigenvals = pd.read_csv(snakemake.input[0], sep='\t', header=None)
eigenvals.index = [f'PC{i}' for i in range(1, 6)]

eigenvecs = pd.read_csv(snakemake.input[1], sep=' ', header=None).drop(1, axis=1)
eigenvecs.columns = ['SampleID'] + [f'PC{i}' for i in range(1, 6)]


loadings = (eigenvecs.set_index('SampleID') * np.sqrt(eigenvals[0])).reset_index()
loadings.to_csv(snakemake.output[0], sep='\t', index=False)
