import pandas as pd

merged_df = pd.concat(
    [
        pd.read_csv(file_, sep='\t', dtype='object')
        for file_ in snakemake.input
    ],
    axis=0
)

merged_df.to_csv(snakemake.output[0], sep='\t', index=False)
