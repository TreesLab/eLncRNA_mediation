import pandas as pd

dfs = [
    (
        pd.read_csv(
            file_path,
            sep='\t',
            dtype='object',
            skiprows=[0, 2, 3, 4, 5],
            header=[0],
            index_col=[0]
        )
    )
    for file_path in snakemake.input
]

read_count_df = (
    pd.concat(
        [
            df['unstranded'].rename(case_id)
            for case_id, df in zip(snakemake.params.case_IDs, dfs)
        ],
        axis=1
    )
    .reset_index()
)
read_count_df.to_csv(snakemake.output[0], sep='\t', index=False)


tpm_df = (
    pd.concat(
        [
            df['tpm_unstranded'].rename(case_id)
            for case_id, df in zip(snakemake.params.case_IDs, dfs)
        ],
        axis=1
    )
    .reset_index()
)
tpm_df.to_csv(snakemake.output[1], sep='\t', index=False)
