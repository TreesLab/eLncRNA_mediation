import pandas as pd



indep_QTLs_df = pd.read_csv(
    snakemake.input.indep_QTLs,
    sep=' ',
    usecols=[0, 7, 8, 9, 18, 20, 21],
    names=['phe_id', 'var_id', 'var_chr', 'var_pos', 'bwd_pval', 'bwd_slope', 'bwd_slope_se'],
    dtype='object'
)


SNP_info_df = pd.read_csv(snakemake.input.SNP_info,
    sep='\t',
    names=['SNP_id', 'var_id', 'maf', 'N'],
    dtype='object'
)

merged_df = indep_QTLs_df.merge(SNP_info_df, on='var_id', how='left')

SNP_id_fields = merged_df['SNP_id'].str.rsplit('_', n=3, expand=True)
merged_df = merged_df.assign(
    var_chr=SNP_id_fields[0].fillna(merged_df['var_chr']),
    var_pos=SNP_id_fields[1].fillna(merged_df['var_pos']),
    ref=SNP_id_fields[2],
    alt=SNP_id_fields[3],
)

merged_df = merged_df[[
    'phe_id',
    'SNP_id',
    'bwd_slope',
    'bwd_slope_se',
    'var_chr',
    'var_pos',
    'alt',
    'ref',
    'maf',
    'bwd_pval',
    'N'
]]

merged_df.columns = [
    'phe_id',
    'SNP_id',
    'beta',
    'se',
    'chr',
    'pos',
    'alt',
    'ref',
    'maf',
    'pval',
    'N'
]


def calculate_F_value(beta, se):
    return (beta * beta) / (se * se)


merged_df = merged_df.assign(
    F=calculate_F_value(
        merged_df['beta'].astype(float),
        merged_df['se'].astype(float)
    )
)


# only retain results with F >= 10
merged_df = merged_df[merged_df['F'] >= 10]


merged_df.to_csv(snakemake.output[0], sep='\t', index=False)
