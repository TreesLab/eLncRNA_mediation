import pandas as pd


nominal_df = pd.read_csv(
    snakemake.input[0],
    sep=' ',
    names=[
        'phe_id',
        'phe_chr',
        'phe_start',
        'phe_end',
        'phe_strand',
        'n_var_in_cis',
        'dist_phe_var',
        'var_id',
        'var_chr',
        'var_start',
        'var_end',
        'nom_pval',
        'r_squared',
        'slope',
        'slope_se',
        'best_hit'
    ]
)


SNP_ID_mappings = pd.read_csv(snakemake.input[1], sep='\t', names=['var_id', 'SNP_ID'])

merged_df = nominal_df.merge(SNP_ID_mappings, on=['var_id'], how='left')

merged_df = merged_df.groupby(['phe_id', 'SNP_ID']).first().reset_index()

merged_df = merged_df[[
    'phe_id',
    'phe_chr',
    'phe_start',
    'phe_end',
    'phe_strand',
    'n_var_in_cis',
    'dist_phe_var',
    'SNP_ID',
    'var_chr',
    'var_start',
    'var_end',
    'nom_pval',
    'slope',
    'best_hit'
]]


merged_df.to_csv(snakemake.output[0], sep=' ', index=False, header=False)

