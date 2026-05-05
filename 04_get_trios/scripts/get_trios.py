import pandas as pd


cisQTLs_data = pd.read_csv(
    snakemake.input[0],
    sep=' ',
    usecols=[0, 1, 2, 4, 6, 7, 8, 9, 11, 13, 14, 15],
    names=[
        'phe_id',
        'phe_chr',
        'phe_from',
        'phe_strd',
        'dist_phe_var',
        'var_id',
        'var_chr',
        'var_from',
        'nom_pval',
        'slope',
        'slope_se',
        'best_hit',
    ]
)


transQTL_data = pd.read_csv(
    snakemake.input[1],
    sep=' ',
    names=[
        'phe_id',
        'phe_chr',
        'phe_from',
        'var_id',
        'var_chr',
        'var_from',
        'nom_pval',
        'adj_pval',
        'corr_coef'
    ]
)


merged_df = cisQTLs_data.merge(
    transQTL_data,
    on=['var_id', 'var_chr', 'var_from'],
    how='inner',
    suffixes=['_cis', '_trans']
)


merged_df.to_csv(snakemake.output[0], sep='\t', index=False)
