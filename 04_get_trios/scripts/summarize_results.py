import pandas as pd


bn_results = pd.read_csv(
    snakemake.input.bn_results,
    sep='\t',
    usecols=[
        "QTL",
        "cis_gene",
        "trans_gene",
        "M1",
        "M2",
        "M3",
        "best"
    ]
)
bn_results = bn_results.rename(
    {
        'M1': 'prob_Causal',
        'M2': 'prob_Inverse',
        'M3': 'prob_Independent',
        'best': 'best_model'
    },
    axis=1
)
bn_results.loc[:, 'best_model'] = bn_results['best_model'].replace(
    {
        'm1': 'Causal',
        'm2': 'Inverse',
        'm3': 'Independent'
    }
)


corr_results = pd.read_csv(snakemake.input.corr_results, sep='\t')


all_results = pd.concat(
    [
        bn_results.set_index(["QTL", "cis_gene", "trans_gene"]),
        corr_results.set_index(["QTL", "cis_gene", "trans_gene"]),
        # mediation_results
    ],
    axis=1
).reset_index()


all_results = all_results.assign(mediation_type='uncertain')
pv_pass_part = (all_results['pv_cis_trans'] < 0.05) & (all_results['pv_cis_trans_ctrl_QTL'] < 0.05)
all_results.loc[pv_pass_part, 'mediation_type'] = all_results.loc[pv_pass_part, 'best_model']

all_results.to_csv(snakemake.output[0], sep='\t', index=False)
