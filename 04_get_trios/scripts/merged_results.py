import pandas as pd


df1 = pd.read_csv(snakemake.input[0], sep='\t')

# QTL
# cis_gene
# trans_gene
# prob_Causal
# prob_Inverse
# prob_Independent
# best_model
# stats_cis_trans
# pv_cis_trans
# stats_cis_trans_ctrl_QTL
# pv_cis_trans_ctrl_QTL
# ACME(causal)
# p_ACME(causal)
# ADE(causal)
# p_ADE(causal)
# total_effect(causal)
# p_total_effect(causal)
# prop_mediated(causal)
# p_prop_mediated(causal)
# ACME(inverse)
# p_ACME(inverse)
# ADE(inverse)
# p_ADE(inverse)
# total_effect(inverse)
# p_total_effect(inverse)
# prop_mediated(inverse)
# p_prop_mediated(inverse)
# mediation_type


df1.columns = [
    'lnc-eQTL_id',
    'eLncRNA_gene_id',
    'eGene_gene_id',
    'prob_eLncRNA_mediation__lnc-eQTL_eLncRNA_eGene',
    'prob_eGene_mediation__lnc-eQTL_eLncRNA_eGene',
    'prob_independent__lnc-eQTL_eLncRNA_eGene',
    'mediation_type_bn__lnc-eQTL_eLncRNA_eGene',
    'eLncRNA_eGene_stats',
    'eLncRNA_eGene_pv',
    'eLncRNA_eGene_ctrl_lnc-eQTL_stats',
    'eLncRNA_eGene_ctrl_lnc-eQTL_pv',
    'ACME(causal)__lnc-eQTL_eLncRNA_eGene',
    'p_ACME(causal)__lnc-eQTL_eLncRNA_eGene',
    'ADE(causal)__lnc-eQTL_eLncRNA_eGene',
    'p_ADE(causal)__lnc-eQTL_eLncRNA_eGene',
    'total_effect(causal)__lnc-eQTL_eLncRNA_eGene',
    'p_total_effect(causal)__lnc-eQTL_eLncRNA_eGene',
    'prop_mediated(causal)__lnc-eQTL_eLncRNA_eGene',
    'p_prop_mediated(causal)__lnc-eQTL_eLncRNA_eGene',
    'ACME(inverse)__lnc-eQTL_eLncRNA_eGene',
    'p_ACME(inverse)__lnc-eQTL_eLncRNA_eGene',
    'ADE(inverse)__lnc-eQTL_eLncRNA_eGene',
    'p_ADE(inverse)__lnc-eQTL_eLncRNA_eGene',
    'total_effect(inverse)__lnc-eQTL_eLncRNA_eGene',
    'p_total_effect(inverse)__lnc-eQTL_eLncRNA_eGene',
    'prop_mediated(inverse)__lnc-eQTL_eLncRNA_eGene',
    'p_prop_mediated(inverse)__lnc-eQTL_eLncRNA_eGene',
    'mediation_type_1',
]

df1.loc[:, 'mediation_type_bn__lnc-eQTL_eLncRNA_eGene'] = df1['mediation_type_bn__lnc-eQTL_eLncRNA_eGene'].replace(
    {
        'Causal': 'eLncRNA_mediation',
        'Inverse': 'eGene_mediation',
        'Independent': 'independent'
    }
)
df1.loc[:, 'mediation_type_1'] = df1['mediation_type_1'].replace(
    {
        'Causal': 'eLncRNA_mediation',
        'Inverse': 'eGene_mediation',
        'Independent': 'independent'
    }
)



df2 = pd.read_csv(snakemake.input[1], sep='\t')

df2.columns = [
    'pc-eQTL_id',
    'eGene_gene_id',
    'eLncRNA_gene_id',
    'prob_eGene_mediation__pc-eQTL_eGene_eLncRNA',
    'prob_eLncRNA_mediation__pc-eQTL_eGene_eLncRNA',
    'prob_independent__pc-eQTL_eGene_eLncRNA',
    'mediation_type_bn__pc-eQTL_eGene_eLncRNA',
    'eGene_eLncRNA_stats',
    'eGene_eLncRNA_pv',
    'eGene_eLncRNA_ctrl_pc-eQTL_stats',
    'eGene_eLncRNA_ctrl_pc-eQTL_pv',
    'ACME(causal)__pc-eQTL_eGene_eLncRNA',
    'p_ACME(causal)__pc-eQTL_eGene_eLncRNA',
    'ADE(causal)__pc-eQTL_eGene_eLncRNA',
    'p_ADE(causal)__pc-eQTL_eGene_eLncRNA',
    'total_effect(causal)__pc-eQTL_eGene_eLncRNA',
    'p_total_effect(causal)__pc-eQTL_eGene_eLncRNA',
    'prop_mediated(causal)__pc-eQTL_eGene_eLncRNA',
    'p_prop_mediated(causal)__pc-eQTL_eGene_eLncRNA',
    'ACME(inverse)__pc-eQTL_eGene_eLncRNA',
    'p_ACME(inverse)__pc-eQTL_eGene_eLncRNA',
    'ADE(inverse)__pc-eQTL_eGene_eLncRNA',
    'p_ADE(inverse)__pc-eQTL_eGene_eLncRNA',
    'total_effect(inverse)__pc-eQTL_eGene_eLncRNA',
    'p_total_effect(inverse)__pc-eQTL_eGene_eLncRNA',
    'prop_mediated(inverse)__pc-eQTL_eGene_eLncRNA',
    'p_prop_mediated(inverse)__pc-eQTL_eGene_eLncRNA',
    'mediation_type_2',
]

df2 = df2.rename(
    {
        'eGene_eLncRNA_stats': 'eLncRNA_eGene_stats',
        'eGene_eLncRNA_pv': 'eLncRNA_eGene_pv',
    },
    axis=1
)

df2.loc[:, 'mediation_type_bn__pc-eQTL_eGene_eLncRNA'] = df2['mediation_type_bn__pc-eQTL_eGene_eLncRNA'].replace(
    {
        'Causal': 'eGene_mediation',
        'Inverse': 'eLncRNA_mediation',
        'Independent': 'independent'
    }
)
df2.loc[:, 'mediation_type_2'] = df2['mediation_type_2'].replace(
    {
        'Causal': 'eGene_mediation',
        'Inverse': 'eLncRNA_mediation',
        'Independent': 'independent'
    }
)


merged_df = pd.concat(
    [
        df1.set_index(['eLncRNA_gene_id', 'eGene_gene_id', 'eLncRNA_eGene_stats', 'eLncRNA_eGene_pv']),
        df2.set_index(['eLncRNA_gene_id', 'eGene_gene_id', 'eLncRNA_eGene_stats', 'eLncRNA_eGene_pv'])
    ],
    axis=1
).reset_index()

merged_df.loc[:, ['mediation_type_1', 'mediation_type_2']] = merged_df[['mediation_type_1', 'mediation_type_2']].fillna('uncertain')


merged_df.to_csv(snakemake.output[0], sep='\t', index=False)
