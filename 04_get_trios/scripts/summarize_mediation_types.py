import pandas as pd


df = pd.read_csv(snakemake.input[0], sep='\t')

df = df.assign(mediation_type='')

df.loc[df['mediation_type_1'] == df['mediation_type_2'], 'mediation_type'] = df['mediation_type_1']
df.loc[df['mediation_type_1'] != df['mediation_type_2'], 'mediation_type'] = 'conflict'
df.loc[df['mediation_type_2'] == 'uncertain', 'mediation_type'] = df['mediation_type_1']
df.loc[df['mediation_type_1'] == 'uncertain', 'mediation_type'] = df['mediation_type_2']


df.to_csv(snakemake.output[0], sep='\t', index=False)
