import pandas as pd


df = pd.read_csv(snakemake.input[0], sep='\t', dtype='object', index_col=[0])

df = df.set_index('bcr_patient_barcode').loc[snakemake.params.case_IDs].reset_index()


stage_maps = {
    'Stage I': ['Stage I', 'Stage IA', 'Stage IA1', 'Stage IA2', 'Stage IB', 'Stage IB1', 'Stage IB2', 'Stage IC', 'Stage IS', 'I'],
    'Stage II': ['Stage II', 'Stage IIA', 'Stage IIA1', 'Stage IIA2', 'Stage IIB', 'Stage IIC', 'IIa', 'IIb'],
    'Stage III': ['Stage III', 'Stage IIIA', 'Stage IIIB', 'Stage IIIC', 'Stage IIIC1', 'Stage IIIC2', 'III'],
    'Stage IV': ['Stage IV', 'Stage IVA', 'Stage IVB', 'Stage IVC', 'IVa', 'IVb'],
}

stage_maps_rev = {}
for key, values in stage_maps.items():
    for v in values:
        stage_maps_rev[v] = key

df = df.assign(
    stage_1=df['ajcc_pathologic_tumor_stage'].apply(lambda x: stage_maps_rev.get(x, 'others')),
    stage_2=df['clinical_stage'].apply(lambda x: stage_maps_rev.get(x, 'others')),
)

num_others_1 = len(df[df['stage_1'] == 'others'])
num_others_2 = len(df[df['stage_2'] == 'others'])

if num_others_1 < num_others_2:
    df = df.assign(stage=df['stage_1'])
else:
    df = df.assign(stage=df['stage_2'])


df = df[['bcr_patient_barcode', 'age_at_initial_pathologic_diagnosis', 'gender', 'stage']]
df.columns = ['SampleID', 'Age', 'Gender', 'Stage']


if df['Gender'].nunique() == 1:
    df = df.drop('Gender', axis=1)

if df['Stage'].nunique() == 1:
    df = df.drop('Stage', axis=1)


df.to_csv(snakemake.output[0], sep='\t', index=False)
