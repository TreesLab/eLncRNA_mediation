import pandas as pd


df = pd.read_csv(snakemake.input[0], sep='\t', dtype='object', index_col=[0])

df = df.set_index('bcr_patient_barcode').loc[snakemake.params.case_IDs].reset_index()

df = df[[
    'bcr_patient_barcode',
    'OS',
    'OS.time',
    # 'DSS',
    # 'DSS.time',
    # 'DFI',
    # 'DFI.time',
    'PFI',
    'PFI.time'
]]

df.to_csv(snakemake.output[0], sep='\t', index=False)
