import pandas as pd


CHUNK_SIZE = 100000


SNP_ID_mappings = pd.read_csv(
    snakemake.input.SNP_ID_mappings,
    sep='\t',
    names=['rs_id', 'SNP_id'],
    dtype='object',
)


annotation_table = pd.concat(
    [
        (
            pd.read_csv(
                file_,
                sep=' ',
                dtype='object',
                usecols=[7],
                names=['rs_id'],
                header=None,
            )
            .merge(SNP_ID_mappings, on='rs_id', how='inner')
            .loc[:, ['SNP_id']]
            .drop_duplicates()
            .assign(eqtl=1)
            .astype({'eqtl': 'Int64'})
            .rename({'eqtl': sample_id}, axis=1)
            .set_index('SNP_id')
        )
        for file_, sample_id in zip(snakemake.input.eQTLs, snakemake.params.sample_list)
    ],
    axis=1,
).fillna(0).reset_index()


annotation_columns = snakemake.params.sample_list
annotation_table[annotation_columns] = annotation_table[annotation_columns].astype('Int64')


header = True
fill_values = {sample_id: 0 for sample_id in annotation_columns}
output_columns = ['SNPID', 'CHR', 'POS', 'F', 'Z', 'N'] + annotation_columns

for gwas_chunk in pd.read_csv(
    snakemake.input.gwas,
    sep='\t',
    dtype='object',
    chunksize=CHUNK_SIZE,
):
    snp_fields = gwas_chunk['SNP'].str.rsplit('_', n=3, expand=True)
    fgwas_chunk = pd.DataFrame(
        {
            'SNPID': gwas_chunk['SNP'],
            'CHR': snp_fields[0],
            'POS': snp_fields[1],
            'F': gwas_chunk['freq'],
            'Z': pd.to_numeric(gwas_chunk['b']) / pd.to_numeric(gwas_chunk['se']),
            'N': gwas_chunk['n'],
        }
    )

    output_chunk = (
        fgwas_chunk
        .merge(annotation_table, left_on='SNPID', right_on='SNP_id', how='left')
        .drop(columns=['SNP_id'])
        .fillna(fill_values)
    )

    output_chunk[annotation_columns] = output_chunk[annotation_columns].astype('Int64')
    output_chunk.to_csv(
        snakemake.output[0],
        sep='\t',
        index=False,
        mode='w' if header else 'a',
        header=header,
        columns=output_columns,
    )
    header = False
