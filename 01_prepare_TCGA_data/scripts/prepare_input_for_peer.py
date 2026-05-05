import pandas as pd

import logging

logging.basicConfig(
    filename=snakemake.log[0],
    format='{asctime} {message}',
    style='{',
    level=logging.INFO
)


logging.info('loading data')
df = pd.read_csv(snakemake.input[0], sep='\t')

logging.info('transposing table')
df2 = df.set_index('gene_id').transpose().reset_index().rename({'index': 'SampleID'}, axis=1)

logging.info('writing results to file')
df2.to_csv(snakemake.output[0], sep=',', index=False)
df2.to_csv(snakemake.output[1], sep='\t', index=False)

logging.info('done!')
