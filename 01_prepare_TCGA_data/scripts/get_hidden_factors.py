import pandas as pd

import logging

logging.basicConfig(
    filename=snakemake.log[0],
    format='{asctime} {message}',
    style='{',
    level=logging.INFO
)


logging.info('load peer data')
peers = pd.read_csv(snakemake.input[1], sep=',', header=None)


def get_needed_peers(df):
    num_samples = df.shape[1]

    if num_samples < 150:
        N = 15
    elif num_samples < 250:
        N = 30
    elif num_samples < 350:
        N = 45
    else:
        N = 60

    return df.iloc[:N, :]


logging.info('transpose tables')
peers = peers.pipe(get_needed_peers)
peers = peers.transpose()

peers.columns = [f'PEER{i + 1}' for i in range(len(peers.columns))]
peers.index = pd.read_csv(snakemake.input[2], sep='\t')['SampleID']

logging.info('output results')
peers.reset_index().to_csv(snakemake.output[0], sep='\t', index=False)

logging.info('done!')
