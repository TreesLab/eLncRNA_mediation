import pandas as pd
import numpy as np
from bisect import bisect, bisect_left

import logging

logging.basicConfig(
    filename=snakemake.log[0],
    format="{asctime} {message}",
    style='{',
    level=logging.INFO
)


logging.info('loading trans nominal p-values')
Nh_df = pd.read_csv(snakemake.input[0], sep=' ', header=None, engine='pyarrow')
pv_N = Nh_df[0]
len_N = pv_N.shape[0]
logging.info('done')

logging.info(f'loading trans permute file (seed={snakemake.wildcards.seed})')
Ph_df = pd.read_csv(snakemake.input[1], sep=' ', header=None, engine='pyarrow')
pv_P = Ph_df[0].sort_values(ignore_index=True)
len_P = pv_P.shape[0]
logging.info('done')


i_N = 0
i_P = 0
count = []

# counting for the number of, given pN as a nominal p-value, "{p | for every permute p-value p with "p <= pN"}"
logging.info('counting the number of {p | p <= pN}')
while (i_N < len_N) and (i_P < len_P):
    if pv_N[i_N] < pv_P[i_P]:

        idx = bisect_left(pv_N, pv_P[i_P])

        count += [i_P] * (idx - i_N)

        i_N = idx
        i_P += 1

    else:

        idx = bisect(pv_P, pv_N[i_N])

        count += [idx] 

        i_N += 1
        i_P = idx

else:
    if i_N == len_N:
        pass
    elif i_P == len_P:
        count += [i_P] * (len_N - i_N)

logging.info('calculating FDRs')
FDRs = np.array(count) / np.arange(1, len_N + 1)

logging.info('saving results')
np.savetxt(snakemake.output[0], FDRs, fmt="%.10e")
logging.info('done!')
