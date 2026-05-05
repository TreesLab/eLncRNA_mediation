import pandas as pd
from scipy.stats import combine_pvalues

import logging

logging.basicConfig(
    filename=snakemake.log[0],
    format='{asctime} {message}',
    style='{',
    level=logging.INFO
)


fdr_files = [open(file) for file in snakemake.input]

def get_fdrs(fdr_files):
    fdrs = [float(f.readline().rstrip('\n')) + 1e-32 for f in fdr_files]
    return fdrs


def count_significance(fdrs):
    return len([fdr for fdr in fdrs if fdr < 0.05])


count_sig_fisher_fdr = 0
count_sig_stouffer_fdr = 0
count_sig_fdrs_ge_90 = 0
count_sig_fdrs_ge_80 = 0
count_sig_fdrs_ge_70 = 0

logging.info('summarizing')

with open(snakemake.output[1], 'w') as out:
    do_the_count_fisher = True
    do_the_count_stouffer = True
    do_the_count_sig_fdrs = True

    while True:
        fdrs = get_fdrs(fdr_files)

        fdr_fisher = combine_pvalues(fdrs).pvalue
        if fdr_fisher < 0.05:
            count_sig_fisher_fdr += 1
        else:
            do_the_count_fisher = False

        fdr_stouffer = combine_pvalues(fdrs, method='stouffer').pvalue
        if fdr_stouffer < 0.05:
            count_sig_stouffer_fdr += 1
        else:
            do_the_count_stouffer = False

        sig_count = count_significance(fdrs)
        if sig_count >= 90:
            count_sig_fdrs_ge_90 += 1
            count_sig_fdrs_ge_80 += 1
            count_sig_fdrs_ge_70 += 1
        elif sig_count >= 80:
            count_sig_fdrs_ge_80 += 1
            count_sig_fdrs_ge_70 += 1
        elif sig_count >= 70:
            count_sig_fdrs_ge_70 += 1
        else:
            do_the_count_sig_fdrs = False

        if not (do_the_count_fisher or do_the_count_stouffer or do_the_count_sig_fdrs):
            break

        print(fdr_fisher, fdr_stouffer, sig_count, sep='\t', file=out)


with open(snakemake.output[0], 'w') as out:
    print(
        count_sig_fisher_fdr,
        count_sig_stouffer_fdr,
        count_sig_fdrs_ge_90,
        count_sig_fdrs_ge_80,
        count_sig_fdrs_ge_70,
        sep='\t',
        file=out
    )

logging.info('done!')