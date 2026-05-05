import re
import gzip


gwas_id = snakemake.wildcards.gwas_id


with open(snakemake.input[0]) as f_in, gzip.open(snakemake.output[0], 'wt') as out:
    _ = f_in.readline()

    print('phe_id', 'SNP_id', 'beta', 'se', 'chr', 'pos', 'alt', 'ref', 'maf', 'pval', 'N', sep='\t', file=out)

    for line in f_in:
        data = line.rstrip('\n').split('\t')
        SNP_id, alt, ref, maf, beta, se, pval, N = data

        chr_, pos, _, _ = SNP_id.split('_')

        print(gwas_id, SNP_id, beta, se, chr_, pos, alt, ref, maf, pval, N, sep='\t', file=out)
