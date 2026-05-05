import pandas as pd


def filter_genes(df, theshold, percent=0.2):
    return ((df > theshold).astype(int).sum(axis=1) / df.shape[1])[lambda s: s > percent].index


tpm = pd.read_csv(snakemake.input.tpm_file, sep='\t', index_col=0)
read_count = pd.read_csv(snakemake.input.read_count_file, sep='\t', index_col=0)

tpm_passed_genes = filter_genes(tpm, 0.1)
read_count_passed_genes = filter_genes(read_count, 5)

all_passed_genes = tpm_passed_genes.intersection(read_count_passed_genes)

tpm.loc[all_passed_genes].reset_index().to_csv(snakemake.output.filtered_tpm, sep='\t', index=False)
read_count.loc[all_passed_genes].reset_index().to_csv(snakemake.output.filtered_read_count, sep='\t', index=False)
