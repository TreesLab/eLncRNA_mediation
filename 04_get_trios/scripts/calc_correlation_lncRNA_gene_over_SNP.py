import pandas as pd
import io
import pingouin as pg
from scipy import stats

import logging

logging.basicConfig(
    filename=snakemake.log[0],
    format='{asctime} {message}',
    style='{',
    level=logging.INFO
)

logging.info('load trios')
trios = pd.read_csv(
    snakemake.input.trios,
    sep='\t',
    dtype='object',
)
num_trios = len(trios)


# read vcf into dataframe
logging.info('load QTLs data')
with open(snakemake.input.vcf) as f_in, io.StringIO() as vcf_file:
    for line in f_in:
        if not line.startswith('##'):
            vcf_file.write(line)

    vcf_file.seek(0)

    QTLs_data = pd.read_csv(vcf_file, sep='\t', dtype='object')

QTLs_data = QTLs_data.set_index('ID').iloc[:, 8:]
QTLs_data = QTLs_data[QTLs_data.columns.sort_values()]
QTLs_data = QTLs_data.replace(['./.', '0/0', '0/1', '1/0', '1/1'], ['-1', '0', '1', '1', '2'])
QTLs_data = QTLs_data.astype(int)


logging.info('load cis_gene expression data')
cis_genes = pd.read_csv(snakemake.input.cis_genes, sep='\t', engine='pyarrow')
cis_genes = cis_genes.set_index('pid').iloc[:, 5:]
cis_genes = cis_genes[cis_genes.columns.sort_values()]


logging.info('load trans_gene expression data')
trans_genes = pd.read_csv(snakemake.input.trans_genes, sep='\t', engine='pyarrow')
trans_genes = trans_genes.set_index('pid').iloc[:, 5:]
trans_genes = trans_genes[trans_genes.columns.sort_values()]


logging.info('calculate correlations')
exp_df = pd.concat([cis_genes.transpose(), trans_genes.transpose(), QTLs_data.transpose()], axis=1)


with open(snakemake.output[0], 'w') as out:
    print(
        'QTL',
        'cis_gene',
        'trans_gene',
        'stats_cis_trans',
        'pv_cis_trans',
        'stats_cis_trans_ctrl_QTL',
        'pv_cis_trans_ctrl_QTL',
        sep='\t',
        file=out
    )

    for i, trio in enumerate(trios.itertuples(), start=1):
        cis_trans_corr = stats.spearmanr(exp_df[trio.phe_id_cis], exp_df[trio.phe_id_trans])
        cis_trans_corr_ctrl_QTL = pg.partial_corr(exp_df, x=trio.phe_id_cis, y=trio.phe_id_trans, covar=trio.var_id, method='spearman')

        print(
            trio.var_id,
            trio.phe_id_cis,
            trio.phe_id_trans,
            cis_trans_corr.statistic,
            cis_trans_corr.pvalue,
            cis_trans_corr_ctrl_QTL.loc['spearman', 'r'],
            cis_trans_corr_ctrl_QTL.loc['spearman', 'p-val'],
            sep='\t',
            file=out
        )

        if i % 1000 == 0:
            logging.info(f"{i} / {num_trios} ({(i / num_trios) * 100:.2f} %)")

    logging.info(f"{num_trios} / {num_trios} (100 %)")

logging.info('done!')