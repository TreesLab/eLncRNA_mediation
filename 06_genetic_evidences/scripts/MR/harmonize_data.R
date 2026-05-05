
suppressMessages(library(TwoSampleMR))


exposure_data <- read_exposure_data(
    snakemake@input[['exposure']],
    sep = '\t',
    snp_col = 'SNP_id',
    beta_col = 'beta',
    se_col = 'se',
    effect_allele_col = 'alt',
    other_allele_col = 'ref',
    eaf_col = 'maf',
    pval_col = 'pval',
    phenotype_col = 'phe_id',
    chr_col = 'chr',
    pos_col = 'pos',
    samplesize_col = 'N'
)


outcome_data <- read_outcome_data(
    snakemake@input[['outcome']],
    sep = '\t',
    snp_col = 'SNP_id',
    beta_col = 'beta',
    se_col = 'se',
    effect_allele_col = 'alt',
    other_allele_col = 'ref',
    eaf_col = 'maf',
    pval_col = 'pval',
    phenotype_col = 'phe_id',
    chr_col = 'chr',
    pos_col = 'pos',
    samplesize_col = 'N'
)

action = snakemake@params[['action']]

log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = 'message')
dat <- harmonise_data(exposure_dat = exposure_data, outcome_dat = outcome_data, action = action)
sink(type = 'message')

write.table(dat, file = snakemake@output[[1]], sep = "\t", row.names = FALSE, quote = FALSE)
