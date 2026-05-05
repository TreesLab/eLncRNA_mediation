suppressMessages(library(tidyverse))

options(readr.show_col_types = FALSE)

transpose_table <- function(df) {
    df2 <- df %>% .[, -c(1)] %>% t() %>% as_tibble()
    colnames(df2) <- t(df[, 1])
    df3 <- df2 %>% mutate(CaseID=colnames(df)[-c(1)]) %>% dplyr::select(CaseID, everything())

    return(df3)
}

read_expression_data <- function(exp_file) {
    exp_data <- read_delim(exp_file, delim='\t')
    exp_data <- transpose_table(exp_data)

    return(exp_data)
}

read_covariates_data <- function(cov_file, summary_file) {
    cov_data <- read_delim(cov_file, delim='\t', trim_ws=TRUE)
    cov_data <- transpose_table(cov_data)

    age_data <- read_delim(summary_file, delim='\t', col_select=c('SUBJID', 'AGE'))

    all_cov_data <- cov_data %>% inner_join(age_data %>% rename(CaseID='SUBJID'), by='CaseID')

    return(all_cov_data)
}


exp_data <- read_expression_data(snakemake@input[[1]])
covariates <- read_covariates_data(snakemake@input[[2]], snakemake@input[[3]])


exp_data <- exp_data %>% semi_join(covariates, by='CaseID')


cases <- exp_data$CaseID
genes <- colnames(exp_data)[-c(1)]
num_cases <- cases %>% length()
num_genes <- genes %>% length()

dat.out <- matrix(NA, ncol=num_cases, nrow=num_genes, dimnames=list(genes, cases))

for (i in 1:num_genes){
  geneOne <- exp_data[, (i + 1)]
  colnames(geneOne) <- 'gene'
  dat <- cbind(geneOne, covariates %>% dplyr::select(-'CaseID'))
  lmOne <- lm(DF2formula(dat), data=dat)
  
  dat.out[i,] <- t(residuals(lmOne))
}

dat.out.2 <- bind_cols(tibble(gene_id=genes), dat.out %>% as_tibble())
write_delim(dat.out.2, snakemake@output[[1]], delim = "\t")

