add_log <- function(msg) {
    cat(paste(Sys.time(), '-', msg, '\n'), file=snakemake@log[[1]], append=TRUE)
}


add_log('loading library')
suppressMessages(library(tidyverse))

add_log('loading data')
exp_data <- suppressMessages(read_delim(snakemake@input[['expression']], delim = "\t"))

hidden_factors <- suppressMessages(read_delim(snakemake@input[['peers']], delim = "\t"))
PCAs <- suppressMessages(read_delim(snakemake@input[['PCs']], delim = "\t"))
clinical_data <- suppressMessages(read_delim(snakemake@input[['clinical']], delim = "\t"))

add_log('intersect by "SampleID"')
covariates <- clinical_data %>%
    inner_join(hidden_factors, by="SampleID") %>%
    inner_join(PCAs, by="SampleID") %>%
    semi_join(exp_data, by="SampleID")

exp_data <- exp_data %>% 
    semi_join(covariates, by="SampleID")

covariates <- covariates %>% dplyr::select(-"SampleID")

#
add_log('creating results box')
cases <- exp_data$SampleID
genes <- colnames(exp_data)[-c(1)]
num_cases <- dim(exp_data)[1]
num_genes <- dim(exp_data)[2] - 1

dat.out <- matrix(NA, ncol=num_cases, nrow=num_genes, dimnames=list(genes, cases))

add_log('adjusting expression')
for (i in 1:num_genes){
  geneOne <- exp_data[, i + 1]
  colnames(geneOne) <- "gene"
  dat <- cbind(geneOne, covariates)
  lmOne <- lm(DF2formula(dat), data=dat)
  
  dat.out[i,] <- t(residuals(lmOne))
}

dat.out.2 <- bind_cols(tibble(gene_id=genes), dat.out %>% as_tibble())

add_log('writing results to file')
write_delim(dat.out.2, snakemake@output[[1]], delim = "\t")

add_log('done!')
