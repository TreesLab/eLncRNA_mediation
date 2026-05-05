add_log <- function(msg) {
    cat(paste(Sys.time(), '-', msg, '\n'), file=snakemake@log[[1]], append=TRUE)
}


add_log('loading library')
suppressMessages(library(tidyverse))
suppressMessages(library(survival))
suppressMessages(library(survminer))


#
add_log('loading expression data')
exp_data <- read_delim(
    snakemake@input[['expression_data']],
    delim = "\t",
    show_col_types = FALSE
)

genes <- exp_data[1]
num_genes <- dim(genes)[1]
samples <- colnames(exp_data[2:length(colnames(exp_data))])
num_samples <- length(samples)

exp_values <- exp_data[, 2:length(exp_data)]


#
add_log('loading covariates')
covariates_data <- read_delim(
    snakemake@input[['clinical_data']],
    delim = "\t",
    show_col_types = FALSE
)
covariates_data <- tibble(SampleID=samples) %>% inner_join(covariates_data, by = "SampleID")

covariates_values <- covariates_data[, 2:length(covariates_data)]
covariates_cols <- colnames(covariates_values)

#
add_log('loading event data')
event_data <- read_delim(
    snakemake@input[['survival_data']],
    delim = "\t",
    na = 'NA',
    show_col_types = FALSE
)
colnames(event_data)[1] <- "SampleID"
event_data <- tibble(SampleID=samples) %>% inner_join(event_data, by = "SampleID")

event_values <- event_data[, 2:length(event_data)]

num_events <- (length(colnames(event_data)) - 1) %/% 2

event_cols <- list()
for (i in 1:num_events){
  event_cols <- append(event_cols, list(colnames(event_data)[(2 * i):(2 * i + 1)]))
}


all_stats_names <- c()

for (ev_col in event_cols){
  all_stats_names <- c(
    all_stats_names,
    paste0(ev_col[1], '.HazardRatio'),
    paste0(ev_col[1], '.HazardRatio.p'),
    paste0(ev_col[1], '.HazardRatio.95CI.lower'),
    paste0(ev_col[1], '.HazardRatio.95CI.upper')
  )
}



add_log('processing')
# pb <- progress::progress_bar$new(total = num_genes)

dat.out <- matrix(NA, ncol=(4 * num_events), nrow=num_genes)

for (i in 1:num_genes){
  gene.exp <- t(exp_values[i,])
  gene.dat <- cbind(gene.exp, event_values, covariates_values) %>% as_tibble()

  gene.median <- median(gene.dat$gene.exp, na.rm = TRUE)

  # A=low, B=high
  gene.dat <- gene.dat %>% mutate(
    geneHL=case_when(
      gene.exp > gene.median ~ "B",
      gene.exp <= gene.median ~ "A"
    )
  )

  results <- c()
  
  for (ev_col in event_cols){
    gene.dat.2 <- gene.dat %>% filter(!is.na(get(ev_col[1])) & !is.na(get(ev_col[2])))

    surv_formula <- paste0("Surv((", ev_col[2], "), ", ev_col[1], ") ~ geneHL + ", paste(covariates_cols, collapse=' + '))

    Hazard_ratio <- coxph(as.formula(surv_formula), data = gene.dat.2)

    results <- c(
      results,
      c(summary(Hazard_ratio))$coefficients[1,2],
      c(summary(Hazard_ratio))$coefficients[1,5],
      c(summary(Hazard_ratio))$conf.int[1,3],
      c(summary(Hazard_ratio))$conf.int[1,4]
    )
  }
  dat.out[i,] <- results

  # pb$tick()

  if (((i / 1000) %% 1) == 0){
    add_log(paste0(i, '/', num_genes, '(', round((i / num_genes) * 100, 2), '%)'))
  }
}

dat.out.2 <- dplyr::bind_cols(
  genes %>% as_tibble(),
  dat.out %>% as.data.frame() %>% setNames(all_stats_names) %>% as_tibble()
)
# dat.out.2

write_delim(dat.out.2, snakemake@output[[1]], delim='\t')

add_log('done!')
