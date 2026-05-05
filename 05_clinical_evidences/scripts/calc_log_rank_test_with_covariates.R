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
    paste0(ev_col[1], '_ratio'),
    paste0(ev_col[1], '.surv.p')
  )
}



add_log('processing')
# pb <- progress::progress_bar$new(total = num_genes)

dat.out <- matrix(NA, ncol=(2 * num_events), nrow=num_genes)

for (i in 1:num_genes){
  gene.exp <- t(exp_values[i,])

  # adjustment
  dat <- cbind(gene.exp, covariates_values)
  lmOne <- lm(DF2formula(dat), data=dat)
  gene.exp <- residuals(lmOne)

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

    group.event.high <- gene.dat.2 %>% dplyr::filter(geneHL=="B")
    group.event.low <- gene.dat.2 %>% dplyr::filter(geneHL=="A")

    group.high.event.mean <- group.event.high %>% dplyr::select(ev_col[2]) %>% colMeans()
    group.low.event.mean <- group.event.low %>% dplyr::select(ev_col[2]) %>% colMeans()

    high_low_ratio <- group.high.event.mean / group.low.event.mean

    surv_formula <- paste0("Surv((", ev_col[2], "), ", ev_col[1], ") ~ geneHL")

    surv_curve <- survfit(as.formula(surv_formula), data = gene.dat.2)

    results <- c(
      results,
      high_low_ratio,
      surv_pvalue(surv_curve)$pval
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
