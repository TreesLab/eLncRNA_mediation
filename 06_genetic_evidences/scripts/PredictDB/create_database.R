#! /usr/bin/env Rscript


suppressMessages(library(tidyverse))
suppressMessages(library(dplyr))
suppressMessages(library(RSQLite))


argv <- commandArgs(trailingOnly = TRUE)

model_summary_file <- argv[1]
weights_file <- argv[2]
tiss_summary_file <- argv[3]
unfiltered_db <- argv[4]


driver <- dbDriver('SQLite')

model_summaries <- read.table(model_summary_file, header = T, stringsAsFactors = F, fill = TRUE)
tiss_summary <- read.table(tiss_summary_file, header = T, stringsAsFactors = F, fill = TRUE)
weights <- read.table(weights_file, header = T,stringsAsFactors = F, fill = TRUE)

n_samples <- tiss_summary$n_samples[1]

model_summaries <- rename(model_summaries, gene = gene_id)
conn <- dbConnect(drv = driver, unfiltered_db)
dbWriteTable(conn, 'model_summaries', model_summaries, overwrite = TRUE)
dbExecute(conn, "CREATE INDEX gene_model_summary ON model_summaries (gene)")

weights <- rename(weights, gene = gene_id)
dbWriteTable(conn, 'weights', weights, overwrite = TRUE)
dbExecute(conn, "CREATE INDEX weights_rsid ON weights (rsid)")
dbExecute(conn, "CREATE INDEX weights_gene ON weights (gene)")
dbExecute(conn, "CREATE INDEX weights_rsid_gene ON weights (rsid, gene)")

sample_info <- data.frame(n_samples = n_samples, population = 'EUR') # Provide the population info
dbWriteTable(conn, 'sample_info', sample_info, overwrite = TRUE)

construction <- tiss_summary %>%
                    select(chrom, cv_seed) %>%
                    rename(chromosome = chrom)
dbWriteTable(conn, 'construction', construction, overwrite = TRUE)

dbDisconnect(conn)
