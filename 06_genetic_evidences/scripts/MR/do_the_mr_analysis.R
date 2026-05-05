
suppressMessages(library(TwoSampleMR))


harmonized_data <- read.delim(snakemake@input[[1]], header = TRUE, stringsAsFactors = FALSE)

log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = 'message')
mr_results <- mr(harmonized_data)
sink(type = 'message')

write.table(mr_results, file = snakemake@output[[1]], sep = "\t", row.names = FALSE, quote = FALSE)
