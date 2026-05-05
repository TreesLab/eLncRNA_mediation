
suppressMessages(library(TwoSampleMR))

harmonized_data <- read.delim(snakemake@input[[1]], header = TRUE, stringsAsFactors = FALSE)


# Note: must have "samplesize.exposure" and "samplesize.outcome"


log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = 'message')
dat <- steiger_filtering(harmonized_data)
sink(type = 'message')

write.table(dat, file = snakemake@output[[1]], sep = "\t", row.names = FALSE, quote = FALSE)
