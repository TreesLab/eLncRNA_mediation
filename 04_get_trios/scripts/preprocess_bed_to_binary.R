add_log <- function(msg) {
    cat(sprintf("%s - %s\n", Sys.time(), msg), file = snakemake@log[[1]], append = TRUE)
}

add_log("loading library")

suppressMessages(library(readr))

add_log("loading bed.gz")

expr <- suppressMessages(read_delim(
    snakemake@input[["bed"]],
    delim = "\t",
    show_col_types = FALSE,
    progress = FALSE
))

add_log("converting to matrix")

expr_mat <- as.matrix(expr[, -(1:6), drop = FALSE])
rownames(expr_mat) <- expr$pid
colnames(expr_mat) <- colnames(expr)[-(1:6)]
storage.mode(expr_mat) <- "double"

add_log("saving binary file")

saveRDS(expr_mat, snakemake@output[[1]])

add_log("done")
