args <- commandArgs(trailingOnly = TRUE)
library_path <- args[1]
metadata_path <- args[2]
binary_path <- args[3]
output_path <- args[4]

.libPaths(c(library_path, .libPaths()))
suppressMessages(library(bnlearn))

score_trios <- function(metadata, binary_path) {
    binary_input <- file(binary_path, "rb")
    on.exit(close(binary_input))

    models <- lapply(
        c(
            "[V][T|V][G|T]",
            "[V][G|V][T|G]",
            "[V][T|V][G|V]"
        ),
        model2network
    )
    results <- matrix(NA_real_, nrow(metadata), 6)

    for (row_index in seq_len(nrow(metadata))) {
        # infer.py writes consecutive vectors for the genotype, cis expression,
        # and trans expression, in the same order as the metadata rows.
        n_samples <- metadata$n[row_index]
        values <- readBin(
            binary_input,
            "double",
            n = 3 * n_samples,
            size = 8,
            endian = "little"
        )
        stopifnot(length(values) == 3 * n_samples)

        trio_data <- as.data.frame(matrix(values, ncol = 3))
        names(trio_data) <- c("V", "T", "G")
        bge_scores <- vapply(
            models,
            function(model) {
                score(
                    model,
                    trio_data,
                    type = "bge",
                    iss.mu = 1,
                    iss.w = 5,
                    nu = colMeans(trio_data)
                )
            },
            numeric(1)
        )

        # Center the log scores before exponentiating for numerical stability.
        posterior <- exp(bge_scores - max(bge_scores))
        posterior <- posterior / sum(posterior)
        results[row_index, ] <- c(bge_scores, posterior)
    }

    stopifnot(length(readBin(binary_input, "double", n = 1)) == 0)
    colnames(results) <- c(
        "bge_m1", "bge_m2", "bge_m3",
        "posterior_m1", "posterior_m2", "posterior_m3"
    )
    results
}

metadata <- read.delim(metadata_path, stringsAsFactors = FALSE)
results <- score_trios(metadata, binary_path)
write.table(
    cbind(metadata, results),
    output_path,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE,
    na = "NA"
)
writeLines(capture.output(sessionInfo()), paste0(output_path, ".session.txt"))
