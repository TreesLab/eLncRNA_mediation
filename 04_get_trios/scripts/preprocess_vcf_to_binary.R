add_log <- function(msg) {
    cat(sprintf("%s - %s\n", Sys.time(), msg), file = snakemake@log[[1]], append = TRUE)
}

add_log("loading library")

suppressMessages(library(readr))

add_log("loading vcf")

vcf <- suppressMessages(read_delim(
    snakemake@input[["vcf"]],
    delim = "\t",
    comment = "##",
    show_col_types = FALSE,
    progress = FALSE
))

add_log("converting genotype to dosage")

parse_gt_sum <- function(gt) {
    if (is.na(gt) || gt %in% c(".", "./.", ".|.")) {
        return(NA_real_)
    }

    gt <- sub(":.*$", "", gt)
    alleles <- strsplit(gt, "[/|]")[[1]]

    if (length(alleles) != 2L || any(alleles == ".")) {
        return(NA_real_)
    }

    nums <- suppressWarnings(as.numeric(alleles))
    if (any(is.na(nums))) {
        return(NA_real_)
    }

    sum(nums)
}

gt_mat <- as.matrix(vcf[, -(1:9), drop = FALSE])
gt_vec <- as.vector(gt_mat)

dosage_vec <- rep(NA_real_, length(gt_vec))

is_00 <- gt_vec %in% c("0/0", "0|0", "0/0:.", "0|0:.")
is_01 <- gt_vec %in% c("0/1", "1/0", "0|1", "1|0")
is_11 <- gt_vec %in% c("1/1", "1|1")
is_na <- is.na(gt_vec) | gt_vec %in% c(".", "./.", ".|.")

dosage_vec[is_00] <- 0
dosage_vec[is_01] <- 1
dosage_vec[is_11] <- 2

need_parse <- !(is_00 | is_01 | is_11 | is_na)

if (any(need_parse)) {
    dosage_vec[need_parse] <- vapply(gt_vec[need_parse], parse_gt_sum, numeric(1))
}

dosage_mat <- matrix(
    dosage_vec,
    nrow = nrow(gt_mat),
    ncol = ncol(gt_mat),
    dimnames = list(vcf$ID, colnames(vcf)[-(1:9)])
)

storage.mode(dosage_mat) <- "double"

add_log("saving binary file")

saveRDS(dosage_mat, snakemake@output[[1]])

add_log("done")