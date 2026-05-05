add_log <- function(msg) {
    cat(sprintf("%s - %s\n", Sys.time(), msg), file = snakemake@log[[1]], append = TRUE)
}

add_log("loading library")

suppressMessages(library(readr))
suppressMessages(library(bnlearn))

# loading data
add_log("loading data")

trios <- suppressMessages(read_delim(
    snakemake@input[["trios"]],
    delim = "\t",
    show_col_types = FALSE,
    progress = FALSE
))

snp_dosage_mat <- readRDS(snakemake@input[["vcf_rds"]])
cis_mat <- readRDS(snakemake@input[["cis_genes_rds"]])
trans_mat <- readRDS(snakemake@input[["trans_genes_rds"]])

add_log("aligning samples")

common_samples <- Reduce(intersect, list(
    colnames(snp_dosage_mat),
    colnames(cis_mat),
    colnames(trans_mat)
))

if (length(common_samples) == 0L) {
    stop("No common samples among SNP / cis / trans matrices")
}

snp_dosage_mat <- snp_dosage_mat[, common_samples, drop = FALSE]
cis_mat <- cis_mat[, common_samples, drop = FALSE]
trans_mat <- trans_mat[, common_samples, drop = FALSE]

add_log("doing the BN analysis")

headers <- c(
    "QTL",
    "cis_gene",
    "trans_gene",
    "L1",
    "L2",
    "L3",
    "M1",
    "M2",
    "M3",
    "max",
    "best"
)

cat(paste0(paste(headers, collapse = "\t"), "\n"), file = snakemake@output[[1]])

make_na_result <- function(qtl, cis_gene, trans_gene) {
    data.frame(
        QTL = qtl,
        cis_gene = cis_gene,
        trans_gene = trans_gene,
        L1 = NA_real_,
        L2 = NA_real_,
        L3 = NA_real_,
        M1 = NA_real_,
        M2 = NA_real_,
        M3 = NA_real_,
        max = NA_real_,
        best = NA_character_,
        stringsAsFactors = FALSE
    )
}

run_one_bnlearn <- function(snp_vec, cis_vec, trans_vec,
                            trio.snp.one, trio.cis_gene.one, trio.trans_gene.one) {
    d <- data.frame(
        V = snp_vec,
        T = cis_vec,
        G = trans_vec,
        stringsAsFactors = FALSE
    )

    tryCatch({
        # V = variant
        # T = cis_gene
        # G = trans_gene
        models <- c(
            "[V][T|V][G|T]",  # m1 = V -> T -> G    (causal)
            "[V][G|V][T|G]",  # m2 = V -> G -> T    (inverse)
            "[V][T|V][G|V]"   # m3 = V -> T, V -> G (independence)
        )

        loglik <- numeric(3)
        for (k in seq_len(3)) {
            net <- model2network(models[k])
            loglik[k] <- score(net, d, type = "bge")
        }

        prior <- rep(1 / 3, 3)
        posteriors <- exp(loglik - max(loglik)) * prior
        posteriors <- posteriors / sum(posteriors)

        max_model <- max(posteriors)

        if (posteriors[1] == max_model) {
            best <- "m1"
        } else if (posteriors[2] == max_model) {
            best <- "m2"
        } else if (posteriors[3] == max_model) {
            best <- "m3"
        } else {
            best <- NA_character_
        }

        data.frame(
            QTL = trio.snp.one,
            cis_gene = trio.cis_gene.one,
            trans_gene = trio.trans_gene.one,
            L1 = loglik[1],
            L2 = loglik[2],
            L3 = loglik[3],
            M1 = signif(posteriors[1], 3),
            M2 = signif(posteriors[2], 3),
            M3 = signif(posteriors[3], 3),
            max = max_model,
            best = best,
            stringsAsFactors = FALSE
        )
    }, error = function(e) {
        make_na_result(trio.snp.one, trio.cis_gene.one, trio.trans_gene.one)
    })
}

add_log("building row index")

trio_snp_idx <- match(trios$var_id, rownames(snp_dosage_mat))
trio_cis_idx <- match(trios$phe_id_cis, rownames(cis_mat))
trio_trans_idx <- match(trios$phe_id_trans, rownames(trans_mat))

num_trios <- nrow(trios)

buffer_size <- 10L
result_buffer <- vector("list", buffer_size)
buffer_n <- 0L

flush_results <- function() {
    if (buffer_n == 0L) {
        return(invisible(NULL))
    }

    out_df <- do.call(rbind, result_buffer[seq_len(buffer_n)])

    write.table(
        out_df,
        file = snakemake@output[[1]],
        append = TRUE,
        sep = "\t",
        row.names = FALSE,
        col.names = FALSE,
        quote = FALSE
    )

    buffer_n <<- 0L
    invisible(NULL)
}

for (i in seq_len(num_trios)) {
    trio.snp.one <- trios$var_id[i]
    trio.cis_gene.one <- trios$phe_id_cis[i]
    trio.trans_gene.one <- trios$phe_id_trans[i]

    if (is.na(trio_snp_idx[i]) || is.na(trio_cis_idx[i]) || is.na(trio_trans_idx[i])) {
        bn_result <- make_na_result(trio.snp.one, trio.cis_gene.one, trio.trans_gene.one)
    } else {
        snp_vec <- snp_dosage_mat[trio_snp_idx[i], ]
        cis_vec <- cis_mat[trio_cis_idx[i], ]
        trans_vec <- trans_mat[trio_trans_idx[i], ]

        keep <- (!is.na(snp_vec)) & (!is.na(cis_vec)) & (!is.na(trans_vec))

        snp_vec <- as.numeric(snp_vec[keep])
        cis_vec <- as.numeric(cis_vec[keep])
        trans_vec <- as.numeric(trans_vec[keep])

        if (length(snp_vec) < 3L) {
            bn_result <- make_na_result(trio.snp.one, trio.cis_gene.one, trio.trans_gene.one)
        } else {
            snp_sd <- sd(snp_vec)

            if (is.na(snp_sd) || snp_sd == 0) {
                bn_result <- make_na_result(trio.snp.one, trio.cis_gene.one, trio.trans_gene.one)
            } else {
                snp_vec <- (snp_vec - mean(snp_vec)) / snp_sd

                bn_result <- run_one_bnlearn(
                    snp_vec = snp_vec,
                    cis_vec = cis_vec,
                    trans_vec = trans_vec,
                    trio.snp.one = trio.snp.one,
                    trio.cis_gene.one = trio.cis_gene.one,
                    trio.trans_gene.one = trio.trans_gene.one
                )
            }
        }
    }

    buffer_n <- buffer_n + 1L
    result_buffer[[buffer_n]] <- bn_result

    if (buffer_n >= buffer_size) {
        flush_results()
    }

    if (((i / 50) %% 1) == 0) {
        add_log(paste0(i, "/", num_trios, " (", round((i / num_trios) * 100, 2), "%)"))
    }
}

flush_results()

add_log(paste0(num_trios, "/", num_trios, " (100%)"))
add_log("done!")