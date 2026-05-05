add_log <- function(msg) {
    cat(
        paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " - ", msg, "\n"),
        file = snakemake@log[[1]],
        append = TRUE
    )
}

add_log("start script")

suppressMessages(library(data.table))
suppressMessages(library(dplyr))
suppressMessages(library(coloc))

# =========================
# helper functions
# =========================

check_required_cols <- function(dt, required_cols, label) {
    miss <- setdiff(required_cols, colnames(dt))
    if (length(miss) > 0) {
        stop(sprintf(
            "[%s] missing required columns: %s",
            label,
            paste(miss, collapse = ", ")
        ))
    }
}

make_dataset <- function(dt, trait_type = "quant", sdY = NULL, s = NULL) {
    # dt must contain:
    # SNP_id, SNP_pos, maf, beta, se, p, N

    ds <- list(
        snp     = dt$SNP_id,
        position = dt$SNP_pos,
        beta    = dt$beta,
        varbeta = (dt$se)^2,
        pvalues = dt$p,
        MAF     = dt$maf,
        N       = unique(dt$N)[1],
        type    = trait_type
    )

    if (trait_type == "quant") {
        # quant traits do not always require sdY; coloc may infer it from other inputs
        if (!is.null(sdY)) ds$sdY <- sdY
    }

    if (trait_type == "cc") {
        if (!is.null(s)) {
            ds$s <- s
        }
    }

    return(ds)
}

safe_coloc_abf <- function(ds1, ds2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5) {
    tryCatch(
        {
            suppressMessages(
                suppressWarnings(
                    capture.output(
                        res <- coloc.abf(
                            dataset1 = ds1,
                            dataset2 = ds2,
                            p1 = p1,
                            p2 = p2,
                            p12 = p12
                        )
                    )
                )
            )
            res
        },
        error = function(e) {
            list(error = conditionMessage(e))
        }
    )
}

# =========================
# load inputs
# =========================

add_log("reading input files")

eqtl_file <- snakemake@input[["eqtl"]]
gwas_file <- snakemake@input[["gwas"]]

eqtl <- fread(eqtl_file)
gwas <- fread(gwas_file)

required_cols <- c("gene_id", "SNP_id", "SNP_pos", "maf", "beta", "se", "p", "N")
check_required_cols(eqtl, required_cols, "eqtl")
check_required_cols(gwas, required_cols, "gwas")

# =========================
# parameters
# =========================

# trait type:
# 1: eQTL is usually quant
# 2: GWAS can be quant or cc
eqtl_type <- if (!is.null(snakemake@params[["eqtl_type"]])) snakemake@params[["eqtl_type"]] else "quant"
gwas_type <- if (!is.null(snakemake@params[["gwas_type"]])) snakemake@params[["gwas_type"]] else "quant"

# Optional parameters
eqtl_sdY <- if (!is.null(snakemake@params[["eqtl_sdY"]])) snakemake@params[["eqtl_sdY"]] else NULL
gwas_sdY <- if (!is.null(snakemake@params[["gwas_sdY"]])) snakemake@params[["gwas_sdY"]] else NULL
gwas_s   <- if (!is.null(snakemake@params[["gwas_s"]])) snakemake@params[["gwas_s"]] else NULL

p1  <- if (!is.null(snakemake@params[["p1"]])) snakemake@params[["p1"]] else 1e-4
p2  <- if (!is.null(snakemake@params[["p2"]])) snakemake@params[["p2"]] else 1e-4
p12 <- if (!is.null(snakemake@params[["p12"]])) snakemake@params[["p12"]] else 1e-5

min_overlap_snps <- if (!is.null(snakemake@params[["min_overlap_snps"]])) {
    as.integer(snakemake@params[["min_overlap_snps"]])
} else {
    50L
}

add_log(sprintf("eqtl_type = %s", eqtl_type))
add_log(sprintf("gwas_type = %s", gwas_type))
add_log(sprintf("min_overlap_snps = %d", min_overlap_snps))

if (gwas_type == "cc") {
    if (is.null(gwas_s)) {
        add_log("gwas_type = cc; gwas_s is not provided, proceed without s (allowed when beta/varbeta are available)")
    } else {
        add_log(sprintf("gwas_type = cc; using gwas_s = %s", as.character(gwas_s)))
    }
}

# =========================
# preprocess
# =========================

add_log("preprocessing input tables")

# Prevent numeric columns from being read as strings
num_cols <- c("SNP_pos", "maf", "beta", "se", "p", "N")
for (cc in num_cols) {
    eqtl[[cc]] <- as.numeric(eqtl[[cc]])
    gwas[[cc]] <- as.numeric(gwas[[cc]])
}

# Remove missing values
eqtl <- eqtl %>%
    filter(
        !is.na(gene_id), !is.na(SNP_id), !is.na(SNP_pos),
        !is.na(maf), !is.na(beta), !is.na(se), !is.na(p), !is.na(N)
    ) %>%
    filter(
        maf > 0, maf < 1,
        se > 0,
        p > 0, p < 1
    )

gwas <- gwas %>%
    filter(
        !is.na(gene_id), !is.na(SNP_id), !is.na(SNP_pos),
        !is.na(maf), !is.na(beta), !is.na(se), !is.na(p), !is.na(N)
    ) %>%
    filter(
        maf > 0, maf < 1,
        se > 0,
        p > 0, p < 1
    )

# Remove duplicated SNPs (if duplicated within the same gene, keep the first row)
eqtl <- eqtl %>%
    distinct(gene_id, SNP_id, .keep_all = TRUE)

gwas <- gwas %>%
    distinct(gene_id, SNP_id, .keep_all = TRUE)

genes <- intersect(unique(eqtl$gene_id), unique(gwas$gene_id))
add_log(sprintf("number of shared genes = %d", length(genes)))

# =========================
# run coloc
# =========================

add_log("running coloc.abf per gene")

res_list <- list()
snp_res_list <- list()

for (i in seq_along(genes)) {
    gene <- genes[i]

    if (i %% 100 == 0) {
        add_log(sprintf("processing gene %d / %d : %s", i, length(genes), gene))
    }

    eqtl_sub <- eqtl %>% filter(gene_id == gene)
    gwas_sub <- gwas %>% filter(gene_id == gene)

    # Get overlapping SNPs
    common_snps <- intersect(eqtl_sub$SNP_id, gwas_sub$SNP_id)

    if (length(common_snps) < min_overlap_snps) {
        res_list[[length(res_list) + 1]] <- data.frame(
            gene_id = gene,
            nsnps_input1 = nrow(eqtl_sub),
            nsnps_input2 = nrow(gwas_sub),
            nsnps_common = length(common_snps),
            PP.H0.abf = NA_real_,
            PP.H1.abf = NA_real_,
            PP.H2.abf = NA_real_,
            PP.H3.abf = NA_real_,
            PP.H4.abf = NA_real_,
            top_snp = NA_character_,
            top_snp_pph4 = NA_real_,
            status = sprintf("skip: overlap < %d", min_overlap_snps),
            stringsAsFactors = FALSE
        )
        next
    }

    eqtl_sub2 <- eqtl_sub %>%
        filter(SNP_id %in% common_snps) %>%
        arrange(SNP_id)

    gwas_sub2 <- gwas_sub %>%
        filter(SNP_id %in% common_snps) %>%
        arrange(SNP_id)

    # Sanity check: confirm SNP order is identical after sorting
    if (!identical(eqtl_sub2$SNP_id, gwas_sub2$SNP_id)) {
        res_list[[length(res_list) + 1]] <- data.frame(
            gene_id = gene,
            nsnps_input1 = nrow(eqtl_sub),
            nsnps_input2 = nrow(gwas_sub),
            nsnps_common = length(common_snps),
            PP.H0.abf = NA_real_,
            PP.H1.abf = NA_real_,
            PP.H2.abf = NA_real_,
            PP.H3.abf = NA_real_,
            PP.H4.abf = NA_real_,
            top_snp = NA_character_,
            top_snp_pph4 = NA_real_,
            status = "error: SNP order mismatch after intersect",
            stringsAsFactors = FALSE
        )
        next
    }

    ds1 <- make_dataset(
        dt = eqtl_sub2,
        trait_type = eqtl_type,
        sdY = eqtl_sdY
    )

    ds2 <- make_dataset(
        dt = gwas_sub2,
        trait_type = gwas_type,
        sdY = gwas_sdY,
        s = gwas_s
    )

    coloc_res <- safe_coloc_abf(
        ds1 = ds1,
        ds2 = ds2,
        p1 = p1,
        p2 = p2,
        p12 = p12
    )

    if ("error" %in% names(coloc_res)) {
        res_list[[length(res_list) + 1]] <- data.frame(
            gene_id = gene,
            nsnps_input1 = nrow(eqtl_sub),
            nsnps_input2 = nrow(gwas_sub),
            nsnps_common = length(common_snps),
            PP.H0.abf = NA_real_,
            PP.H1.abf = NA_real_,
            PP.H2.abf = NA_real_,
            PP.H3.abf = NA_real_,
            PP.H4.abf = NA_real_,
            top_snp = NA_character_,
            top_snp_pph4 = NA_real_,
            status = paste0("error: ", coloc_res$error),
            stringsAsFactors = FALSE
        )
        next
    }

    summ <- coloc_res$summary
    res_df <- coloc_res$results

    top_idx <- which.max(res_df$SNP.PP.H4)
    top_snp <- res_df$snp[top_idx]
    top_snp_pph4 <- res_df$SNP.PP.H4[top_idx]

    res_list[[length(res_list) + 1]] <- data.frame(
        gene_id = gene,
        nsnps_input1 = nrow(eqtl_sub),
        nsnps_input2 = nrow(gwas_sub),
        nsnps_common = length(common_snps),
        PP.H0.abf = unname(summ["PP.H0.abf"]),
        PP.H1.abf = unname(summ["PP.H1.abf"]),
        PP.H2.abf = unname(summ["PP.H2.abf"]),
        PP.H3.abf = unname(summ["PP.H3.abf"]),
        PP.H4.abf = unname(summ["PP.H4.abf"]),
        top_snp = top_snp,
        top_snp_pph4 = top_snp_pph4,
        status = "ok",
        stringsAsFactors = FALSE
    )

    snp_res_list[[length(snp_res_list) + 1]] <- res_df %>%
        mutate(gene_id = gene) %>%
        select(gene_id, everything())
}

# =========================
# output
# =========================

add_log("writing output files")

final_res <- bind_rows(res_list)

fwrite(final_res, snakemake@output[["summary"]], sep = "\t", quote = FALSE, na = "NA")

if (length(snp_res_list) > 0) {
    final_snp_res <- bind_rows(snp_res_list)
    fwrite(final_snp_res, snakemake@output[["snp_posterior"]], sep = "\t", quote = FALSE, na = "NA")
} else {
    file.create(snakemake@output[["snp_posterior"]])
}

add_log("finished")
