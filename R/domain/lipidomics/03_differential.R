# R/domain/lipidomics/03_differential.R
#
# Differential expression analysis for lipidomics data.
# Reuses the metabolomics DE engine (de_limma, de_t_test, de_wilcoxon,
# build_de_summary, parse_metab_contrast, make_contrast_label,
# extract_contrast_table) but reads from config$modes$lipidomics.


# ---- public entry point -----------------------------------------------------

#' Run lipidomics differential analysis
#'
#' @param pre    List from preprocess_lipidomics() (pre contract).
#' @param config Full pipeline config.
#' @return list conforming to the DE contract:
#'   summary_df, method, de_tables, de_model
run_lipidomics_de <- function(pre, config) {
    cfg <- config$modes$lipidomics
    de_cfg <- cfg$de %||% list()

    method <- tolower(de_cfg$method %||% "limma")
    assert_one_of(method, "de$method", c("limma", "t_test", "t_test_equal", "wilcoxon"))

    condition_col <- de_cfg$condition_column %||% cfg$effects$color %||% "sample_type"
    sample_col <- cfg$effects$samples %||% "sample_id"

    contrasts <- de_cfg$contrasts
    if (is.null(contrasts) || length(contrasts) == 0) {
        stop("lipidomics DE: config$modes$lipidomics$de$contrasts is required.")
    }
    if (is.list(contrasts)) contrasts <- unlist(contrasts)

    mat  <- pre$expr_work
    mat_for_test <- pre$expr_log %||% mat
    meta <- pre$meta
    assert_numeric_matrix(mat_for_test, "lipid_expr_for_test")

    meta <- meta[match(colnames(mat_for_test), meta[[sample_col]]), , drop = FALSE]
    condition <- factor(meta[[condition_col]])

    # Thresholds
    padj_cutoff <- de_cfg$p_cutoff %||% 0.05
    if (!is.null(de_cfg$logfc_cutoff)) {
        log2fc_cut <- de_cfg$logfc_cutoff
    } else {
        linear_fc  <- de_cfg$linear_fc_cutoff %||% 1.5
        log2fc_cut <- log2(linear_fc)
    }

    # Fold change comes from the SAME matrix the test ran on (mat_for_test),
    # then expressed in log2 units by lipid_fc_to_log2_units(). Handing a *second*
    # matrix to the DE helpers is what let the reported direction contradict
    # the p-value: pre$expr_filt is neither sample-normalised nor imputed, so
    # the ratio of its group means disagreed in sign with the tested data (and
    # produced +/-Inf logFC when a group mean was zero/NA).
    # Ported from Dor's 1a02753 (origin/fix/metab-de-fold-change-and-transform).
    fc_transform <- pre$info$normalization$transform %||%
                    cfg$normalization$transform %||% "log2"
    message("lipidomics DE: fold change computed on the tested matrix ",
            "(transform = '", fc_transform, "')")

    # Optional paired / blocked design -- same convention as metabolomics: a
    # metadata column named pair_id / pair / pairing (or de$pairing_column).
    # Checked PER CONTRAST on the two groups being compared: used only when
    # every pair has samples in both groups, otherwise that contrast falls
    # back to the unpaired analysis (so one metadata file can serve paired and
    # unpaired comparisons).
    pair_col       <- lipid_resolve_pairing_column_metab(de_cfg, meta)
    paired_ctrs    <- character(0)
    n_pairs_by_ctr <- integer(0)
    if (!is.null(pair_col))
        message("lipidomics DE: pairing column '", pair_col, "' found -- ",
                "paired design is used for each contrast where the pairs are complete")

    de_tables <- list()
    de_model  <- NULL

    for (ctr in contrasts) {
        ctr_label <- lipid_make_contrast_label(ctr)

        mat_c  <- mat_for_test
        cond_c <- condition
        pair_c <- NULL
        if (!is.null(pair_col)) {
            ctr_groups <- trimws(strsplit(ctr, " - ")[[1]])
            sub <- which(as.character(condition) %in% ctr_groups)
            if (.lipid_pairing_block_valid(meta[[pair_col]][sub], droplevels(condition[sub]))) {
                pair_c <- as.character(meta[[pair_col]])
                if (method == "limma") {
                    # limma: fit on the two groups of this contrast only
                    mat_c  <- mat_for_test[, sub, drop = FALSE]
                    cond_c <- droplevels(condition[sub])
                    pair_c <- pair_c[sub]
                }
                paired_ctrs <- c(paired_ctrs, ctr_label)
                n_pairs_by_ctr[ctr_label] <- length(unique(trimws(as.character(meta[[pair_col]][sub]))))
            } else {
                message("lipidomics DE: '", pair_col, "' is not a valid crossed block for ",
                        ctr, " -> UNPAIRED")
            }
        }
        is_paired <- !is.null(pair_c)
        message("lipidomics DE [", method, if (is_paired) ", paired" else "", "]: ", ctr)

        tbl <- switch(method,
            limma        = lipid_de_limma(mat_c, cond_c, ctr, mat_for_fc = NULL, pair = pair_c),
            t_test       = lipid_de_t_test(mat_c, cond_c, ctr, mat_for_fc = NULL,
                                     pair = pair_c, paired = is_paired),
            t_test_equal = lipid_de_t_test_equal(mat_c, cond_c, ctr, mat_for_fc = NULL,
                                           pair = pair_c, paired = is_paired),
            wilcoxon     = lipid_de_wilcoxon(mat_c, cond_c, ctr, mat_for_fc = NULL,
                                       pair = pair_c, paired = is_paired)
        )
        tbl <- lipid_fc_to_log2_units(tbl, fc_transform, mat_c, cond_c, ctr)

        if (method == "limma" && is.null(de_model)) {
            de_model <- attr(tbl, "fit")
        }

        de_tables[[ctr_label]] <- tbl
    }

    summary_df <- lipid_build_de_summary(de_tables, padj_cutoff, log2fc_cut)

    message("lipidomics DE complete: ", nrow(summary_df), " features, ",
            sum(summary_df$pass_any_contrast == 1, na.rm = TRUE), " significant",
            if (length(paired_ctrs) > 0)
                paste0(" (paired: ", paste(paired_ctrs, collapse = ", "), ")") else "")

    list(
        summary_df       = summary_df,
        method           = method,
        de_tables        = de_tables,
        de_model         = de_model,
        paired           = length(paired_ctrs) > 0,
        pairing_column   = if (length(paired_ctrs) > 0) pair_col else NULL,
        paired_contrasts = paired_ctrs,
        n_pairs          = n_pairs_by_ctr
    )
}
