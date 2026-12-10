# R/domain/lipidomics/03_differential.R
#
# Differential expression analysis for lipidomics data.
# Reuses the metabolomics DE engine (de_limma, de_t_test, de_wilcoxon,
# build_de_summary, parse_metab_contrast, make_contrast_label,
# extract_contrast_table) but reads from config$modes$lipidomics.


# ---- public entry point -----------------------------------------------------

#' Run lipidomics differential analysis
#'
#' Tests the normalized, transformed, unscaled matrix (\code{expr_log}).
#' Fold changes describe the same normalized data, in log2 units whatever the
#' transform:
#' \itemize{
#'   \item limma on a log2 transform: the model's own coefficient (difference of
#'     mean log2 normalized intensity);
#'   \item every other case: log2 of the ratio of group mean normalized
#'     intensities, from \code{expr_norm_lin}.
#' }
#' They are never taken from \code{expr_filt}, which is not sample-normalized
#' and still holds the zeros and NAs the missing-value policy replaces.
#'
#' \code{pre} must hold the samples to test: the pipeline passes
#' \code{lipid_biological_pre()}, so QC pools are not a level of the design.
#'
#' @param pre    List from preprocess_lipidomics() (pre contract).
#' @param config Full pipeline config.
#' @return list conforming to the DE contract:
#'   summary_df, method, de_tables, de_model, plus \code{fold_change_from}
#'   (\code{"limma_model"} or \code{"expr_norm_lin"}).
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

    transform <- tolower(pre$info$normalization$transform %||% "none")
    fc_from_model <- method == "limma" && identical(transform, "log2")
    mat_for_fc <- if (fc_from_model) NULL else pre$expr_norm_lin
    if (!fc_from_model && is.null(mat_for_fc)) {
        stop("lipidomics DE: pre$expr_norm_lin is missing, so fold changes cannot be ",
             "computed on normalized intensities. Rebuild lipid_pre with the ",
             "current preprocess_lipidomics().", call. = FALSE)
    }
    if (!fc_from_model) {
        mat_for_fc <- mat_for_fc[rownames(mat_for_test), colnames(mat_for_test), drop = FALSE]
    }

    de_tables <- list()
    de_model  <- NULL

    for (ctr in contrasts) {
        ctr_label <- make_contrast_label(ctr)
        message("lipidomics DE [", method, "]: ", ctr)

        tbl <- switch(method,
            limma        = de_limma(mat_for_test, condition, ctr, mat_for_fc = mat_for_fc),
            t_test       = de_t_test(mat_for_test, condition, ctr, mat_for_fc = mat_for_fc),
            t_test_equal = de_t_test_equal(mat_for_test, condition, ctr, mat_for_fc = mat_for_fc),
            wilcoxon     = de_wilcoxon(mat_for_test, condition, ctr, mat_for_fc = mat_for_fc)
        )

        if (method == "limma" && is.null(de_model)) {
            de_model <- attr(tbl, "fit")
        }

        de_tables[[ctr_label]] <- tbl
    }

    # The same resolver the Excel export uses, so the pass flags and the
    # workbook's cutoff sheet cannot disagree about raw vs adjusted p.
    summary_df <- build_de_summary(de_tables, padj_cutoff, log2fc_cut,
                                   use_adjusted_pval = de_uses_adjusted_p(de_cfg, "lipidomics"))

    message("lipidomics DE complete: ", nrow(summary_df), " features, ",
            sum(summary_df$pass_any_contrast == 1, na.rm = TRUE), " significant")

    list(
        summary_df = summary_df,
        method     = method,
        de_tables  = de_tables,
        de_model   = de_model,
        fold_change_from = if (fc_from_model) "limma_model" else "expr_norm_lin"
    )
}
