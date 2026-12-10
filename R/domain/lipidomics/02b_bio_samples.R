# R/domain/lipidomics/02b_bio_samples.R
#
# "Biological samples only" view of a lipidomics pre object.
#
# Pooled QC, QC and blank samples may stay in the data through normalization
# and the QC diagnostics, but must not take part in anything that compares or
# models the experimental groups: a pool is not a replicate of a group. Left
# in, it becomes an extra level of the limma design (its small variance pulls
# the pooled residual variance down and inflates significance) and an extra
# class in PLS-DA / Random Forest.
#
# Which samples are technical is decided by is_biological_sample(), the rule
# metabolomics differential abundance uses.
#
# Adapted from Ifat Gavish-Abramovich's lipid_biological_pre() (PR #496).


#' Which lipidomics samples are biological
#'
#' @param meta Sample metadata data.frame.
#' @param cfg  The \code{modes$lipidomics} config block.
#' @return Logical vector, one per row of \code{meta}: TRUE = biological. All
#'   TRUE when the metadata lacks the sample or condition column, so that data
#'   without a design is not emptied.
lipid_is_biological <- function(meta, cfg) {
    sample_col <- cfg$effects$samples %||% "sample_id"
    cond_col   <- cfg$de$condition_column %||% cfg$effects$color %||% "sample_type"
    if (is.null(meta) || !all(c(sample_col, cond_col) %in% colnames(meta))) {
        return(rep(TRUE, NROW(meta)))
    }
    is_biological_sample(meta, cond_col, sample_col,
                         qc_flag_column = cfg$qc$qc_flag_column)
}


#' Restrict a lipidomics pre object to its biological samples
#'
#' Every sample-indexed matrix and \code{meta} keep the biological samples
#' only. Feature scaling is recomputed on those samples, from \code{expr_log},
#' so the working matrix is centred and scaled over the samples that are
#' analysed rather than over a set that included the pools.
#'
#' @param pre    Result of \code{preprocess_lipidomics()}.
#' @param config Full pipeline config.
#' @return \code{pre}, unchanged when every sample is biological; otherwise
#'   restricted, with \code{info$n_samples} updated and
#'   \code{info$technical_samples} naming the samples left out.
#'   \code{pool_matrix} is kept as it is.
lipid_biological_pre <- function(pre, config) {
    cfg        <- config$modes$lipidomics
    sample_col <- cfg$effects$samples %||% "sample_id"
    meta   <- pre$meta
    is_bio <- lipid_is_biological(meta, cfg)
    if (all(is_bio)) return(pre)
    if (!any(is_bio)) {
        stop("lipidomics: no biological samples are left once QC, pool and blank ",
             "samples are set aside. Check the condition column ('",
             cfg$de$condition_column %||% cfg$effects$color %||% "sample_type",
             "') and the is_QC / is_blank flags in the metadata.", call. = FALSE)
    }

    keep_ids <- as.character(meta[[sample_col]][is_bio])
    left_out <- as.character(meta[[sample_col]][!is_bio])
    message(sprintf(
        "lipidomics: %d biological sample(s) analysed; %d QC / pool / blank sample(s) kept for QC only (%s)",
        length(keep_ids), length(left_out), paste(left_out, collapse = ", ")))

    for (nm in c("expr_raw", "expr_filt", "expr_log", "expr_norm_lin", "expr_work")) {
        if (!is.null(pre[[nm]])) pre[[nm]] <- pre[[nm]][, keep_ids, drop = FALSE]
    }
    scaling <- pre$info$normalization$scaling %||% "none"
    if (!identical(tolower(scaling), "none") && !is.null(pre$expr_log)) {
        pre$expr_work <- scale_metab(pre$expr_log, method = scaling)
    }
    pre$meta <- meta[is_bio, , drop = FALSE]
    pre$info$n_samples         <- length(keep_ids)
    pre$info$technical_samples <- left_out
    pre
}


#' The matrix lipid abundances are summed from
#'
#' Class, category and chain totals add intensities up, which needs a linear
#' scale and sample-normalized values: summing logs is meaningless, and raw
#' \code{expr_filt} would carry sample-loading differences into every total.
#'
#' @param pre Result of \code{preprocess_lipidomics()}.
#' @return \code{pre$expr_norm_lin} (features x samples).
lipid_abundance_matrix <- function(pre) {
    if (is.null(pre$expr_norm_lin)) {
        stop("lipidomics: pre$expr_norm_lin is missing. Rebuild lipid_pre with the ",
             "current preprocess_lipidomics().", call. = FALSE)
    }
    pre$expr_norm_lin
}
