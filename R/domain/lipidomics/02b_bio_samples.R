# R/domain/lipidomics/02b_bio_samples.R
#
# "Biological samples only" view of a lipidomics pre object.
#
# Pooled QC samples (and QC / blank samples) stay in the data through
# normalization and the QC diagnostics, but must NOT take part in any analysis
# that compares or models the experimental groups: a pool is not a replicate of
# a biological group, so it would otherwise show up as an extra class in the
# PLS-DA / Random Forest, as an extra level in the limma design (its tiny
# variance then lowers the pooled residual variance and inflates significance),
# and as an extra group in the group overviews.
#
# Same convention as metabolomics (QC-only samples are dropped after
# normalization); the QC modules keep using the full `pre`.


#' Which samples are biological (not QC / pool / blank)
#'
#' Uses lipid_identify_biological_samples() (QC / blank group labels, sample names
#' starting with "QC", is_QC / is_blank flags) and additionally treats samples
#' named "Pool..." or belonging to a "Pool" group as non-biological.
#' @return logical vector, one per row of \code{meta}.
lipid_is_biological <- function(meta, condition_col, sample_col) {
    is_bio <- lipid_identify_biological_samples(meta, condition_col, sample_col)
    cond <- trimws(as.character(meta[[condition_col]]))
    nm   <- trimws(as.character(meta[[sample_col]]))
    is_pool <- grepl("(^|_)(pool|pools|pooled)($|_)", cond, ignore.case = TRUE) |
               grepl("^pool", nm, ignore.case = TRUE)
    is_bio <- is_bio & !is_pool
    is_bio[is.na(is_bio)] <- FALSE
    is_bio
}


#' Restrict a lipidomics pre object to its biological samples
#'
#' @param pre    result of preprocess_lipidomics().
#' @param config full config.
#' @return \code{pre} with every sample-indexed matrix and \code{meta} restricted
#'   to the biological samples (unchanged when there are no QC / pool samples);
#'   \code{pool_matrix} is left untouched.
lipid_biological_pre <- function(pre, config) {
    cfg        <- config$modes$lipidomics
    sample_col <- cfg$effects$samples %||% "sample_id"
    cond_col   <- cfg$de$condition_column %||% cfg$effects$color %||% "sample_type"
    meta <- pre$meta
    if (is.null(meta) || !all(c(sample_col, cond_col) %in% colnames(meta))) return(pre)

    is_bio <- lipid_is_biological(meta, cond_col, sample_col)
    if (all(is_bio)) return(pre)
    if (!any(is_bio))
        stop("lipidomics: no biological samples left after excluding QC / pool / blank samples.")

    keep_ids <- as.character(meta[[sample_col]][is_bio])
    message(sprintf(
        "lipidomics: analysis uses %d biological sample(s); %d QC / pool / blank sample(s) kept for QC only (%s)",
        length(keep_ids), sum(!is_bio),
        paste(as.character(meta[[sample_col]][!is_bio]), collapse = ", ")))

    for (nm in c("expr_raw", "expr_filt", "expr_log", "expr_norm_lin", "expr_work")) {
        m <- pre[[nm]]
        if (!is.null(m)) pre[[nm]] <- m[, colnames(m) %in% keep_ids, drop = FALSE]
    }
    pre$meta <- meta[is_bio, , drop = FALSE]
    if (!is.null(pre$info)) {
        pre$info$n_samples          <- ncol(pre$expr_work)
        pre$info$n_qc_samples_dropped <- sum(!is_bio)
    }
    pre
}
