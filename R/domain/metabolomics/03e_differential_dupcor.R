# R/domain/metabolomics/03e_differential_dupcor.R
#
# Paired differential analysis with the subject as a random block: limma with
# a within-subject correlation estimated by limma::duplicateCorrelation()
# (fit_dupcor_limma_contrasts()). The alternative to the fixed-effect model of
# 03b_differential_blocked.R, chosen with de$pairing_model
# "duplicate_correlation" (metab_de_pairing(), 03d_de_pairing.R).
#
# The two models answer the same question differently. The fixed effect spends
# one parameter per subject and tests only within-subject differences. The
# random block spends none: it estimates one correlation shared by every
# feature, and gains residual degrees of freedom and between-subject
# information in exchange for that assumption. The per-feature correlations
# are kept so a report can say how well one shared value fits.


#' Fit limma with the subject as a random block and test every contrast
#'
#' One model, \code{~ condition}, fitted by generalised least squares with the
#' samples of a subject correlated. The correlation is estimated once, over all
#' features, by \code{limma::duplicateCorrelation()} (its consensus: a trimmed
#' mean on the Fisher-z scale), and the same value is used for every feature
#' and every contrast. Each contrast is then read as a coefficient of that
#' model with the contrast's denominator as the reference level, as in
#' \code{fit_blocked_limma_contrasts()}: exact for features with missing
#' values, where \code{limma::contrasts.fit()} is not.
#'
#' Compared with the fixed-effect model, the residual degrees of freedom are
#' those of \code{~ condition} (no parameter per subject), and samples of a
#' subject seen in one group only still contribute. The price is the shared
#' correlation: a feature whose own within-subject correlation differs from
#' the consensus gets a standard error that is off, in a direction set by the
#' design. Where subjects are measured in both groups of a contrast, a
#' consensus above the feature's own correlation makes it too small; where
#' subjects sit in one group only (repeats nested in subject), too large.
#' limma also treats the consensus as known, with no allowance for the
#' uncertainty of estimating it from few subjects.
#'
#' A feature is not tested (NA for logFC, statistic and p-value, and left out
#' of the Benjamini-Hochberg adjustment) when its observed samples cannot
#' estimate the contrast or leave it no residual degrees of freedom.
#'
#' @param mat       Numeric matrix (features x samples), log2 scale.
#' @param condition Condition of each column of \code{mat}.
#' @param block     Subject ID of each column of \code{mat}.
#' @param contrasts Character vector of two-group contrasts, e.g. \code{"B - A"}.
#' @param labels    Contrast names, one per contrast, unique.
#' @return list(\code{de_tables}, \code{fits}, \code{design},
#'   \code{correlation}): \code{de_tables} a list named by \code{labels} of
#'   data.frames with feature_id, logFC, AveExpr, statistic, P.Value,
#'   adj.P.Val, in the row order of \code{mat}; \code{fits} the
#'   \code{MArrayLM} of each contrast; \code{design} list(df_residual,
#'   n_subjects, subjects_in_both); \code{correlation} list(consensus,
#'   n_blocks, feature_quantiles = named q10/q25/q50/q75/q90 of the
#'   per-feature correlations, frac_negative).
#' @examples
#' mat <- matrix(c(1, 2, 3, 2.1, 3.3, 3.9, 5, 4, 6, 5.5, 4.2, 6.8,
#'                 2, 1, 4, 2.4, 1.6, 4.5), nrow = 3, byrow = TRUE,
#'               dimnames = list(c("f1", "f2", "f3"), paste0("s", 1:6)))
#' fit_dupcor_limma_contrasts(mat, rep(c("A", "B"), each = 3),
#'                            rep(c("S1", "S2", "S3"), 2), "B - A", "B_vs_A")$correlation
fit_dupcor_limma_contrasts <- function(mat, condition, block, contrasts, labels) {
    if (!requireNamespace("limma", quietly = TRUE)) {
        stop("Package 'limma' is required for limma DE.")
    }
    inputs <- paired_limma_inputs(mat, condition, contrasts, labels)
    condition <- inputs$condition
    groups <- inputs$groups
    block <- de_block_factor(block, ncol(mat))

    if (nlevels(block) < 2) {
        stop("paired DE (duplicateCorrelation): every sample has the same subject ID ('",
             levels(block), "'). The within-subject correlation needs at least two ",
             "subjects; check that de$pairing_col holds the subject.", call. = FALSE)
    }
    if (all(table(block) < 2)) {
        stop("paired DE (duplicateCorrelation): every subject has a single sample, so ",
             "there is no within-subject correlation to estimate. Check that ",
             "de$pairing_col holds the subject measured more than once.", call. = FALSE)
    }
    df_residual <- ncol(mat) - nlevels(condition)
    if (df_residual < 1) {
        stop("paired DE (duplicateCorrelation): ", ncol(mat), " sample(s) in ",
             nlevels(condition), " group(s) leave no residual degrees of freedom.",
             call. = FALSE)
    }

    design0 <- stats::model.matrix(~ 0 + condition)
    # limma would set the correlation to zero here with only a warning, and the
    # finite-value check below would pass it: an unblocked fit reported as a
    # random block.
    if (block_encoded_in_design(design0, block)) {
        stop("paired DE (duplicateCorrelation): the conditions already tell every ",
             "subject apart (each subject is seen in a single condition, with no ",
             "subject shared between conditions), so there is no within-subject ",
             "correlation to estimate and limma would fit as if unpaired. Check ",
             "that de$pairing_col holds the subject measured under the conditions ",
             "compared, not the condition itself.", call. = FALSE)
    }
    dc <- limma::duplicateCorrelation(mat, design0, block = block)
    rho <- dc$consensus.correlation
    if (!is.finite(rho)) {
        stop("paired DE (duplicateCorrelation): the consensus within-subject correlation ",
             "could not be estimated (got ", rho, "). Use de$pairing_model ",
             "'fixed_effect' instead.", call. = FALSE)
    }
    feature_cor <- tanh(dc$atanh.correlations)
    correlation <- list(
        consensus         = rho,
        n_blocks          = nlevels(block),
        feature_quantiles = stats::setNames(
            stats::quantile(feature_cor, c(0.1, 0.25, 0.5, 0.75, 0.9),
                            na.rm = TRUE, names = FALSE),
            c("q10", "q25", "q50", "q75", "q90")),
        frac_negative     = mean(feature_cor < 0, na.rm = TRUE)
    )

    de_tables <- list()
    fits <- list()
    for (i in seq_along(groups)) {
        g <- groups[[i]]
        # Same model for every contrast; the reference level makes this
        # contrast one of its coefficients.
        condition_i <- stats::relevel(condition, ref = g$denominator)
        design <- stats::model.matrix(~ condition_i)
        coef_index <- match(g$numerator, levels(condition_i))
        colnames(design) <- paste0("x", seq_len(ncol(design)))

        fit <- limma::eBayes(limma::lmFit(mat, design, block = block, correlation = rho))
        tt  <- limma::topTable(fit, coef = coef_index, number = Inf, sort.by = "none")
        tbl <- data.frame(
            feature_id = rownames(mat),
            logFC      = tt$logFC,
            AveExpr    = tt$AveExpr,
            statistic  = tt$t,
            P.Value    = tt$P.Value,
            adj.P.Val  = tt$adj.P.Val,
            stringsAsFactors = FALSE
        )
        testable <- blocked_coef_estimable(!is.na(mat), design, coef_index) &
            fit$df.residual >= 1
        tbl[!testable, c("logFC", "statistic", "P.Value")] <- NA_real_
        tbl$adj.P.Val <- stats::p.adjust(tbl$P.Value, method = "BH")
        de_tables[[labels[i]]] <- tbl
        fits[[labels[i]]] <- fit
    }

    subjects_in_both <- vapply(groups, function(g) {
        length(intersect(as.character(block[condition == g$numerator]),
                         as.character(block[condition == g$denominator])))
    }, integer(1))
    list(de_tables = de_tables, fits = fits,
         design = list(df_residual = df_residual, n_subjects = nlevels(block),
                       subjects_in_both = subjects_in_both),
         correlation = correlation)
}
