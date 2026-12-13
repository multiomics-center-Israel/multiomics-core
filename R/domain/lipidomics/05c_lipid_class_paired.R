# R/domain/lipidomics/05c_lipid_class_paired.R
#
# Paired statistics for the lipid class analysis. A paired study
# (de$paired, de$pairing_col: the same keys differential analysis reads, see
# ADR 0010) tests its class and chain totals with the paired engine of
# de$method. The engines are the ones differential analysis uses
# (R/domain/metabolomics/03b_, 03c_); no statistic is computed here.
#
# The totals are the same as in an unpaired run: sums of normalized linear
# intensities per sample (category_totals()), tested on log2(total + 1). The
# reported effect is on that scale too, and a paired run needs intensities
# without missing values (ADR 0011).


#' The pairing of a class analysis, aligned with its samples
#'
#' A paired class statistic compares a subject's total in one group with the
#' same subject's total in the other. \code{category_totals()} leaves a
#' missing intensity out of a total, so with missing values the two totals of a
#' subject can be sums over different lipids, and a category missing altogether
#' becomes a total of zero. A paired class analysis therefore needs a matrix
#' without missing values and stops otherwise; it does not test totals that are
#' not comparable. A zero in a complete matrix is a measured (or, with
#' \code{na_policy: zero}, a declared) zero and is analysed as one.
#'
#' @param cfg       The \code{modes$lipidomics} config block.
#' @param meta      Sample metadata, one row per analysed sample, in the order
#'   of the abundance matrix.
#' @param transform The transform the preprocessing recorded; passed to
#'   \code{lipid_de_pairing()}, which owns the pairing rules.
#' @param mat       The abundance matrix the totals are summed from.
#' @return NULL for an unpaired run, otherwise list(column, method, block):
#'   \code{block} the subject of each sample.
lipid_class_pairing <- function(cfg, meta, transform, mat) {
    pairing <- lipid_de_pairing(cfg, transform)
    if (is.null(pairing)) return(NULL)
    if (!pairing$column %in% colnames(meta)) {
        stop("lipid class analysis: de$pairing_col '", pairing$column, "' is not a column ",
             "of the sample metadata (", paste(colnames(meta), collapse = ", "), ").",
             call. = FALSE)
    }
    n_incomplete <- sum(rowSums(is.na(mat)) > 0)
    if (n_incomplete > 0) {
        stop("lipid class analysis: a paired class analysis needs normalized intensities ",
             "without missing values, and ", n_incomplete, " lipid(s) have some. A class ",
             "total leaves a missing lipid out, so the two totals of a subject would be ",
             "sums over different lipids.\n",
             "  Set normalization$na_policy to 'min_half' (the default of the config ",
             "template), 'lod' or 'zero' so that no missing value remains, or run the ",
             "study unpaired.", call. = FALSE)
    }
    c(pairing, list(block = meta[[pairing$column]]))
}


#' The test a class analysis applied to its totals, as a phrase
#'
#' The one place the report takes the name of the class-level test from.
#'
#' @param pairing \code{class_res$pairing}: NULL for an unpaired run, otherwise
#'   a list with \code{method}.
#' @return Character scalar that completes "Statistics: for each contrast, ...".
#' @examples
#' lipid_class_test_phrase(NULL)
#' lipid_class_test_phrase(list(method = "wilcoxon"))
lipid_class_test_phrase <- function(pairing = NULL) {
    if (is.null(pairing)) return("limma (moderated t-test) on log2(total + 1)")
    switch(pairing$method,
        limma    = "limma (moderated t-test) with the subject as a fixed effect, on log2(total + 1)",
        t_test   = "the paired t-test on log2(total + 1)",
        wilcoxon = "the Wilcoxon signed-rank test on log2(total + 1)")
}


#' Paired per-contrast statistics on category totals
#'
#' The paired counterpart of the limma fit in \code{category_contrast_stats()},
#' which calls it and returns the same columns. Every method tests
#' \code{log2(total + 1)} and reports its effect on that same scale:
#' \itemize{
#'   \item \code{limma}: the subject as a fixed effect
#'     (\code{fit_blocked_limma_contrasts()}); \code{log2FC} is the model
#'     coefficient.
#'   \item \code{t_test}, \code{wilcoxon}: the paired t-test or signed-rank
#'     test; \code{log2FC} is the mean over the pairs of
#'     \code{log2(total_num + 1) - log2(total_den + 1)}.
#' }
#' So \code{log2FC} is always a within-subject difference in
#' \code{log2(total + 1)}, the quantity the p-value is about. It is not
#' \code{log2} of a ratio of totals: the two differ when totals are small
#' against the pseudocount of 1, and can then differ in sign. No fold change is
#' taken from another matrix. A total of zero is the value 0 on this scale and
#' is tested like any other.
#'
#' A category that could not be tested has NA for \code{p_value} and
#' \code{fdr}, and is not counted in the Benjamini-Hochberg adjustment.
#'
#' @param y         Categories x samples, \code{log2(total + 1)}.
#' @param condition Group of each column.
#' @param contrasts data.frame(label, expression, num, den).
#' @param pairing   list(method, block) from \code{lipid_class_pairing()}.
#' @return data.frame(category, contrast, expression, num, den, log2FC,
#'   p_value, fdr).
category_paired_stats <- function(y, condition, contrasts, pairing) {
    condition <- factor(condition)
    tables <- if (pairing$method == "limma") {
        fit_blocked_limma_contrasts(y, condition, pairing$block, contrasts$expression,
                                    contrasts$label)$de_tables
    } else {
        engine <- switch(pairing$method, t_test = de_paired_t_test, wilcoxon = de_paired_wilcoxon)
        lapply(contrasts$expression, function(expression) {
            engine(y, condition, expression, pairing$block)
        })
    }
    res <- lapply(seq_len(nrow(contrasts)), function(i) {
        tbl <- tables[[i]]
        data.frame(category = rownames(y), contrast = contrasts$label[i],
                   expression = contrasts$expression[i],
                   num = contrasts$num[i], den = contrasts$den[i],
                   log2FC = tbl$logFC, p_value = tbl$P.Value,
                   fdr = stats::p.adjust(tbl$P.Value, method = "BH"),
                   stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, res)
    rownames(out) <- NULL
    out
}
