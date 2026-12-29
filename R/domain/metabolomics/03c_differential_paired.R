# R/domain/metabolomics/03c_differential_paired.R
#
# Per-feature paired tests (paired t, Wilcoxon signed rank) on one contrast:
# the paired counterparts of de_t_test() and de_wilcoxon() of
# 03_differential.R, which are not changed. A paired analysis is a different
# function, not a mode of the unpaired one, and nothing falls back from one to
# the other.
#
# They need complete pairs: one sample per subject in each of the two groups
# of a contrast. Subject IDs are validated by de_block_factor()
# (03b_differential_blocked.R).


#' Within-subject log2 fold change of one feature
#'
#' The fold change of a paired test: log2 of the ratio of each subject's
#' numerator value to its denominator value, averaged over the subjects. It
#' uses the pairs the test uses and estimates the effect it tests, a
#' within-subject change. On log2 data it equals the mean within-pair
#' difference.
#'
#' A pair with a missing or non-positive value on either side has no log
#' ratio and is left out.
#'
#' @param num,den Linear-scale values of one feature in the numerator and the
#'   denominator group; element i of both belongs to the same subject.
#' @return The mean log2 ratio, or NA when no pair has one.
#' @examples
#' paired_log2_fc(c(4, 8), c(2, 2))
paired_log2_fc <- function(num, den) {
    ok <- is.finite(num) & is.finite(den) & num > 0 & den > 0
    if (!any(ok)) return(NA_real_)
    mean(log2(num[ok] / den[ok]))
}


#' Per-feature paired two-group test on one contrast
#'
#' The paired counterpart of \code{de_two_group()}, with the same output
#' columns. Samples are paired by subject ID; their order is irrelevant.
#'
#' A paired test needs complete pairs. A subject with more than one sample in
#' a group of the contrast stops the run. A subject seen in only one of the two
#' groups is left out of this contrast, and at least two complete pairs are
#' required. For a feature, a pair with a missing value on either side is left
#' out of that feature's test and of its fold change; so is, when
#' \code{mat_for_fc} is given, a pair whose linear value is missing or not
#' positive on either side, because it has no log ratio. The test and the fold
#' change of a feature therefore always use the same pairs. With fewer than two
#' pairs left the feature is not tested (NA) and is not counted in the
#' Benjamini-Hochberg adjustment.
#'
#' The fold change is the within-subject one: \code{paired_log2_fc()} of the
#' tested pairs when \code{mat_for_fc} is given, otherwise the mean within-pair
#' difference on the scale of \code{mat}.
#'
#' @param mat          Numeric matrix (features x samples) the test runs on.
#' @param condition    Factor of conditions, one per column of \code{mat}.
#' @param contrast_str Character, e.g. "B - A".
#' @param block        Subject ID of each column of \code{mat}.
#' @param mat_for_fc   Optional linear-scale matrix, rows and columns as
#'   \code{mat}, for the fold change.
#' @param test_fn      Function(vals_B, vals_A) running a paired test on values
#'   aligned by subject, returning list(statistic, p.value).
#' @return data.frame with feature_id, logFC, AveExpr, statistic, P.Value,
#'   adj.P.Val, in the row order of \code{mat}, with attribute
#'   \code{"pairing"}: list(n_pairs, n_incomplete), the complete pairs of the
#'   contrast and the subjects left out because they were seen in one group only.
de_paired_two_group <- function(mat, condition, contrast_str, block, mat_for_fc = NULL,
                                test_fn) {
    groups <- parse_metab_contrast(contrast_str)
    idx_A <- which(condition == groups$denominator)
    idx_B <- which(condition == groups$numerator)

    ids <- as.character(de_block_factor(block, ncol(mat)))
    repeated <- unique(c(ids[idx_A][duplicated(ids[idx_A])],
                         ids[idx_B][duplicated(ids[idx_B])]))
    if (length(repeated) > 0) {
        stop("paired DE: ", length(repeated), " subject(s) have more than one sample in a ",
             "group of contrast '", contrast_str, "' (e.g. ",
             paste(utils::head(repeated, 3), collapse = ", "), "). A paired test ",
             "takes one sample per subject and group; combine the replicates first, ",
             "or use limma, which accepts them.", call. = FALSE)
    }
    subjects <- intersect(ids[idx_B], ids[idx_A])
    if (length(subjects) < 2) {
        stop("paired DE: contrast '", contrast_str, "' has ", length(subjects),
             " complete pair(s); a paired test needs at least 2 subjects measured ",
             "in both groups.", call. = FALSE)
    }
    n_incomplete <- length(setdiff(union(ids[idx_A], ids[idx_B]), subjects))
    # Pair i of the numerator is pair i of the denominator from here on.
    idx_A <- idx_A[match(subjects, ids[idx_A])]
    idx_B <- idx_B[match(subjects, ids[idx_B])]

    res <- data.frame(
        feature_id = rownames(mat),
        logFC      = NA_real_,
        AveExpr    = NA_real_,
        statistic  = NA_real_,
        P.Value    = NA_real_,
        stringsAsFactors = FALSE
    )

    for (i in seq_len(nrow(mat))) {
        # The pairs observed on both sides for this feature: the test and the
        # fold change use exactly these.
        ok <- !is.na(mat[i, idx_A]) & !is.na(mat[i, idx_B])
        if (!is.null(mat_for_fc)) {
            # A value that is not positive has no log ratio. Its pair leaves
            # the test too, or the fold change would describe other subjects
            # than the p-value (a zero can be finite in `mat` after a
            # pseudocount).
            lin_A <- mat_for_fc[i, idx_A]
            lin_B <- mat_for_fc[i, idx_B]
            ok <- ok & is.finite(lin_A) & lin_A > 0 & is.finite(lin_B) & lin_B > 0
        }
        pair_A <- idx_A[ok]
        pair_B <- idx_B[ok]
        if (length(pair_A) == 0) next

        if (!is.null(mat_for_fc)) {
            res$logFC[i]   <- paired_log2_fc(mat_for_fc[i, pair_B], mat_for_fc[i, pair_A])
            res$AveExpr[i] <- log2(mean(c(mat_for_fc[i, pair_A], mat_for_fc[i, pair_B]),
                                        na.rm = TRUE))
        } else {
            res$logFC[i]   <- mean(mat[i, pair_B] - mat[i, pair_A])
            res$AveExpr[i] <- mean(c(mat[i, pair_A], mat[i, pair_B]))
        }
        if (length(pair_A) >= 2) {
            # A test that cannot run (e.g. identical differences) leaves NA.
            tt <- tryCatch(test_fn(mat[i, pair_B], mat[i, pair_A]),
                           error = function(e) NULL)
            if (!is.null(tt)) {
                res$statistic[i] <- tt$statistic
                res$P.Value[i]   <- tt$p.value
            }
        }
    }

    res$adj.P.Val <- stats::p.adjust(res$P.Value, method = "BH")
    attr(res, "pairing") <- list(n_pairs = length(subjects), n_incomplete = n_incomplete)
    res
}


#' Run paired t-tests per feature on a single contrast
#'
#' @inheritParams de_paired_two_group
#' @return As \code{de_paired_two_group()}.
#' @examples
#' mat <- matrix(c(1, 2, 3, 2.1, 3.3, 3.9), nrow = 1,
#'               dimnames = list("f1", paste0("s", 1:6)))
#' de_paired_t_test(mat, factor(rep(c("A", "B"), each = 3)), "B - A",
#'                  block = rep(c("S1", "S2", "S3"), 2))
de_paired_t_test <- function(mat, condition, contrast_str, block, mat_for_fc = NULL) {
    de_paired_two_group(mat, condition, contrast_str, block, mat_for_fc,
                        test_fn = function(b, a) stats::t.test(b, a, paired = TRUE))
}


#' Run Wilcoxon signed-rank tests per feature on a single contrast
#'
#' Normal approximation (\code{exact = FALSE}), as the unpaired
#' \code{de_wilcoxon()}.
#'
#' @inheritParams de_paired_two_group
#' @return As \code{de_paired_two_group()}.
de_paired_wilcoxon <- function(mat, condition, contrast_str, block, mat_for_fc = NULL) {
    de_paired_two_group(mat, condition, contrast_str, block, mat_for_fc,
                        test_fn = function(b, a) {
                            stats::wilcox.test(b, a, paired = TRUE, exact = FALSE)
                        })
}
