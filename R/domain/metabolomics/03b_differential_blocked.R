# R/domain/metabolomics/03b_differential_blocked.R
#
# Paired / blocked differential analysis for the shared DE engines of
# 03_differential.R (used by metabolomics and lipidomics).
#
# A block is a subject measured more than once. Two analyses use it:
#   - the per-feature paired tests of de_two_group() (paired t, Wilcoxon signed
#     rank), which need complete pairs: one sample per subject in each of the
#     two groups of a contrast;
#   - limma with the subject as a fixed effect (fit_blocked_limma_contrasts()),
#     which needs the contrast to be estimable in the joint model. That is a
#     weaker requirement: subjects may be incomplete, may have replicates, and
#     a contrast can be estimable through a third group.
#
# Nothing here is switched on by a column name or falls back to an unpaired
# analysis. A caller passes `block` or does not; an invalid block stops.
#
# Subject IDs are used as factor levels, never passed through make.names():
# "S-1" and "S.1" are two subjects.


#' Check the subject ID of every sample and return it as a factor
#'
#' @param block Subject (block) ID of each sample, in column order of the
#'   matrix being tested.
#' @param n     Number of samples the IDs have to cover.
#' @return Factor of the IDs, white space trimmed, one level per subject.
#'   Stops when the length is wrong or when any sample has a missing or empty
#'   ID: a sample without a subject cannot be placed in a paired analysis, and
#'   guessing (its own subject? no pairing?) would change the test silently.
#' @examples
#' de_block_factor(c("S-1", "S.1", "S-1", "S.1"), 4)
de_block_factor <- function(block, n) {
    if (length(block) != n) {
        stop("paired DE: ", length(block), " subject ID(s) for ", n, " sample(s). ",
             "The pairing column must give one subject per sample, in the order ",
             "of the matrix columns.", call. = FALSE)
    }
    ids <- trimws(as.character(block))
    missing <- is.na(ids) | !nzchar(ids)
    if (any(missing)) {
        stop("paired DE: ", sum(missing), " of ", n, " sample(s) have no subject ID ",
             "in the pairing column. Every sample needs one; give a sample that ",
             "has no partner its own unique ID.", call. = FALSE)
    }
    factor(ids)
}


#' Within-subject log2 fold change of one feature
#'
#' The fold change of a paired analysis: for every subject observed in both
#' groups, log2 of the ratio of its numerator value to its denominator value
#' (the mean of its samples in a group, when it has replicates); then the mean
#' of those log ratios over the subjects. It uses the observations the paired
#' test uses and estimates the effect it tests, a within-subject change, in
#' log2 units whatever transform the test ran on.
#'
#' A subject seen in one group only, or whose value in a group is missing or
#' not positive, has no ratio and is left out.
#'
#' @param num,den   Linear-scale values of the numerator and denominator
#'   samples of one feature.
#' @param block_num,block_den Subject ID of each of those samples.
#' @return The mean log2 ratio, or NA when no subject has both values.
#' @examples
#' block_log2_ratio(c(4, 8), c(2, 2), c("S1", "S2"), c("S1", "S2"))
block_log2_ratio <- function(num, den, block_num, block_den) {
    mean_num <- tapply(num, as.character(block_num), mean, na.rm = TRUE)
    mean_den <- tapply(den, as.character(block_den), mean, na.rm = TRUE)
    subjects <- intersect(names(mean_num), names(mean_den))
    a <- mean_den[subjects]
    b <- mean_num[subjects]
    ok <- is.finite(a) & is.finite(b) & a > 0 & b > 0
    if (!any(ok)) return(NA_real_)
    mean(log2(b[ok] / a[ok]))
}


#' Check that a blocked design can estimate the requested contrasts
#'
#' The model is \code{~ 0 + condition + subject}. It is refused when
#' \itemize{
#'   \item it is rank-deficient: some group is confounded with the subjects
#'     (for example a group measured on subjects that appear in no other
#'     group, or every subject measured in one group only). limma would drop
#'     an aliased column and still report a number. A full-rank design is
#'     required even when the requested contrasts happen to be estimable, the
#'     rule the proteomics batch design follows (\code{assess_batch_design()});
#'   \item it leaves no residual degrees of freedom;
#'   \item every sample belongs to one subject, so there is no block to fit.
#' }
#' The message names the contrasts that cannot be estimated.
#'
#' @param condition Factor of conditions, one per sample.
#' @param block     Factor of subjects from \code{de_block_factor()}.
#' @param groups    List of \code{list(numerator, denominator)}, one per contrast.
#' @param labels    Contrast names, for the message.
#' @return list(df_residual, n_subjects, subjects_in_both): the residual degrees
#'   of freedom of the model, the number of subjects, and per contrast the
#'   number of subjects observed in both of its groups (0 is possible for a
#'   contrast estimated through a third group).
assess_blocked_design <- function(condition, block, groups, labels) {
    if (nlevels(block) < 2) {
        stop("paired DE: every sample has the same subject ID ('", levels(block),
             "'). A paired analysis needs at least two subjects; check that the ",
             "pairing column holds the subject and not, for example, the batch.",
             call. = FALSE)
    }
    design <- stats::model.matrix(~ 0 + condition + block)
    n_condition <- nlevels(condition)
    contrast_vectors <- vapply(groups, function(g) {
        v <- numeric(ncol(design))
        v[match(g$numerator, levels(condition))]   <- 1
        v[match(g$denominator, levels(condition))] <- -1
        v
    }, numeric(ncol(design)))

    if (qr(design)$rank < ncol(design)) {
        # A contrast is estimable iff it lies in the row space of the design.
        qr_rows <- qr(t(design))
        lost <- labels[apply(contrast_vectors, 2, function(v) {
            max(abs(qr.resid(qr_rows, v))) > 1e-8
        })]
        stop("paired DE: the design with the subject as a fixed effect is rank-deficient: ",
             "at least one group is confounded with the subjects, so a group difference ",
             "cannot be told from a subject difference.\n",
             if (length(lost) > 0) {
                 paste0("  Contrast(s) that cannot be estimated: ",
                        paste(lost, collapse = ", "), ".\n")
             } else {
                 "  The requested contrasts are estimable, but a full-rank design is required.\n"
             },
             "  A paired analysis needs every group to share subjects with the groups it ",
             "is compared with. Remove the groups measured on separate subjects, or run ",
             "the analysis unpaired.", call. = FALSE)
    }
    df_residual <- nrow(design) - ncol(design)
    if (df_residual < 1) {
        stop("paired DE: ", nrow(design), " samples for ", n_condition, " group(s) and ",
             nlevels(block), " subject(s) leave no residual degrees of freedom, so no ",
             "variance can be estimated.", call. = FALSE)
    }
    subjects_in_both <- vapply(groups, function(g) {
        length(intersect(as.character(block[condition == g$numerator]),
                         as.character(block[condition == g$denominator])))
    }, integer(1))
    list(df_residual = df_residual, n_subjects = nlevels(block),
         subjects_in_both = stats::setNames(subjects_in_both, labels))
}


#' Which features can estimate one coefficient from their observed samples
#'
#' \code{assess_blocked_design()} checks the design of all the samples. A
#' feature with missing values is fitted to fewer of them, and what is left
#' may no longer connect the two groups through a subject: for example a
#' feature seen only in the numerator for one subject and only in the
#' denominator for the others. \code{lmFit()} still returns a number for the
#' condition coefficient there (it aliases a subject column instead), a number
#' that mixes the group difference with a subject difference.
#'
#' A coefficient is estimable iff its unit vector lies in the row space of the
#' observed design. Features sharing a missingness pattern share the answer,
#' so it is worked out once per pattern.
#'
#' @param observed   Logical matrix (features x samples), TRUE where a value
#'   is present.
#' @param design     Design matrix, one row per sample.
#' @param coef_index Column of \code{design} holding the contrast.
#' @return Logical vector, one per feature.
blocked_coef_estimable <- function(observed, design, coef_index) {
    estimable <- rep(TRUE, nrow(observed))
    incomplete <- which(rowSums(!observed) > 0)
    if (length(incomplete) == 0) return(estimable)
    unit <- as.numeric(seq_len(ncol(design)) == coef_index)
    pattern <- apply(observed[incomplete, , drop = FALSE], 1, function(row) {
        paste(which(row), collapse = ",")
    })
    for (key in unique(pattern)) {
        rows <- observed[incomplete[match(key, pattern)], ]
        ok <- any(rows) &&
            max(abs(qr.resid(qr(t(design[rows, , drop = FALSE])), unit))) <= 1e-8
        estimable[incomplete[pattern == key]] <- ok
    }
    estimable
}


#' Fit limma with the subject as a fixed effect and test every contrast
#'
#' One model, \code{~ condition + subject}, fitted to all the samples given.
#' Each contrast is read as a coefficient of that model, written with the
#' contrast's denominator as the reference level: the fit is repeated per
#' contrast in a different parametrisation of the same model, so the residual
#' variance, its degrees of freedom and the moderation (\code{eBayes()} at its
#' defaults) are the same for every contrast of a run.
#'
#' Reading the contrast as a coefficient, and not through
#' \code{limma::contrasts.fit()}, matters here: with a non-orthogonal design
#' such as this one, \code{contrasts.fit()} is only approximate for features
#' with missing values, while a coefficient is exact.
#'
#' Subjects may be incomplete or replicated. A subject with a single sample
#' contributes nothing to any contrast; one seen in two of three groups
#' contributes to the contrast between those two.
#'
#' A feature whose missing values leave the contrast non-estimable from its
#' own observed samples (\code{blocked_coef_estimable()}) gets NA for logFC,
#' statistic and p-value, and is left out of the BH adjustment, as an untested
#' feature is in \code{de_two_group()}.
#'
#' @param mat       Numeric matrix (features x samples).
#' @param condition Factor of conditions, one per column of \code{mat}.
#' @param block     Subject ID of each column of \code{mat}.
#' @param contrasts Character vector of two-group contrasts, e.g. \code{"B - A"}.
#' @param labels    Contrast names, one per contrast, unique.
#' @param mat_for_fc Optional linear-scale matrix, rows and columns as
#'   \code{mat}. When given, \code{logFC} is the within-subject log2 fold
#'   change (\code{block_log2_ratio()}) over the observations that are not
#'   missing in \code{mat}, instead of the model coefficient.
#' @return list(\code{de_tables}, \code{fits}, \code{design}):
#'   \code{de_tables} a list named by \code{labels} of data.frames with
#'   feature_id, logFC, AveExpr, statistic, P.Value, adj.P.Val, in the row order
#'   of \code{mat}; \code{fits} the \code{MArrayLM} of each contrast;
#'   \code{design} the result of \code{assess_blocked_design()}.
#' @examples
#' mat <- matrix(c(1, 2, 3, 2.1, 3.3, 3.9, 5, 4, 6, 5.5, 4.2, 6.8), nrow = 2, byrow = TRUE,
#'               dimnames = list(c("f1", "f2"), paste0("s", 1:6)))
#' fit_blocked_limma_contrasts(mat, factor(rep(c("A", "B"), each = 3)),
#'                             rep(c("S1", "S2", "S3"), 2), "B - A", "B_vs_A")$de_tables
fit_blocked_limma_contrasts <- function(mat, condition, block, contrasts, labels,
                                        mat_for_fc = NULL) {
    if (!requireNamespace("limma", quietly = TRUE)) {
        stop("Package 'limma' is required for limma DE.")
    }
    if (length(contrasts) == 0 || length(contrasts) != length(labels)) {
        stop("paired limma DE: expected one name per contrast, got ", length(contrasts),
             " contrast(s) and ", length(labels), " name(s).")
    }
    if (anyNA(labels) || anyDuplicated(labels) > 0) {
        stop("paired limma DE: contrast names must be unique and non-missing.")
    }
    if (anyNA(condition) || length(condition) != ncol(mat)) {
        stop("paired limma DE: the condition must give one non-missing value per sample; got ",
             length(condition), " value(s), ", sum(is.na(condition)), " missing, for ",
             ncol(mat), " sample(s).")
    }
    condition <- droplevels(factor(condition))
    block <- de_block_factor(block, ncol(mat))

    groups <- lapply(contrasts, parse_metab_contrast)
    for (i in seq_along(groups)) {
        g <- groups[[i]]
        if (!all(c(g$numerator, g$denominator) %in% levels(condition)) ||
            identical(g$numerator, g$denominator)) {
            stop("paired limma DE: contrast '", contrasts[i], "' must compare two of the ",
                 "groups present (", paste(levels(condition), collapse = ", "),
                 "), written 'B - A'.", call. = FALSE)
        }
    }
    design_info <- assess_blocked_design(condition, block, groups, labels)

    de_tables <- list()
    fits <- list()
    for (i in seq_along(groups)) {
        g <- groups[[i]]
        # Same model for every contrast; the reference level makes this
        # contrast one of its coefficients.
        condition_i <- stats::relevel(condition, ref = g$denominator)
        design <- stats::model.matrix(~ condition_i + block)
        coef_index <- match(g$numerator, levels(condition_i))
        colnames(design) <- paste0("x", seq_len(ncol(design)))

        fit <- limma::eBayes(limma::lmFit(mat, design))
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
        if (!is.null(mat_for_fc)) {
            idx_num <- which(condition == g$numerator)
            idx_den <- which(condition == g$denominator)
            # Only the observations the model was fitted to.
            fc_values <- mat_for_fc
            fc_values[is.na(mat)] <- NA
            tbl$logFC <- vapply(seq_len(nrow(mat)), function(f) {
                block_log2_ratio(fc_values[f, idx_num], fc_values[f, idx_den],
                                 block[idx_num], block[idx_den])
            }, numeric(1))
        }
        estimable <- blocked_coef_estimable(!is.na(mat), design, coef_index)
        if (!all(estimable)) {
            tbl[!estimable, c("logFC", "statistic", "P.Value")] <- NA_real_
            tbl$adj.P.Val <- stats::p.adjust(tbl$P.Value, method = "BH")
        }
        de_tables[[labels[i]]] <- tbl
        fits[[labels[i]]] <- fit
    }
    list(de_tables = de_tables, fits = fits, design = design_info)
}
