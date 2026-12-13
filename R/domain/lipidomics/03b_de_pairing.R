# R/domain/lipidomics/03b_de_pairing.R
#
# Paired differential analysis for lipidomics: how the config asks for it, and
# the dispatch to the paired engines (de_paired_t_test(), de_paired_wilcoxon(),
# fit_blocked_limma_contrasts() in R/domain/metabolomics/). The statistics live
# in those engines; nothing here recomputes a fold change, a p-value or a pair.
#
# Pairing is asked for explicitly with de$paired and de$pairing_col. It is
# never inferred from a column name, and a paired run that cannot be carried
# out stops; it does not fall back to the unpaired analysis. See ADR 0010.


#' Whether the lipidomics config asks for a paired design
#'
#' The one reading of \code{de$paired}. Every stage that behaves differently
#' for a paired study (differential analysis, PERMANOVA, the report) asks here.
#'
#' @param cfg The \code{modes$lipidomics} config block.
#' @return TRUE or FALSE. Stops when \code{de$paired} is not a single
#'   true/false value.
#' @examples
#' lipid_de_is_paired(list(de = list(paired = TRUE, pairing_col = "subject")))
lipid_de_is_paired <- function(cfg) {
    paired <- cfg$de$paired
    if (is.null(paired)) return(FALSE)
    if (!is.logical(paired) || length(paired) != 1L || is.na(paired)) {
        stop("lipidomics DE: de$paired must be true or false.", call. = FALSE)
    }
    paired
}


#' Resolve and check the pairing a lipidomics run asks for
#'
#' Called when the config is validated (with the configured transform) and
#' again by \code{run_lipidomics_de()} (with the transform the preprocessing
#' recorded), so the rules are written once.
#'
#' A paired run needs
#' \itemize{
#'   \item \code{de$pairing_col}: the metadata column holding the subject;
#'   \item a method with a paired form: \code{limma} (subject as a fixed
#'     effect), \code{t_test} (paired t-test) or \code{wilcoxon} (signed-rank
#'     test). \code{t_test_equal} has none;
#'   \item for \code{limma}, a log2 transform: its fold change is the model
#'     coefficient, which is a log2 fold change only on log2 data.
#' }
#'
#' @param cfg       The \code{modes$lipidomics} config block.
#' @param transform The transform of the tested matrix.
#' @return NULL for an unpaired run, otherwise list(column, method).
#' @examples
#' cfg <- list(de = list(method = "t_test", paired = TRUE, pairing_col = "subject"))
#' lipid_de_pairing(cfg, transform = "log2")
lipid_de_pairing <- function(cfg, transform) {
    if (!lipid_de_is_paired(cfg)) return(NULL)

    column <- cfg$de$pairing_col
    if (!is.character(column) || length(column) != 1L || is.na(column) || !nzchar(column)) {
        stop("lipidomics DE: de$paired is true, so de$pairing_col must name the metadata ",
             "column that holds the subject of each sample.", call. = FALSE)
    }

    method <- tolower(cfg$de$method %||% "limma")
    if (identical(method, "t_test_equal")) {
        stop("lipidomics DE: de$method 't_test_equal' has no paired form (a paired t-test ",
             "tests the within-subject differences, so it has no group variances to ",
             "assume equal). ",
             "Use 't_test' for the paired t-test, or set de$paired to false.", call. = FALSE)
    }
    transform <- tolower(transform %||% "none")
    if (identical(method, "limma") && !identical(transform, "log2")) {
        stop("lipidomics DE: paired limma needs normalization$transform 'log2' (it is '",
             transform, "'). Its fold change is the model coefficient, which is a log2 ",
             "fold change only on log2 data. Set the transform to 'log2', or use ",
             "'t_test' or 'wilcoxon'.", call. = FALSE)
    }
    list(column = column, method = method)
}


#' Name of the statistical test a lipidomics run applied
#'
#' The one place a method and a design become the name of a test, for the
#' report's Methods text.
#'
#' @param method \code{de_res$method}.
#' @param paired Whether the run was paired (\code{de_res$paired}).
#' @return Character scalar, a noun phrase that completes "tested with ...".
#' @examples
#' lipid_de_test_name("wilcoxon", paired = TRUE)
lipid_de_test_name <- function(method, paired = FALSE) {
    method <- tolower(method %||% "")
    if (isTRUE(paired)) {
        return(switch(method,
            limma    = "limma moderated t-tests with the subject as a fixed effect",
            t_test   = "the paired t-test",
            wilcoxon = "the Wilcoxon signed-rank test",
            method))
    }
    switch(method,
        t_test       = "Welch's t-test",
        t_test_equal = "Student's t-test (equal variances)",
        wilcoxon     = "the Wilcoxon rank-sum test",
        limma        = "limma moderated t-tests",
        method)
}


#' Why PERMANOVA is not run for a paired study
#'
#' @param column The pairing column.
#' @return Character scalar, plain text.
#' @examples
#' lipid_permanova_paired_note("subject")
lipid_permanova_paired_note <- function(column) {
    paste0("PERMANOVA was not run because this is a paired design (subject column '",
           column, "'). The test permutes the group labels freely across all samples, ",
           "which assumes the samples are independent; samples of the same subject are ",
           "not. The paired differential analysis accounts for the subject.")
}


#' Run the paired differential analysis of every contrast
#'
#' Dispatches to the paired engine of the method and collects what the report
#' states about the pairing. The engines pair by subject ID and stop on a
#' missing ID, a subject repeated within a group (paired tests), or a design
#' that cannot estimate a contrast (limma).
#'
#' @param mat        Tested matrix (features x samples): normalized, transformed.
#' @param condition  Factor of conditions, one per column of \code{mat}.
#' @param block      Subject ID of each column of \code{mat}.
#' @param contrasts  Character vector of contrasts, e.g. "B - A".
#' @param method     "limma", "t_test" or "wilcoxon".
#' @param mat_for_fc Normalized linear matrix for the fold change of the paired
#'   tests; not used by limma, which reports its coefficient.
#' @return list(de_tables, de_model, per_contrast): \code{de_tables} named by
#'   contrast label; \code{de_model} the limma fit of the first contrast, or
#'   NULL; \code{per_contrast} a data.frame(contrast, subjects_in_both,
#'   features_tested): the subjects measured in both groups of the contrast,
#'   and the features that got a p-value.
run_lipid_paired_de <- function(mat, condition, block, contrasts, method, mat_for_fc = NULL) {
    labels <- vapply(contrasts, make_contrast_label, character(1), USE.NAMES = FALSE)
    de_model <- NULL
    if (method == "limma") {
        res <- fit_blocked_limma_contrasts(mat, condition, block, unname(contrasts), labels)
        de_tables <- res$de_tables
        subjects  <- res$design$subjects_in_both
        de_model  <- res$fits[[1]]
    } else {
        engine <- switch(method, t_test = de_paired_t_test, wilcoxon = de_paired_wilcoxon)
        de_tables <- lapply(contrasts, function(ctr) {
            engine(mat, condition, ctr, block, mat_for_fc = mat_for_fc)
        })
        names(de_tables) <- labels
        subjects <- vapply(de_tables, function(tbl) attr(tbl, "pairing")$n_pairs, integer(1))
    }
    per_contrast <- data.frame(
        contrast         = labels,
        subjects_in_both = as.integer(subjects),
        features_tested  = unname(vapply(de_tables, function(tbl) sum(!is.na(tbl$P.Value)),
                                         integer(1))),
        stringsAsFactors = FALSE
    )
    rownames(per_contrast) <- NULL
    list(de_tables = de_tables, de_model = de_model, per_contrast = per_contrast)
}
