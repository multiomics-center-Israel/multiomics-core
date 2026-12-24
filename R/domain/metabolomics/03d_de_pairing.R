# R/domain/metabolomics/03d_de_pairing.R
#
# Paired differential analysis: how a mode's config asks for it, and the
# dispatch to the paired engines (fit_blocked_limma_contrasts() in
# 03b_differential_blocked.R, de_paired_t_test() and de_paired_wilcoxon() in
# 03c_differential_paired.R). The statistics live in those engines; nothing
# here recomputes a fold change, a p-value or a pair.
#
# Shared by the modes that reuse the metabolomics DE engines. Each mode reads
# its own de block and names itself in the messages; the rules are the same.
#
# Pairing is asked for explicitly with de$paired and de$pairing_col. It is
# never inferred from a column name, and a paired run that cannot be carried
# out stops; it does not fall back to the unpaired analysis. See ADR 0010.


#' Whether a de config block asks for a paired design
#'
#' The one reading of \code{de$paired}.
#'
#' @param de_cfg The mode's \code{de} config block (may be NULL).
#' @param mode   Mode name for the message, e.g. \code{"lipidomics"}.
#' @return TRUE or FALSE. Stops when \code{de$paired} is not a single
#'   true/false value.
#' @examples
#' de_is_paired(list(paired = TRUE, pairing_col = "subject"), "metabolomics")
de_is_paired <- function(de_cfg, mode) {
    paired <- de_cfg$paired
    if (is.null(paired)) return(FALSE)
    if (!is.logical(paired) || length(paired) != 1L || is.na(paired)) {
        stop(mode, " DE: de$paired must be true or false.", call. = FALSE)
    }
    paired
}


#' Resolve and check the pairing a run asks for
#'
#' Called when the config is validated (with the configured transform) and
#' again when differential analysis runs (with the transform the preprocessing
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
#' @param de_cfg        The mode's \code{de} config block (may be NULL).
#' @param transform     The transform of the tested matrix.
#' @param mode          Mode name for the messages, e.g. \code{"lipidomics"}.
#' @param transform_key Config key of the transform in this mode, for the
#'   message, e.g. \code{"normalization$transform"}.
#' @return NULL for an unpaired run, otherwise list(column, method).
#' @examples
#' de_pairing(list(method = "t_test", paired = TRUE, pairing_col = "subject"),
#'            transform = "log2", mode = "metabolomics",
#'            transform_key = "preprocessing$transform")
de_pairing <- function(de_cfg, transform, mode, transform_key) {
    if (!de_is_paired(de_cfg, mode)) return(NULL)

    column <- de_cfg$pairing_col
    if (!is.character(column) || length(column) != 1L || is.na(column) || !nzchar(column)) {
        stop(mode, " DE: de$paired is true, so de$pairing_col must name the metadata ",
             "column that holds the subject of each sample.", call. = FALSE)
    }

    method <- tolower(de_cfg$method %||% "limma")
    if (identical(method, "t_test_equal")) {
        stop(mode, " DE: de$method 't_test_equal' has no paired form (a paired t-test ",
             "tests the within-subject differences, so it has no group variances to ",
             "assume equal). ",
             "Use 't_test' for the paired t-test, or set de$paired to false.", call. = FALSE)
    }
    transform <- tolower(transform %||% "none")
    if (identical(method, "limma") && !identical(transform, "log2")) {
        stop(mode, " DE: paired limma needs ", transform_key, " 'log2' (it is '",
             transform, "'). Its fold change is the model coefficient, which is a log2 ",
             "fold change only on log2 data. Set the transform to 'log2', or use ",
             "'t_test' or 'wilcoxon'.", call. = FALSE)
    }
    list(column = column, method = method)
}


#' Name of the statistical test a run applied
#'
#' The one place a method and a design become the name of a test, for the
#' report's Methods text.
#'
#' @param method \code{de_res$method}.
#' @param paired Whether the run was paired (\code{de_res$paired}).
#' @param model  Paired limma model (\code{de_res$pairing$model}):
#'   \code{"fixed_effect"} (also when NULL) or \code{"duplicate_correlation"}.
#' @return Character scalar, a noun phrase that completes "tested with ...".
#' @examples
#' de_test_name("wilcoxon", paired = TRUE)
#' de_test_name("limma", paired = TRUE, model = "duplicate_correlation")
de_test_name <- function(method, paired = FALSE, model = NULL) {
    method <- tolower(method %||% "")
    if (isTRUE(paired)) {
        if (identical(method, "limma") && identical(model, "duplicate_correlation")) {
            return(paste("limma moderated t-tests with the subject as a random block",
                         "(within-subject correlation from duplicateCorrelation)"))
        }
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


#' Run the paired differential analysis of every contrast
#'
#' Dispatches to the paired engine of the method and collects what a report
#' states about the pairing. The engines pair by subject ID and stop on a
#' missing ID, a subject repeated within a group (paired tests), or a design
#' that cannot estimate a contrast (limma).
#'
#' @param mat        Tested matrix (features x samples): normalized, transformed.
#' @param condition  Factor of conditions, one per column of \code{mat}.
#' @param block      Subject ID of each column of \code{mat}.
#' @param contrasts  Character vector of contrasts, e.g. "B - A".
#' @param labels     Contrast names, one per contrast; they key
#'   \code{de_tables}, so a caller's own contrast names are kept as given.
#' @param method     "limma", "t_test" or "wilcoxon".
#' @param mat_for_fc Linear matrix for the fold change of the paired tests, or
#'   NULL for the mean within-pair difference on the scale of \code{mat}; not
#'   used by limma, which reports its coefficient.
#' @param model      Paired limma model: \code{"fixed_effect"} (default,
#'   \code{fit_blocked_limma_contrasts()}) or \code{"duplicate_correlation"}
#'   (\code{fit_dupcor_limma_contrasts()}). Ignored by the paired tests.
#' @return list(de_tables, de_model, per_contrast, correlation):
#'   \code{correlation} is the within-subject correlation of a
#'   \code{"duplicate_correlation"} fit (see \code{fit_dupcor_limma_contrasts()}),
#'   otherwise NULL; \code{de_tables} named by
#'   \code{labels}; \code{de_model} the limma fit of the first contrast, or
#'   NULL; \code{per_contrast} a data.frame(contrast, subjects_in_both,
#'   features_tested): the subjects measured in both groups of the contrast,
#'   and the features that got a p-value.
#' @examples
#' mat <- matrix(c(1, 2, 3, 2.1, 3.3, 3.9, 5, 4, 6, 5.5, 4.2, 6.8), nrow = 2, byrow = TRUE,
#'               dimnames = list(c("f1", "f2"), paste0("s", 1:6)))
#' run_paired_de(mat, factor(rep(c("A", "B"), each = 3)), rep(c("S1", "S2", "S3"), 2),
#'               "B - A", "after_vs_before", "t_test")$per_contrast
run_paired_de <- function(mat, condition, block, contrasts, labels, method, mat_for_fc = NULL,
                          model = "fixed_effect") {
    if (length(labels) != length(contrasts)) {
        stop("paired DE: expected one name per contrast, got ", length(contrasts),
             " contrast(s) and ", length(labels), " name(s).", call. = FALSE)
    }
    labels <- unname(as.character(labels))
    de_model <- NULL
    correlation <- NULL
    if (method == "limma") {
        engine <- if (identical(model, "duplicate_correlation")) {
            fit_dupcor_limma_contrasts
        } else {
            fit_blocked_limma_contrasts
        }
        res <- engine(mat, condition, block, unname(contrasts), labels)
        correlation <- res$correlation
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
    list(de_tables = de_tables, de_model = de_model, per_contrast = per_contrast,
         correlation = correlation)
}


# ---- metabolomics -----------------------------------------------------------

#' Resolve and check the pairing a metabolomics run asks for
#'
#' The one reading of the metabolomics pairing config: config validation,
#' \code{mod_metabolomics_de()} and \code{run_metabolomics_de()} (main analysis
#' and mummichog's own feature population) all ask here. Adds to the shared
#' rules of \code{de_pairing()}:
#' \itemize{
#'   \item pre-computed DE tables (\code{files$de_table}) cannot be paired:
#'     this run did not compute them, so it cannot say how they were tested;
#'   \item every paired method needs \code{preprocessing$transform: "log2"},
#'     not only limma. Metabolomics has no normalized linear-scale matrix, so
#'     the fold change of a paired test is the mean within-pair difference of
#'     the tested (normalized, log2) matrix, which is a log2 fold change only
#'     on log2 data.
#' }
#'
#' \code{de$pairing_model} chooses the limma model: \code{"fixed_effect"}
#' (default; subject as a fixed effect) or \code{"duplicate_correlation"}
#' (subject as a random block, one within-subject correlation shared by all
#' features). Only limma has the choice; any other value, or
#' \code{"duplicate_correlation"} with another method or an unpaired run, stops.
#'
#' The transform is the configured one, read with the default the
#' preprocessing uses (\code{"log2"}). Requiring it to be \code{"log2"} is
#' sufficient on every path: the normalizations that ignore the setting
#' (\code{tss}, \code{pqn}, \code{eigenms}, \code{eigenms_forced},
#' \code{bio_factor}) always apply log2 themselves.
#'
#' @param cfg       The \code{modes$metabolomics} config block.
#' @param transform The configured transform (\code{preprocessing$transform},
#'   or \code{pre$info$normalization$transform}, which records it).
#' @return NULL for an unpaired run, otherwise list(column, method, model);
#'   \code{model} is NULL for the paired tests.
#' @examples
#' metab_de_pairing(list(de = list(method = "wilcoxon", paired = TRUE,
#'                                 pairing_col = "Pair_no")), "log2")
#' metab_de_pairing(list(de = list(method = "limma", paired = TRUE, pairing_col = "Pair_no",
#'                                 pairing_model = "duplicate_correlation")), "log2")
metab_de_pairing <- function(cfg, transform) {
    model <- cfg$de$pairing_model %||% "fixed_effect"
    if (!is.character(model) || length(model) != 1L || is.na(model) ||
        !model %in% c("fixed_effect", "duplicate_correlation")) {
        stop("metabolomics DE: de$pairing_model must be 'fixed_effect' or ",
             "'duplicate_correlation'.", call. = FALSE)
    }
    if (!de_is_paired(cfg$de, "metabolomics")) {
        if (identical(model, "duplicate_correlation")) {
            stop("metabolomics DE: de$pairing_model is 'duplicate_correlation', but ",
                 "de$paired is not true. Set de$paired: true and de$pairing_col, or ",
                 "remove de$pairing_model.", call. = FALSE)
        }
        return(NULL)
    }

    de_files <- unlist(cfg$files[["de_table"]])
    if (length(de_files) > 0 && all(nzchar(de_files))) {
        stop("metabolomics DE: de$paired is true, but files$de_table supplies ",
             "pre-computed DE tables. This run did not compute them, so it cannot ",
             "pair them or say how they were tested. Remove files$de_table to let ",
             "the pipeline run the paired analysis, or set de$paired to false.",
             call. = FALSE)
    }

    transform <- tolower(transform %||% "log2")
    pairing <- de_pairing(cfg$de, transform, "metabolomics", "preprocessing$transform")
    if (!identical(transform, "log2")) {
        stop("metabolomics DE: a paired '", pairing$method, "' needs ",
             "preprocessing$transform 'log2' (it is '", transform, "'). Its fold ",
             "change is the mean within-pair difference of the tested matrix, which ",
             "is a log2 fold change only on log2 data. Set the transform to 'log2', ",
             "or set de$paired to false.", call. = FALSE)
    }
    if (identical(model, "duplicate_correlation") && !identical(pairing$method, "limma")) {
        stop("metabolomics DE: de$pairing_model 'duplicate_correlation' is a limma model, ",
             "but de$method is '", pairing$method, "'. Use de$method 'limma', or remove ",
             "de$pairing_model.", call. = FALSE)
    }
    # Only limma has a model to choose; the paired tests record none.
    pairing$model <- if (identical(pairing$method, "limma")) model
    pairing
}
