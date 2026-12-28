#' Collect the finished lipidomics objects that make up the run's omics bundle
#'
#' Packages what the run already computed; nothing is filtered, imputed,
#' rescaled or recalculated. Mirrors \code{build_metabolomics_bundle_parts()}.
#' The bundle holds the run's preprocessing, its native differential analysis
#' and its config. Multi-omics bundle mode can select it
#' (\code{R/domain/multiomics/00b_bundle_inputs.R}).
#'
#' \strong{pre} (\code{lipid_pre_bio}): the biological-samples view every
#' group analysis reads (ADR 0007), so pooled QC, QC and blank samples are not
#' among its samples; \code{info$technical_samples} names them when there were
#' any. Kept: \code{expr_raw} (linear, before feature filtering, so it can hold
#' more lipids than the rest), \code{expr_filt} (linear, filtered, missing
#' values as measured), \code{expr_log} (normalized and transformed, unscaled:
#' the matrix DE tests), \code{expr_norm_lin} (normalized, linear: what fold
#' changes and class totals are taken from), \code{expr_work} (scaled over the
#' biological samples), \code{meta}, \code{row_data} (feature IDs, shorthand
#' name, lipid class and its source, display name, category, chain and bond
#' annotation) and \code{info} (with the normalization applied). Dropped:
#' \code{pool_matrix} (the pools' raw intensities, for the pool CV QC) and
#' \code{normalization_eval} (the comparison of alternative normalizations,
#' with a matrix per method over every sample).
#'
#' \strong{de} (\code{lipid_de_res}): \code{de_tables}, \code{summary_df},
#' \code{method}, \code{fold_change_from}, \code{contrasts}, \code{de_input}
#' and, for a paired run, \code{paired} and \code{pairing}, as
#' \code{run_lipidomics_de()} returned them. Dropped: \code{de_model},
#' \code{plots}, \code{files}, and the limma fit each unpaired limma table
#' carries as its \code{"fit"} attribute; every other attribute (the paired
#' tests' \code{"pairing"}) is kept.
#'
#' \strong{Not included:} the class analysis (\code{lipid_class_res}) and the
#' lipid pathway module (\code{lipid_pathway_res}: reaction-ratio scores,
#' predicted enzymes, STRING network). Neither is a pathway enrichment; both
#' stay in the run's own outputs.
#'
#' \strong{Organism:} not recorded. A lipidomics config has no
#' \code{annotation$organism}; \code{pathway$organism} belongs to the optional
#' pathway module and is not evidence of the biological organism, so it is not
#' read as one. Bundle mode therefore takes the organism of a lipidomics
#' bundle from \code{modes.multiomics.organism}.
#'
#' Before anything is packaged, the alignment the pipeline already guarantees
#' is checked, and a mismatch stops instead of being repaired: every sample
#' matrix has the metadata's samples, in its order; \code{expr_filt},
#' \code{expr_log}, \code{expr_norm_lin} and \code{expr_work} have the lipids
#' of \code{row_data}, in its order, and \code{expr_raw} holds them all; the
#' recorded DE samples are the columns of the recorded DE matrix; each DE table
#' is keyed by its recorded contrast label and holds lipids of that matrix.
#'
#' @param pre Biological-samples view of the preprocessed lipidomics object
#'   (\code{lipid_pre_bio}).
#' @param de_res DE result (\code{lipid_de_res}); at least one table in
#'   \code{de_tables} must have rows and a log2 fold change.
#' @param config Validated config of the run.
#' @return Named list of bundle parts: \code{pre}, \code{de}, \code{config}.
build_lipidomics_bundle_parts <- function(pre, de_res, config) {
    assert_pre_contract(pre, stage = "lipidomics")
    tables <- if (is.list(de_res)) de_res$de_tables
    usable <- is.list(tables) && any(vapply(tables, function(t) {
        is.data.frame(t) && nrow(t) > 0L && any(!is.na(t$logFC))
    }, logical(1)))
    if (!usable) {
        stop("Lipidomics bundle: de_res has no usable contrast results (no ",
             "de_tables entry with rows and a log2 fold change), so there is ",
             "nothing to export. Check that DE is enabled and its messages; ",
             "expected the output of mod_lipidomics_de().", call. = FALSE)
    }
    if (!is.data.frame(de_res$contrasts) || !is.list(de_res$de_input)) {
        stop("Lipidomics bundle: de_res records no contrasts or DE input. Rebuild ",
             "lipid_de_res with the current run_lipidomics_de().", call. = FALSE)
    }
    assert_named_list(config, "config")

    fail <- function(...) stop("Lipidomics bundle: ", ..., call. = FALSE)
    sample_col <- config$modes$lipidomics$effects$samples %||% "sample_id"
    if (!sample_col %in% colnames(pre$meta)) {
        fail("the metadata has no sample column '", sample_col, "'.")
    }
    samples <- as.character(pre$meta[[sample_col]])
    features <- as.character(pre$row_data$feature_id)
    if (length(features) == 0 || anyNA(features) || anyDuplicated(features) > 0) {
        fail("row_data$feature_id must be present, complete and unique.")
    }
    sample_mats <- intersect(c("expr_raw", "expr_filt", "expr_log", "expr_norm_lin",
                               "expr_work"), names(pre))
    for (nm in sample_mats) {
        if (!identical(colnames(pre[[nm]]), samples)) {
            fail("the columns of ", nm, " are not the metadata's samples in its order.")
        }
    }
    for (nm in setdiff(sample_mats, "expr_raw")) {
        if (!identical(rownames(pre[[nm]]), features)) {
            fail("the rows of ", nm, " are not row_data$feature_id in its order.")
        }
    }
    if (!all(features %in% rownames(pre$expr_raw))) {
        fail(sum(!features %in% rownames(pre$expr_raw)), " filtered lipid(s) are not ",
             "rows of expr_raw.")
    }

    tested <- pre[[de_res$de_input$matrix]]
    if (is.null(tested) || !identical(de_res$de_input$samples, colnames(tested))) {
        fail("the recorded DE samples are not the columns of pre$",
             de_res$de_input$matrix, "; pass the lipid_pre_bio the DE tested.")
    }
    if (!identical(names(tables), de_res$contrasts$label)) {
        fail("the DE tables are not keyed by the recorded contrast labels.")
    }
    for (ct in names(tables)) {
        if (!all(as.character(tables[[ct]]$feature_id) %in% rownames(tested))) {
            fail("DE table '", ct, "' holds lipids that are not rows of pre$",
                 de_res$de_input$matrix, ".")
        }
    }

    # Fields and attributes are removed by assigning NULL, which keeps
    # everything else as the run produced it.
    pre$pool_matrix        <- NULL
    pre$normalization_eval <- NULL
    de_res$de_model <- NULL
    de_res$plots    <- NULL
    de_res$files    <- NULL
    for (ct in names(de_res$de_tables)) attr(de_res$de_tables[[ct]], "fit") <- NULL

    list(
        pre    = pre,
        de     = de_res,
        config = config[!startsWith(names(config), ".")]
    )
}
