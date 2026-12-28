#' Collect the finished metabolomics objects that make up the run's omics bundle
#'
#' Packages what the run already computed; nothing is recalculated. Mirrors
#' \code{build_rnaseq_bundle_parts()} and \code{build_proteomics_bundle_parts()}.
#' Plot objects and output-file paths are dropped; every other field, and the
#' attributes of what is kept, is stored as the run produced it.
#'
#' \strong{pre} (\code{metab_pre}): \code{expr_raw}, \code{expr_filt},
#' \code{expr_log}, \code{expr_work}, \code{expr_unscaled}, \code{meta},
#' \code{row_data} and \code{info}. \code{expr_unscaled} is the matrix the
#' computed DE tests, but over every sample of the run: the configured QC
#' samples are dropped inside DE, so the exact samples tested are recorded in
#' \code{de$de_input$samples}. \code{info$normalization$transform} is the
#' configured transform. It is not necessarily the transform applied:
#' \code{tss}, \code{pqn}, \code{eigenms}, \code{eigenms_forced} and
#' \code{bio_factor} always apply \code{log2(x + pseudocount)}. Dropped:
#' \code{info$norm_comparison_file} (an output path). Added:
#' \code{info$qc_samples}, the IDs of the samples the run's config names as QC
#' (\code{metab_qc_flag_mask()}; empty when there are none). A reader that has
#' no \code{de$de_input$samples} to go by (pre-computed DE) excludes exactly
#' these, instead of re-deriving a rule from the recorded config.
#'
#' \strong{de} (\code{metab_de_res}): \code{de_tables}, \code{summary_df},
#' \code{method}, \code{padj_provenance}, \code{contrasts} and
#' \code{de_input}.
#' \itemize{
#'   \item \code{contrasts}: each contrast's expression ("<numerator> -
#'     <denominator>"), the label its table is stored under, and the condition
#'     column.
#'   \item \code{de_input}: the tested matrix's name, the biological samples
#'     it was restricted to, and where the fold changes came from. For the
#'     non-limma methods the tests run on \code{expr_unscaled} but the fold
#'     changes are linear-scale mean ratios from \code{expr_filt}.
#'   \item Pre-computed DE (\code{method = "precomputed"}): \code{contrasts}
#'     and \code{de_input} are NULL. The tables were imported, not produced from
#'     this run's matrices, and their labels come from file names, which do not
#'     establish direction.
#' }
#' Dropped: \code{de_model}, \code{plots}, \code{files}.
#'
#' \strong{enrichment} (\code{metab_enrichment_res}, when it ran): QEA, ssGSEA,
#' ORA and GSEA, dataset-wide and per contrast, with each method's
#' \code{provenance}. For ORA and GSEA the provenance holds the
#' feature-to-compound mapping, the metabolite-set definitions, the tested
#' universe and the reference files with their absolute paths and md5s. Those
#' paths are informational: they name where the file was on the machine that
#' ran it. Dropped: \code{plots} and \code{files}, at the top level and in
#' every \code{*_by_contrast} entry.
#'
#' \strong{Not included: mummichog.} Its results are not part of the bundle.
#' They stay in the run's own outputs (the engine's result files, the report,
#' the workbook, the TSV/CSV exports and the Shiny payload).
#'
#' @param pre Preprocessed metabolomics object (\code{metab_pre}).
#' @param de_res DE result (\code{metab_de_res}); at least one table in
#'   \code{de_tables} must have rows and a log2 fold change.
#' @param enrichment_res Enrichment result (\code{metab_enrichment_res}), or
#'   NULL.
#' @param config Validated config of the run.
#' @return Named list of bundle parts: \code{pre}, \code{de}, \code{config},
#'   and \code{enrichment} when present.
build_metabolomics_bundle_parts <- function(pre, de_res, enrichment_res = NULL,
                                            config) {
    assert_pre_contract(pre, stage = "metabolomics")
    # A contrast is usable when its table has rows and a fold change for at
    # least one feature. DE switched off (summary_df NULL, no tables) or every
    # table empty would publish a bundle holding nothing to integrate.
    tables <- if (is.list(de_res)) de_res$de_tables
    usable <- is.list(tables) && any(vapply(tables, function(t) {
        is.data.frame(t) && nrow(t) > 0L && any(!is.na(t$logFC))
    }, logical(1)))
    if (!usable) {
        stop("Metabolomics bundle: de_res has no usable contrast results (no ",
             "de_tables entry with rows and a log2 fold change), so there is ",
             "nothing to integrate. Check that DE is enabled and its messages; ",
             "expected the output of mod_metabolomics_de().", call. = FALSE)
    }
    assert_named_list(config, "config")

    # Fields are removed by assigning NULL, which keeps every attribute of the
    # object they are removed from.
    # A NULL entry (a method that did not run) is left as it is.
    if (is.list(pre$info)) pre$info$norm_comparison_file <- NULL
    mcfg <- config$modes$metabolomics
    pre$info$qc_samples <- as.character(
        pre$meta[[mcfg$effects$samples %||% "sample_id"]]
    )[metab_qc_flag_mask(pre$meta, mcfg[["qc"]])]
    de_res$de_model <- NULL
    de_res$plots    <- NULL
    de_res$files    <- NULL

    if (!is.null(enrichment_res)) {
        enrichment_res$plots <- NULL
        enrichment_res$files <- NULL
        for (nm in grep("_by_contrast$", names(enrichment_res), value = TRUE)) {
            for (ct in seq_along(enrichment_res[[nm]])) {
                if (is.list(enrichment_res[[nm]][[ct]])) {
                    enrichment_res[[nm]][[ct]]$plots <- NULL
                    enrichment_res[[nm]][[ct]]$files <- NULL
                }
            }
        }
    }

    parts <- list(
        pre        = pre,
        de         = de_res,
        enrichment = enrichment_res,
        config     = config[!startsWith(names(config), ".")]
    )
    Filter(Negate(is.null), parts)
}
