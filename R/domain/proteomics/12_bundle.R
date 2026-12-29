#' Collect the finished proteomics objects that make up the run's omics bundle
#'
#' Packages what the run already computed; nothing is recalculated. Mirrors
#' \code{build_rnaseq_bundle_parts()}.
#'
#' The \code{de} part keeps:
#' \itemize{
#'   \item \code{summary_df}: the across-imputation consensus summary (per
#'     protein and contrast: how many imputations passed, mean ratio, quantile
#'     p-value). It is not Rubin-pooled inference.
#'   \item \code{runs_de_tables}: the per-imputation DE tables behind it.
#'   \item \code{imputations}: the imputed matrices the DE was fitted on, as
#'     the DE step built them. They come from the measured \code{expr_filt}
#'     except under \code{batch_correction$de_mode = "legacy_corrected"},
#'     where they come from the batch-corrected values; either way these are
#'     the matrices actually fitted.
#'   \item \code{method}, \code{batch_design} and \code{contrasts} (the
#'     resolved contrast table the DE step used).
#' }
#' Left out: the model objects (\code{de_model}, \code{runs}), which integration
#' does not need and which would only make the bundle large, and the two
#' bookkeeping fields \code{load_config()} adds to the config
#' (\code{.config_path}, \code{.config_mtime}).
#'
#' \code{pathway_pooled} is the separate enrichment on the Rubin-pooled
#' ranking (\code{prot_pathway_pooled_res}); unlike \code{summary_df} it does
#' rest on Rubin's rules. It and \code{pathway} are included only when their
#' targets returned a result: both return NULL when skipped.
#'
#' @param pre Preprocessed proteomics object (\code{prot_pre}).
#' @param de_res DE result (\code{prot_de_res}), whose \code{summary_df} must
#'   have rows and at least one contrast with a log2 fold change.
#' @param pathway_res Enrichment result (\code{prot_pathway_res}), or NULL.
#' @param pathway_pooled_res Rubin-pooled-ranking enrichment
#'   (\code{prot_pathway_pooled_res}), or NULL.
#' @param config Validated config of the run.
#' @return Named list of bundle parts: \code{pre}, \code{de}, \code{config},
#'   and \code{pathway}, \code{pathway_pooled} when present.
build_proteomics_bundle_parts <- function(pre, de_res, pathway_res = NULL,
                                          pathway_pooled_res = NULL, config) {
    assert_pre_contract(pre, stage = "proteomics")
    # A contrast is usable when its consensus log2 fold change is there for at
    # least one protein. A summary without one -- every contrast skipped, a
    # header-only pre-computed file -- would be published holding nothing to
    # integrate.
    sdf <- if (is.list(de_res)) de_res$summary_df
    lfc_cols <- grep("^log2FC\\.imputs\\.", names(sdf), value = TRUE)
    usable <- is.data.frame(sdf) && nrow(sdf) > 0L &&
        any(vapply(lfc_cols, function(col) any(!is.na(sdf[[col]])), logical(1)))
    if (!usable) {
        stop("Proteomics bundle: de_res has no usable contrast results ",
             "(summary_df is missing, empty, or has no log2FC.imputs.<contrast> ",
             "column with values), so there is nothing to integrate. Check the ",
             "DE step's messages; expected the output of mod_proteomics_de().",
             call. = FALSE)
    }
    assert_named_list(config, "config")

    parts <- list(
        pre            = pre,
        de             = de_res[setdiff(names(de_res), c("de_model", "runs"))],
        pathway        = pathway_res,
        pathway_pooled = pathway_pooled_res,
        config         = config[!startsWith(names(config), ".")]
    )
    Filter(Negate(is.null), parts)
}
