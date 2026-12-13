#' Proteomics Domain Analysis Module
#'
#' Target-ready wrapper for protein domain enrichment and functional feature
#' annotation. The step is opt-in: it queries biomaRt and UniProt online and has
#' no local annotation source, so it runs only when
#' \code{modes.proteomics.domain_analysis.enabled} is \code{true}.
#'
#' The report shows whatever is in the \code{domain_analysis} output directory,
#' so that directory is removed first. Otherwise a run with the step off, or
#' one where it fails, would present an earlier run's domains as its own.
#'
#' @param de_res  DE results list (with summary_df).
#' @param config  Full config list.
#' @param out_dir Proteomics output directory.
#' @return The list from \code{run_domain_analysis()}, or NULL when the step is
#'   not enabled, is skipped, or fails.
mod_proteomics_domain_analysis <- function(de_res, config, out_dir) {
    unlink(file.path(out_dir, "domain_analysis"), recursive = TRUE)

    if (!isTRUE(config$modes$proteomics$domain_analysis$enabled)) {
        message("Domain analysis not enabled ",
                "(modes.proteomics.domain_analysis.enabled is not true). Skipping.")
        return(NULL)
    }

    tryCatch(
        run_domain_analysis(de_res, config, out_dir),
        error = function(e) {
            message("Domain analysis failed: ", e$message)
            NULL
        }
    )
}
