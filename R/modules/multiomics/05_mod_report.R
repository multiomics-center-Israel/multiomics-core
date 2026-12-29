#' Module: Multi-omics integration report
#'
#' Generates final HTML report summarizing all multi-omics integration results.
#'
#' @param run_dir Run output directory
#' @param config Full config object
#' @param config_file Path to config file
#' @return Path to rendered report (character)
mod_multiomics_report <- function(run_dir, config, config_file = NULL) {

    message("\n=== Generating Multi-Omics Report ===\n")

    report_path <- render_multiomics_report(
        run_dir = run_dir,
        config = config,
        config_file = config_file
    )

    message("Report generated: ", report_path)

    report_path
}


#' Module: Data-driven integration report for bundle mode
#'
#' Collects what the run's inputs and engines recorded
#' (\code{bundle_report_facts()}) and renders the bundle-mode template with it.
#' Renders also when an engine was skipped or failed: its status and reason are
#' shown in place of its results.
#'
#' @param run_dir Multi-omics output directory (holds \code{integration/}).
#' @param config Full config object.
#' @param loaded Output of \code{load_selected_bundles()}.
#' @param linked Output of \code{link_bundle_samples()}.
#' @param contrasts Output of \code{resolve_bundle_contrasts()}.
#' @param mae Union-sample MAE from \code{build_mae_from_bundles()}.
#' @param records Output of \code{read_engine_records()}.
#' @return Path to the rendered report (character).
mod_multiomics_bundle_report <- function(run_dir, config, loaded, linked, contrasts,
                                         mae, records) {
    seeds <- lapply(stats::setNames(records$engine, records$engine), function(e) {
        multiomics_engine_config(config, e)$modes$multiomics$engine$seed
    })
    facts <- bundle_report_facts(loaded, linked, contrasts, mae, records, config,
                                 file.path(run_dir, "integration"), seeds)
    render_multiomics_report(run_dir, config, template = .BUNDLE_REPORT_TEMPLATE,
                             params = list(facts = facts))
}
