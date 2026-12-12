#' Module: Consensus and Stability Analysis
#'
#' Compares results across integration methods and assesses stability.
#' Runs AFTER integration methods (MOFA, DIABLO, SNF) complete.
#'
#' Includes:
#'   - Method comparison (sample clustering, feature importance)
#'   - Consensus patterns (features/clusters robust across methods)
#'   - Method-specific patterns
#'   - Meta-integration of latent factors
#'   - Bootstrap feature stability
#'   - K-fold cross-validation stability
#'   - Cluster stability assessment
#'
#' @param harmonization_res Output from mod_multiomics_harmonization()
#' @param integration_res Output from mod_multiomics_integration()
#' @param config Full config object
#' @param out_dir Output directory
#' @return List with: consensus_results, stability_results, summary
mod_multiomics_consensus <- function(harmonization_res, integration_res,
                                      config, out_dir) {

    message("\n=== Consensus and Stability Analysis ===\n")

    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    mae <- harmonization_res$mae
    cfg <- config$modes$multiomics %||% list()

    results <- list()

    # 1. Integration consensus analysis
    # The report reads these files by name, so every path that does not produce
    # a complete set clears them rather than leave an earlier run's.
    consensus_dir <- file.path(out_dir, "consensus")
    if (cfg$consensus$run_consensus %||% TRUE) {
        message("\nRunning integration consensus analysis...")
        dir.create(consensus_dir, showWarnings = FALSE)

        # Build integration results list for consensus
        integration_results <- list(
            mofa = integration_res$mofa_results,
            diablo = integration_res$diablo_results,
            snf = integration_res$snf_results
        )

        results$consensus <- tryCatch({
            run_integration_consensus(
                integration_results = integration_results,
                mae = mae,
                config = config,
                out_dir = consensus_dir
            )
        }, error = function(e) {
            warning("Consensus analysis failed: ", e$message)
            clear_consensus_outputs(consensus_dir)
            NULL
        })
    } else {
        message("\nConsensus analysis disabled in config. Skipping.")
        clear_consensus_outputs(consensus_dir)
        results$consensus <- NULL
    }

    # 2. Stability analysis
    if (cfg$stability$run_stability %||% TRUE) {
        message("\nRunning stability analysis...")
        stability_dir <- file.path(out_dir, "stability")
        dir.create(stability_dir, showWarnings = FALSE)

        # Build integration results list
        integration_results <- list(
            mofa = integration_res$mofa_results,
            diablo = integration_res$diablo_results,
            snf = integration_res$snf_results
        )

        # Get feature data from integration module
        feature_data <- integration_res$feature_selection

        results$stability <- tryCatch({
            run_stability_analysis(
                mae = mae,
                feature_data = feature_data,
                integration_results = integration_results,
                config = config,
                out_dir = stability_dir
            )
        }, error = function(e) {
            warning("Stability analysis failed: ", e$message)
            NULL
        })
    } else {
        message("\nStability analysis disabled in config. Skipping.")
        results$stability <- NULL
    }

    message("\nConsensus and stability analysis complete")

    # Summary
    summary_stats <- list(
        consensus_complete = !is.null(results$consensus),
        stability_complete = !is.null(results$stability)
    )

    if (!is.null(results$consensus$summary)) {
        summary_stats$mean_method_ari <- results$consensus$summary$mean_method_ari
        summary_stats$n_robust_features <- results$consensus$summary$n_robust_features
    }

    if (!is.null(results$stability$summary)) {
        summary_stats$n_highly_stable_features <- results$stability$summary$n_highly_stable_features
        summary_stats$mean_cluster_stability <- results$stability$summary$mean_cluster_stability
    }

    list(
        consensus_results = results$consensus,
        stability_results = results$stability,
        summary = summary_stats
    )
}
