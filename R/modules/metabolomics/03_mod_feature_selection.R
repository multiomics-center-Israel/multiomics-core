# R/modules/metabolomics/03_mod_feature_selection.R
#
# Metabolomics feature selection module: runs RF importance and PLS-DA VIP,
# generates plots, and saves result tables.
#
# Reuses domain: run_metabolomics_rf, plot_rf_importance,
#   run_metabolomics_plsda, plot_plsda_scores, plot_plsda_vip


#' Metabolomics feature selection module
#'
#' Runs RF and PLS-DA (each independently optional) and returns both
#' sub-results.  If one method is disabled or unavailable the other still runs.
#'
#' When `contrast_table` has more than one row, RF and PLS-DA are each
#' re-run per contrast (samples restricted to that contrast's two groups,
#' features restricted to `feature_ids` when given) — same rationale as DE
#' and mummichog already running per contrast: a single all-groups
#' classifier conflates every pairwise comparison into one multi-class fit.
#' An additional "All Groups" fit (all biological samples together, still
#' feature-restricted) is also produced alongside the pairwise contrasts, so
#' readers get both the overall multi-class picture and the per-contrast
#' detail — RF and PLS-DA both support >2 classes natively.
#' With 0 or 1 contrast, behavior is byte-identical to before this parameter
#' existed (single pooled fit across all groups).
#'
#' @param pre            List from preprocess_metabolomics().
#' @param config         Full config.
#' @param out_dir        Output directory for this mode.
#' @param contrast_table Optional data.frame with Contrast_name/Numerator/
#'                        Denominator columns (same shape as inputs$contrasts).
#' @param feature_ids    Optional character vector to restrict features to
#'                        (e.g. identification levels 1 & 2). NULL = all.
#' @return list(rf, plsda, plots, files). rf/plsda are single result lists
#'   when contrast_table has <= 1 row (prior behavior); named lists keyed by
#'   contrast label otherwise. Returns NULL only if both methods are
#'   disabled/unavailable for every contrast.
mod_metabolomics_feature_selection <- function(pre, config, out_dir,
                                               contrast_table = NULL,
                                               feature_ids = NULL) {
    assert_pre_contract(pre, stage = "metabolomics")

    dirs   <- create_legacy_output_dirs(out_dir)
    out_qc <- dirs$diagnostic_plots
    out_ds <- dirs$datasets

    n_ctr_fs <- if (is.null(contrast_table)) 0L else nrow(contrast_table)

    # ---- Single-fit path (0 or 1 contrast) ------------------------------------
    # feature_ids (e.g. identification levels 1 & 2) still applies here even
    # with a single contrast -- only the per-contrast *sample* restriction is
    # skipped in this path, not the level restriction.
    if (n_ctr_fs <= 1) {
        pre_fs <- subset_pre_by_features(pre, feature_ids)
        return(.run_feature_selection_once(pre_fs, config, out_qc, out_ds, label_suffix = ""))
    }

    # ---- Per-contrast path (>1 contrast) --------------------------------------
    plots <- list()
    files <- character(0)
    rf_by_contrast    <- list()
    plsda_by_contrast <- list()

    # "All Groups" fit: the same multi-class run used by the <=1-contrast path
    # (all biological samples together, still restricted to feature_ids), so
    # readers get one overall picture alongside the pairwise contrast fits
    # below. RF and PLS-DA both support >2 classes natively, so this is a
    # normal fit, not an approximation. Rendered first (inserted before the
    # per-contrast loop) to match the "broad view before pairwise drill-down"
    # ordering already used for the PCA All-Levels/Levels-1&2 tabs.
    all_groups_key <- "All Groups"
    pre_all <- subset_pre_by_features(pre, feature_ids)
    if (!is.null(pre_all) && ncol(pre_all$expr_work) >= 4) {
        res_all <- tryCatch(
            .run_feature_selection_once(pre_all, config, out_qc, out_ds,
                                        label_suffix = paste0("_", all_groups_key)),
            error = function(e) {
                warning("feature selection (", all_groups_key, ") failed: ", e$message)
                NULL
            }
        )
        if (!is.null(res_all)) {
            rf_by_contrast[[all_groups_key]]    <- res_all$rf
            plsda_by_contrast[[all_groups_key]] <- res_all$plsda
            for (nm in names(res_all$plots)) {
                plots[[paste0(nm, "_", all_groups_key)]] <- res_all$plots[[nm]]
            }
            files <- c(files, res_all$files)
        }
    }

    for (i in seq_len(n_ctr_fs)) {
        ctr_name <- as.character(contrast_table$Contrast_name[i])
        num      <- as.character(contrast_table$Numerator[i])
        den      <- as.character(contrast_table$Denominator[i])

        pre_ctr <- tryCatch(
            subset_pre_for_contrast(pre, config, num, den, feature_ids),
            error = function(e) {
                warning("feature selection: could not subset pre for contrast '",
                        ctr_name, "': ", e$message)
                NULL
            }
        )
        if (is.null(pre_ctr) || ncol(pre_ctr$expr_work) < 4) {
            message("feature selection (", ctr_name, "): too few samples after ",
                    "restricting to ", num, " vs ", den, " — skipping")
            next
        }

        res_ctr <- .run_feature_selection_once(pre_ctr, config, out_qc, out_ds,
                                               label_suffix = paste0("_", ctr_name))
        if (is.null(res_ctr)) next

        rf_by_contrast[[ctr_name]]    <- res_ctr$rf
        plsda_by_contrast[[ctr_name]] <- res_ctr$plsda
        # Namespace plot keys by contrast so the report can look them up
        # (e.g. "rf_importance_GroupA_vs_GroupB") without collisions.
        for (nm in names(res_ctr$plots)) plots[[paste0(nm, "_", ctr_name)]] <- res_ctr$plots[[nm]]
        files <- c(files, res_ctr$files)
    }

    if (length(rf_by_contrast) == 0 && length(plsda_by_contrast) == 0) {
        message("feature selection: both RF and PLS-DA disabled/unavailable for every contrast — skipping")
        return(NULL)
    }

    list(
        rf            = Filter(Negate(is.null), rf_by_contrast),
        plsda         = Filter(Negate(is.null), plsda_by_contrast),
        plots         = plots,
        files         = unique(files),
        per_contrast  = TRUE
    )
}


#' Internal: run RF + PLS-DA once on a given pre object (single fit)
#' @keywords internal
.run_feature_selection_once <- function(pre, config, out_qc, out_ds, label_suffix = "") {
    plots <- list()
    files <- character(0)

    # ---- Random Forest ----
    rf_res <- tryCatch(
        run_metabolomics_rf(pre, config),
        error = function(e) {
            warning("metabolomics RF failed", label_suffix, ": ", e$message)
            NULL
        }
    )

    if (!is.null(rf_res)) {
        # Save importance table
        f_imp <- save_tsv(rf_res$importance_df, out_ds, paste0("rf_importance", label_suffix, ".tsv"))
        files <- c(files, f_imp)

        # Importance bar plot
        rf_cfg <- config$modes$metabolomics$rf %||% list()
        top_n  <- rf_cfg$top_n %||% 20

        f_rf_plot <- file.path(out_qc, paste0("rf_importance", label_suffix, ".png"))
        p_rf <- tryCatch({
            pp <- plot_rf_importance(rf_res$importance_df, top_n = top_n)
            ggsave_png_svg(f_rf_plot, pp, width = 8, height = 6, dpi = 300)
            pp
        }, error = function(e) {
            warning("RF plot failed", label_suffix, ": ", e$message)
            NULL
        })
        if (!is.null(p_rf)) {
            files <- c(files, f_rf_plot)
            plots$rf_importance <- p_rf
        }
    }

    # ---- PLS-DA ----
    plsda_res <- tryCatch(
        run_metabolomics_plsda(pre, config),
        error = function(e) {
            warning("metabolomics PLS-DA failed", label_suffix, ": ", e$message)
            NULL
        }
    )

    if (!is.null(plsda_res)) {
        plsda_cfg <- config$modes$metabolomics$plsda %||% list()
        colors    <- unlist(plsda_cfg$colors) %||% unlist(config$modes$metabolomics$effects$colors)
        vip_top_n <- plsda_cfg$vip_top_n %||% 15

        # Save VIP table
        f_vip <- save_tsv(plsda_res$vip_df, out_ds, paste0("plsda_vip_scores", label_suffix, ".tsv"))
        files <- c(files, f_vip)

        # Scores plot
        f_scores <- file.path(out_qc, paste0("plsda_scores", label_suffix, ".png"))
        p_scores <- tryCatch({
            ps <- plot_plsda_scores(plsda_res, colors = colors)
            ggsave_png_svg(f_scores, ps, width = 8, height = 7, dpi = 300)
            ps
        }, error = function(e) {
            warning("PLS-DA scores plot failed", label_suffix, ": ", e$message)
            NULL
        })
        if (!is.null(p_scores)) {
            files <- c(files, f_scores)
            plots$plsda_scores <- p_scores
        }

        # VIP plot
        f_vip_plot <- file.path(out_qc, paste0("plsda_vip_scores", label_suffix, ".png"))
        p_vip <- tryCatch({
            pv <- plot_plsda_vip(plsda_res, top_n = vip_top_n, colors = colors)
            ggsave_png_svg(f_vip_plot, pv, width = 9, height = 7, dpi = 300)
            pv
        }, error = function(e) {
            warning("PLS-DA VIP plot failed", label_suffix, ": ", e$message)
            NULL
        })
        if (!is.null(p_vip)) {
            files <- c(files, f_vip_plot)
            plots$plsda_vip <- p_vip
        }
    }

    # Both disabled / unavailable
    if (is.null(rf_res) && is.null(plsda_res)) {
        message("feature selection", label_suffix, ": both RF and PLS-DA disabled/unavailable — skipping")
        return(NULL)
    }

    list(
        rf    = rf_res,
        plsda = plsda_res,
        plots = plots,
        files = unique(files)
    )
}
