# R/modules/metabolomics/03_mod_feature_selection.R
#
# Metabolomics feature selection module: runs RF importance and PLS-DA VIP,
# generates plots, and saves result tables.
#
# Reuses domain: run_metabolomics_rf, plot_rf_importance,
#   run_metabolomics_plsda, plot_plsda_scores, plot_plsda_vip,
#   subset_pre_for_contrast


#' Metabolomics feature selection module
#'
#' Runs RF and PLS-DA (each independently optional) on all groups together
#' and returns both sub-results. If one method is disabled or unavailable the
#' other still runs.
#'
#' When \code{contrast_table} holds more than one contrast, RF and PLS-DA are
#' also fitted once per contrast, on the samples of that contrast's two groups
#' only, the same way DE is per contrast: a single all-groups classifier mixes
#' every pairwise comparison into one multi-class fit. Those fits are returned
#' in \code{by_contrast}; the all-groups results (\code{rf}, \code{plsda},
#' \code{plots}, and their files) are unchanged. Set
#' \code{feature_selection_per_contrast: false} under the metabolomics mode to
#' turn the per-contrast fits off.
#'
#' @param pre     List from preprocess_metabolomics().
#' @param config  Full config.
#' @param out_dir Output directory for this mode.
#' @param contrast_table Optional data.frame with Numerator / Denominator
#'   (optionally Contrast_name and Factor), as \code{inputs$contrasts}.
#' @param feature_ids Optional feature_ids to restrict every fit to (e.g.
#'   identification levels 1-2). NULL = all features.
#' @return list(rf, plsda, plots, files, by_contrast) where rf/plsda may be
#'   NULL and by_contrast is a named list (by contrast name) of
#'   list(rf, plsda, plots, files), empty when not run.
#'   Returns NULL only if both methods are disabled/unavailable.
mod_metabolomics_feature_selection <- function(pre, config, out_dir,
                                               contrast_table = NULL,
                                               feature_ids = NULL) {
    assert_pre_contract(pre, stage = "metabolomics")
    pre <- subset_pre_by_features(pre, feature_ids)

    dirs   <- create_legacy_output_dirs(out_dir)
    out_qc <- dirs$diagnostic_plots
    out_ds <- dirs$datasets

    res <- .run_metab_feature_selection_once(pre, config, out_qc, out_ds)
    if (is.null(res)) {
        message("feature selection: both RF and PLS-DA disabled/unavailable — skipping")
        return(NULL)
    }

    res$by_contrast <- .run_metab_feature_selection_by_contrast(
        pre, config, out_qc, out_ds, contrast_table)
    res$files <- unique(c(res$files,
                          unlist(lapply(res$by_contrast, `[[`, "files"), use.names = FALSE)))
    res
}


#' Per-contrast RF + PLS-DA fits (one per contrast, on its two groups)
#' @keywords internal
.run_metab_feature_selection_by_contrast <- function(pre, config, out_qc, out_ds,
                                                     contrast_table) {
    cfg <- config$modes$metabolomics
    if (isFALSE(cfg$feature_selection_per_contrast)) return(list())
    if (is.null(contrast_table) || !is.data.frame(contrast_table) ||
        nrow(contrast_table) < 2 ||
        !all(c("Numerator", "Denominator") %in% colnames(contrast_table))) {
        return(list())
    }

    out <- list()
    for (i in seq_len(nrow(contrast_table))) {
        num <- as.character(contrast_table$Numerator[i])
        den <- as.character(contrast_table$Denominator[i])
        ctr_name <- if ("Contrast_name" %in% colnames(contrast_table) &&
                        !is.na(contrast_table$Contrast_name[i]) &&
                        nzchar(as.character(contrast_table$Contrast_name[i]))) {
            as.character(contrast_table$Contrast_name[i])
        } else {
            make_contrast_label(paste(num, den, sep = " - "))
        }
        group_col <- if ("Factor" %in% colnames(contrast_table) &&
                         !is.na(contrast_table$Factor[i]) &&
                         nzchar(as.character(contrast_table$Factor[i]))) {
            as.character(contrast_table$Factor[i])
        } else NULL

        pre_ctr <- tryCatch(
            subset_pre_for_contrast(pre, config, num, den, group_col = group_col),
            error = function(e) {
                warning("feature selection: could not restrict to contrast '",
                        ctr_name, "': ", conditionMessage(e), call. = FALSE)
                NULL
            })
        n_samp <- if (is.null(pre_ctr)) 0L else ncol(pre_ctr$expr_work)
        if (n_samp < 4) {
            message("feature selection (", ctr_name, "): ", n_samp,
                    " sample(s) in ", num, " vs ", den, " — skipping")
            next
        }
        # The fitting functions read the group from their own condition column;
        # point them at the contrast's Factor when it differs.
        cfg_ctr <- config
        if (!is.null(group_col)) {
            cfg_ctr$modes$metabolomics$rf$condition_column    <- group_col
            cfg_ctr$modes$metabolomics$plsda$condition_column <- group_col
        }
        suffix <- paste0("_", .sanitize_fs_label(ctr_name))
        res_ctr <- tryCatch(
            .run_metab_feature_selection_once(pre_ctr, cfg_ctr, out_qc, out_ds,
                                              label_suffix = suffix),
            error = function(e) {
                warning("feature selection (", ctr_name, ") failed: ",
                        conditionMessage(e), call. = FALSE)
                NULL
            })
        if (!is.null(res_ctr)) out[[ctr_name]] <- res_ctr
    }
    out
}

#' File-safe version of a contrast name
#' @keywords internal
.sanitize_fs_label <- function(x) {
    gsub("^_+|_+$", "", gsub("[^A-Za-z0-9._-]+", "_", as.character(x)))
}


#' Run RF + PLS-DA once on a given pre object (single fit), save tables + plots
#'
#' @param label_suffix Appended to every file name ("" for the all-groups fit).
#' @return list(rf, plsda, plots, files), or NULL when both are unavailable.
#' @keywords internal
.run_metab_feature_selection_once <- function(pre, config, out_qc, out_ds,
                                              label_suffix = "") {
    plots <- list()
    files <- character(0)
    where <- if (nzchar(label_suffix)) paste0(" (", sub("^_", "", label_suffix), ")") else ""

    # ---- Random Forest ----
    rf_res <- tryCatch(
        run_metabolomics_rf(pre, config),
        error = function(e) {
            warning("metabolomics RF failed", where, ": ", e$message)
            NULL
        }
    )

    if (!is.null(rf_res)) {
        # Save importance table
        f_imp <- save_tsv(rf_res$importance_df, out_ds,
                          paste0("rf_importance", label_suffix, ".tsv"))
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
            warning("RF plot failed", where, ": ", e$message)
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
            warning("metabolomics PLS-DA failed", where, ": ", e$message)
            NULL
        }
    )

    if (!is.null(plsda_res)) {
        plsda_cfg <- config$modes$metabolomics$plsda %||% list()
        colors    <- plsda_cfg$colors %||% NULL
        vip_top_n <- plsda_cfg$vip_top_n %||% 15

        # Save VIP table
        f_vip <- save_tsv(plsda_res$vip_df, out_ds,
                          paste0("plsda_vip_scores", label_suffix, ".tsv"))
        files <- c(files, f_vip)

        # Scores plot
        f_scores <- file.path(out_qc, paste0("plsda_scores", label_suffix, ".png"))
        p_scores <- tryCatch({
            ps <- plot_plsda_scores(plsda_res, colors = colors)
            ggsave_png_svg(f_scores, ps, width = 8, height = 7, dpi = 300)
            ps
        }, error = function(e) {
            warning("PLS-DA scores plot failed", where, ": ", e$message)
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
            warning("PLS-DA VIP plot failed", where, ": ", e$message)
            NULL
        })
        if (!is.null(p_vip)) {
            files <- c(files, f_vip_plot)
            plots$plsda_vip <- p_vip
        }
    }

    if (is.null(rf_res) && is.null(plsda_res)) return(NULL)

    list(
        rf    = rf_res,
        plsda = plsda_res,
        plots = plots,
        files = unique(files)
    )
}
