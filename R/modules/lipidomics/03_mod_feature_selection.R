# R/modules/lipidomics/03_mod_feature_selection.R
#
# Lipidomics feature selection module: RF + PLS-DA.
# Reuses metabolomics plot helpers: plot_rf_importance, plot_plsda_scores, plot_plsda_vip


#' Lipidomics feature selection module
#'
#' @param pre     List from preprocess_lipidomics().
#' @param config  Full config.
#' @param out_dir Output directory for this mode.
#' @return list(rf, plsda, plots, files) or NULL.
mod_lipidomics_feature_selection <- function(pre, config, out_dir) {
    assert_pre_contract(pre, stage = "lipidomics")

    dirs   <- create_legacy_output_dirs(out_dir)
    out_qc <- dirs$diagnostic_plots
    out_ds <- dirs$datasets

    # All-groups fit: unchanged outputs ($rf, $plsda, $plots, same file names),
    # still consumed by QC-enhanced (PLS-DA CV/confusion), PPTX and summary.
    res <- .run_lipid_fs_once(pre, config, out_qc, out_ds, label_suffix = "")
    if (is.null(res)) return(NULL)

    # Per-contrast fits (>1 contrast), mirroring mod_metabolomics_feature_selection():
    # samples restricted to each contrast's two groups. Stored in $by_contrast
    # as named lists ("All Groups" first) of result objects with $plots attached,
    # the shape the shared report renderer expects.
    contrasts <- unlist(config$modes$lipidomics$de$contrasts)
    if (length(contrasts) > 1) {
        attach_plots <- function(obj, plots, prefix) {
            if (is.null(obj)) return(NULL)
            obj$plots <- plots[grep(prefix, names(plots))]
            obj
        }
        by_rf <- list(); by_pl <- list()
        by_rf[["All Groups"]] <- attach_plots(res$rf, res$plots, "^rf_")
        by_pl[["All Groups"]] <- attach_plots(res$plsda, res$plots, "^plsda_")
        files <- res$files
        for (ctr in contrasts) {
            parts <- trimws(strsplit(ctr, " - ", fixed = TRUE)[[1]])
            if (length(parts) != 2) next
            pre_ctr <- tryCatch(
                lipid_subset_pre_for_contrast(pre, config, parts[1], parts[2], mode = "lipidomics"),
                error = function(e) { warning("lipid feature selection: subset failed for '", ctr, "': ", e$message); NULL })
            if (is.null(pre_ctr) || ncol(pre_ctr$expr_work) < 4) {
                message("lipid feature selection (", ctr, "): too few samples -- skipping")
                next
            }
            lbl <- lipid_make_contrast_label(ctr)
            r <- tryCatch(.run_lipid_fs_once(pre_ctr, config, out_qc, out_ds, label_suffix = paste0("_", lbl)),
                          error = function(e) { warning("lipid feature selection (", ctr, ") failed: ", e$message); NULL })
            if (is.null(r)) next
            by_rf[[ctr]] <- attach_plots(r$rf, r$plots, "^rf_")
            by_pl[[ctr]] <- attach_plots(r$plsda, r$plots, "^plsda_")
            files <- c(files, r$files)
        }
        res$by_contrast <- list(rf = Filter(Negate(is.null), by_rf),
                                plsda = Filter(Negate(is.null), by_pl))
        res$files <- unique(files)
    }
    res
}


#' Internal: run RF + PLS-DA once on a given pre object (single fit)
#' @keywords internal
.run_lipid_fs_once <- function(pre, config, out_qc, out_ds, label_suffix = "") {

    plots <- list()
    files <- character(0)

    # ---- Random Forest ----
    rf_res <- tryCatch(
        run_lipidomics_rf(pre, config),
        error = function(e) {
            warning("lipidomics RF failed: ", e$message)
            NULL
        }
    )

    if (!is.null(rf_res)) {
        f_imp <- save_tsv(rf_res$importance_df, out_ds, paste0("rf_importance", label_suffix, ".tsv"))
        files <- c(files, f_imp)

        rf_cfg <- config$modes$lipidomics$rf %||% list()
        top_n  <- rf_cfg$top_n %||% 20

        f_rf_plot <- file.path(out_qc, paste0("rf_importance", label_suffix, ".png"))
        p_rf <- tryCatch({
            pp <- lipid_plot_rf_importance(rf_res$importance_df, top_n = top_n)
            ggsave_png_svg(f_rf_plot, pp, width = 8, height = 6, dpi = 300)
            pp
        }, error = function(e) { warning("RF plot failed: ", e$message); NULL })
        if (!is.null(p_rf)) {
            files <- c(files, f_rf_plot)
            plots$rf_importance <- p_rf
        }
    }

    # ---- PLS-DA ----
    plsda_res <- tryCatch(
        run_lipidomics_plsda(pre, config),
        error = function(e) {
            warning("lipidomics PLS-DA failed: ", e$message)
            NULL
        }
    )

    if (!is.null(plsda_res)) {
        plsda_cfg <- config$modes$lipidomics$plsda %||% list()
        colors    <- plsda_cfg$colors %||% config$modes$lipidomics$effects$colors
        vip_top_n <- plsda_cfg$vip_top_n %||% 15

        f_vip <- save_tsv(plsda_res$vip_df, out_ds, paste0("plsda_vip_scores", label_suffix, ".tsv"))
        files <- c(files, f_vip)

        f_scores <- file.path(out_qc, paste0("plsda_scores", label_suffix, ".png"))
        p_scores <- tryCatch({
            ps <- lipid_plot_plsda_scores(plsda_res, colors = colors)
            ggsave_png_svg(f_scores, ps, width = 8, height = 7, dpi = 300)
            ps
        }, error = function(e) { warning("PLS-DA scores failed: ", e$message); NULL })
        if (!is.null(p_scores)) {
            files <- c(files, f_scores)
            plots$plsda_scores <- p_scores
        }

        f_vip_plot <- file.path(out_qc, paste0("plsda_vip_scores", label_suffix, ".png"))
        p_vip <- tryCatch({
            pv <- lipid_plot_plsda_vip(plsda_res, top_n = vip_top_n, colors = colors)
            ggsave_png_svg(f_vip_plot, pv, width = 9, height = 7, dpi = 300)
            pv
        }, error = function(e) { warning("PLS-DA VIP failed: ", e$message); NULL })
        if (!is.null(p_vip)) {
            files <- c(files, f_vip_plot)
            plots$plsda_vip <- p_vip
        }
    }

    if (is.null(rf_res) && is.null(plsda_res)) {
        message("lipidomics feature selection: both RF and PLS-DA disabled — skipping")
        return(NULL)
    }

    list(rf = rf_res, plsda = plsda_res, plots = plots, files = unique(files))
}
