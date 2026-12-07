# R/modules/lipidomics/07_mod_biomarker.R
#
# Lipidomics biomarker discovery module: ROC, AUC, Cohen's d, power.


#' Lipidomics biomarker discovery module
#'
#' @param pre     List from preprocess_lipidomics().
#' @param de_res  List from mod_lipidomics_de().
#' @param config  Full config.
#' @param out_dir Output directory for this mode.
#' @return list(biomarker_df, roc_curves, mv_roc, plots, files)
.lipid_biomarker_once <- function(pre, de_res, config, out_dir, sfx = "") {
    assert_pre_contract(pre, stage = "lipidomics")

    cfg <- config$modes$lipidomics
    bm_cfg <- cfg$biomarker %||% list()

    # 2026-11-14 (Ifat): Biomarker Discovery is OFF by default (not relevant
    # for most projects). Code kept; opt in with
    # modes.lipidomics.biomarker.enabled: true (and report_sections.biomarker: true).
    if (!isTRUE(bm_cfg$enabled)) {
        message("lipidomics biomarker: disabled (opt in with biomarker: enabled: true) -- skipping")
        return(NULL)
    }

    dirs   <- create_legacy_output_dirs(out_dir)
    out_qc <- dirs$diagnostic_plots
    out_ds <- dirs$datasets

    plots <- list()
    files <- character(0)

    # ---- Biomarker metrics ----
    biomarker_df <- tryCatch(
        compute_biomarker_metrics(pre, config),
        error = function(e) {
            warning("Biomarker metrics failed: ", e$message)
            NULL
        }
    )

    if (!is.null(biomarker_df)) {
        f_bm <- save_tsv(biomarker_df, out_ds, paste0("biomarker_discovery", sfx, ".tsv"))
        files <- c(files, f_bm)

        top_n <- bm_cfg$top_n %||% 20

        # Biomarker table plot
        f_bm_plot <- file.path(out_qc, paste0("biomarker_table", sfx, ".png"))
        p_bm <- tryCatch({
            pp <- plot_biomarker_table(biomarker_df, top_n = top_n)
            ggsave_png_svg(f_bm_plot, pp, width = 10, height = 8, dpi = 300)
            pp
        }, error = function(e) {
            warning("Biomarker table plot failed: ", e$message)
            NULL
        })
        if (!is.null(p_bm)) {
            files <- c(files, f_bm_plot)
            plots$biomarker_table <- p_bm
        }
    }

    # ---- ROC curves (top lipids) ----
    roc_top_n <- bm_cfg$roc_top_n %||% 10
    roc_curves <- tryCatch(
        compute_roc_curves(pre, config, top_n = roc_top_n),
        error = function(e) {
            warning("ROC curves failed: ", e$message)
            NULL
        }
    )

    if (!is.null(roc_curves)) {
        f_roc <- file.path(out_qc, paste0("roc_curves_top_lipids", sfx, ".png"))
        p_roc <- tryCatch({
            pr <- plot_roc_curves(roc_curves, top_n = roc_top_n)
            ggsave_png_svg(f_roc, pr, width = 8, height = 7, dpi = 300)
            pr
        }, error = function(e) {
            warning("ROC curve plot failed: ", e$message)
            NULL
        })
        if (!is.null(p_roc)) {
            files <- c(files, f_roc)
            plots$roc_curves <- p_roc
        }
    }

    # ---- Multivariate ROC (RF-based) ----
    mv_roc <- tryCatch(
        compute_multivariate_roc(pre, config),
        error = function(e) {
            warning("Multivariate ROC failed: ", e$message)
            NULL
        }
    )

    if (!is.null(mv_roc)) {
        f_mv_roc <- file.path(out_qc, paste0("roc_multivariate_rf", sfx, ".png"))
        p_mv_roc <- tryCatch({
            pm <- plot_multivariate_roc(mv_roc)
            ggsave_png_svg(f_mv_roc, pm, width = 7, height = 6, dpi = 300)
            pm
        }, error = function(e) {
            warning("Multivariate ROC plot failed: ", e$message)
            NULL
        })
        if (!is.null(p_mv_roc)) {
            files <- c(files, f_mv_roc)
            plots$roc_multivariate <- p_mv_roc
        }
    }

    list(
        biomarker_df = biomarker_df,
        roc_curves   = roc_curves,
        mv_roc       = mv_roc,
        plots        = plots,
        files        = unique(files)
    )
}


#' Lipidomics biomarker discovery: one run per configured contrast (2026-09-30)
#'
#' The analyses need exactly two groups, so with several groups they used to
#' be skipped entirely. Each contrast now gets its own run on that contrast's
#' two groups (lipid_subset_pre_for_contrast(), mode "lipidomics"); files carry a
#' "_<contrast>" suffix. Returns the first contrast's result at the top level
#' (PPTX / summary compatibility) plus $by_contrast (named by contrast).
mod_lipidomics_biomarker <- function(pre, de_res, config, out_dir) {
    assert_pre_contract(pre, stage = "lipidomics")
    cfg <- config$modes$lipidomics
    if (!isTRUE((cfg$biomarker %||% list())$enabled)) {   # off by default since 2026-11-14
        message("lipidomics biomarker: disabled (opt in with biomarker: enabled: true) -- skipping")
        return(NULL)
    }
    contrasts <- unlist(cfg$de$contrasts)
    runs <- list()
    for (ctr in contrasts) {
        parts <- trimws(strsplit(ctr, " - ", fixed = TRUE)[[1]])
        if (length(parts) != 2) next
        pre_ctr <- tryCatch(lipid_subset_pre_for_contrast(pre, config, parts[1], parts[2], mode = "lipidomics"),
                            error = function(e) NULL)
        if (is.null(pre_ctr) || ncol(pre_ctr$expr_work) < 4) {
            message("lipidomics biomarker (", ctr, "): too few samples -- skipping")
            next
        }
        r <- tryCatch(.lipid_biomarker_once(pre_ctr, de_res, config, out_dir,
                             sfx = paste0("_", lipid_make_contrast_label(ctr))),
                      error = function(e) { warning("lipidomics biomarker (", ctr, ") failed: ", conditionMessage(e)); NULL })
        if (!is.null(r)) runs[[ctr]] <- r
    }
    if (length(runs) == 0) {
        # no usable contrast: previous behaviour (whole data set, needs 2 groups)
        return(.lipid_biomarker_once(pre, de_res, config, out_dir, sfx = ""))
    }
    out <- runs[[1]]
    out$by_contrast <- runs
    out$files <- unique(unlist(lapply(runs, `[[`, "files")))
    out
}
