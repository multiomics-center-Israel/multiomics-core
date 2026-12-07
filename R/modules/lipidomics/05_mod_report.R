# R/modules/lipidomics/05_mod_report.R
#
# Lipidomics HTML report module: renders the styled report (matching the
# RNA/proteomics/metabolomics look).


#' Render lipidomics HTML report
#'
#' @param pre             List from preprocess_lipidomics().
#' @param qc_res          List from mod_lipidomics_qc_pre().
#' @param de_res          List from mod_lipidomics_de().
#' @param feature_sel_res List from mod_lipidomics_feature_selection() (or NULL).
#' @param class_res       List from mod_lipidomics_class_analysis() (or NULL).
#' @param config          Full pipeline config.
#' @param out_dir         Output directory for this mode.
#' @return Character path to the rendered HTML file.
mod_lipidomics_report <- function(pre, qc_res, de_res, feature_sel_res,
                                   class_res, config, out_dir,
                                   clustering_res = NULL,
                                   biomarker_res = NULL, pathway_res = NULL,
                                   qc_enhanced = NULL,
                                   pool_cv = NULL,
                                   commentary_file = NULL,
                                   fla_res = NULL) {
    if (!requireNamespace("rmarkdown", quietly = TRUE)) {
        warning("rmarkdown not available -- skipping report generation")
        return(character(0))
    }

    template <- file.path("R", "pipeline", "lipidomics", "templates",
                          "report_lipidomics.Rmd")

    if (!file.exists(template)) {
        stop("Report template not found at: ", template)
    }

    out_file <- file.path(out_dir, "lipidomics_report.html")
    ensure_dir(dirname(out_file))

    # Attach module-level plots to sub-results
    rf_res_out    <- NULL
    plsda_res_out <- NULL
    if (!is.null(feature_sel_res)) {
        fs_plots <- feature_sel_res$plots %||% list()
        if (!is.null(feature_sel_res$rf)) {
            rf_res_out <- feature_sel_res$rf
            rf_res_out$plots <- fs_plots[grep("^rf_", names(fs_plots))]
        }
        if (!is.null(feature_sel_res$plsda)) {
            plsda_res_out <- feature_sel_res$plsda
            plsda_res_out$plots <- fs_plots[grep("^plsda_", names(fs_plots))]
        }
    }

    render_params <- list(
        pre             = pre,
        qc_res          = qc_res,
        de_res          = de_res,
        rf_res          = rf_res_out,
        plsda_res       = plsda_res_out,
        class_res       = class_res,
        clustering_res  = clustering_res,
        biomarker_res   = biomarker_res,
        pathway_res     = pathway_res,
        qc_enhanced     = qc_enhanced,
        pool_cv         = pool_cv,
        config          = config,
        commentary_file = commentary_file
    )

    # Legacy report (lipidomics/lipidomics_report.html): OFF by default since
    # 2026-09-30 -- it no longer received fixes and was easily confused with the
    # styled report. Re-enable with modes.lipidomics.outputs.legacy_report: true
    if (isTRUE(config$modes$lipidomics$outputs$legacy_report)) {
        message("Rendering legacy lipidomics report -> ", out_file)
        options(multiomics.report_out_dir = normalizePath(dirname(out_file), mustWork = FALSE))  # SVG links (00_figure_export.R)
        legacy_template <- file.path("R", "pipeline", "lipidomics", "templates",
                                     "lipidomics_report.Rmd")
        rmarkdown::render(
            input       = legacy_template,
            output_file = basename(out_file),
            output_dir  = dirname(out_file),
            params      = render_params,
            envir       = new.env(parent = globalenv()),
            quiet       = TRUE
        )
    } else if (file.exists(out_file)) {
        unlink(out_file)   # stale legacy report from an earlier run of this round
    }

    # Also render the styled report (matching RNA/proteomics/metabolomics look)
    # Place it at the Results root (parent of mode dir), with Rmd alongside
    styled_template <- file.path("R", "pipeline", "lipidomics", "templates",
                                  "report_lipidomics.Rmd")
    if (file.exists(styled_template)) {
        results_root <- dirname(out_dir)
        dest_rmd <- file.path(results_root, "report_lipidomics.Rmd")
        file.copy(styled_template, dest_rmd, overwrite = TRUE)
        message("Rendering styled lipidomics report -> ",
                file.path(results_root, "report_lipidomics.html"))
        tryCatch({
            # Styled report: per-contrast feature selection when available
            # (named lists, "All Groups" first -- see mod_lipidomics_feature_selection()
            # and render_feature_selection()); the legacy template above keeps the
            # single all-groups fit.
            styled_params <- render_params
            styled_params$fs_per_contrast <- !is.null(feature_sel_res$by_contrast)
            styled_params$fla_res <- fla_res      # styled template only (2026-10-01)
            if (styled_params$fs_per_contrast) {
                styled_params$rf_res    <- feature_sel_res$by_contrast$rf
                styled_params$plsda_res <- feature_sel_res$by_contrast$plsda
            }
            options(multiomics.report_out_dir = normalizePath(results_root, mustWork = FALSE))  # SVG links (00_figure_export.R)
            rmarkdown::render(
                input       = dest_rmd,
                output_file = "report_lipidomics.html",
                output_dir  = results_root,
                params      = styled_params,
                envir       = new.env(parent = globalenv()),
                quiet       = TRUE
            )
        }, error = function(e) {
            # The styled report is THE report now -- fail loudly.
            stop("Lipidomics report rendering failed: ", conditionMessage(e))
        })
        out_file <- file.path(results_root, "report_lipidomics.html")
    }

    out_file
}
