# R/modules/lipidomics/00_mod_qc_review.R
#
# QC-only ("review") mode for lipidomics: compare ALL sample-normalization
# methods side by side before choosing one for the full analysis -- the
# lipidomics counterpart of the metabolomics QC-only run
# (preprocessing$chosen_norm = null).
#
# Nothing here re-implements QC: the metabolomics QC suite, benchmark table and
# review-report child section only need a log2 matrix, the sample metadata and
# the mode settings (effects / qc / normalization), so the lipid objects are
# handed to them through a config adapter (modes$metabolomics <- modes$lipidomics).
#
# Stages (same names as the metabolomics QC layer, so the shared benchmark
# table and report child section work unchanged):
#   log (no sample normalization), norm_tss (sum), norm_median, norm_pqn,
#   norm_eigenms, norm_eigenms_forced


#' sample_norm method -> QC stage name
LIPID_QC_STAGES <- c(none           = "log",
                     sum            = "norm_tss",
                     median         = "norm_median",
                     pqn            = "norm_pqn",
                     eigenms        = "norm_eigenms",
                     eigenms_forced = "norm_eigenms_forced")


#' Config clone in which the metabolomics QC helpers find the lipid settings
.lipid_qc_config <- function(config) {
    cfg <- config
    cfg$modes$metabolomics <- config$modes$lipidomics
    cfg
}


#' Preprocess the lipid data with ONE sample-normalization method
#'
#' Same parsing / filtering / imputation as the real run
#' (\code{preprocess_lipidomics()}), but: the sample-normalization method is
#' replaced, the transform is forced to log2 (the QC suite back-transforms with
#' 2^x), feature scaling is switched off (QC is done on unscaled log2 values,
#' as in metabolomics) and pools / QC / blank samples are kept in the matrix
#' for the "with QC" views (explicitly excluded samples stay excluded).
#'
#' @return the \code{pre} list, or NULL when this method cannot be applied
#'   (e.g. EigenMS with too few samples) -- the stage is then skipped.
lipid_norm_variant <- function(inputs, config, method) {
    cfg <- config
    lc  <- cfg$modes$lipidomics
    lc$normalization <- lc$normalization %||% list()
    lc$normalization$sample_norm <- method
    lc$normalization$transform   <- "log2"
    lc$normalization$scaling     <- "none"
    lc$normalization$pseudocount <- lc$normalization$pseudocount %||% 1
    lc$normalization$evaluate_methods <- NULL
    # Keep QC / pool / blank samples (needed for the RSD benchmark and the
    # "with QC" views) but still honour samples the user explicitly excluded.
    sf    <- lc$sample_filter
    rules <- if (!is.null(sf) && isTRUE(sf$enabled)) (sf$rules %||% sf) else NULL
    lc$sample_filter <- if (!is.null(rules$exclude_samples) && length(rules$exclude_samples) > 0)
        list(enabled = TRUE, exclude_samples = rules$exclude_samples)
    else
        list(enabled = FALSE)
    cfg$modes$lipidomics <- lc

    tryCatch(
        suppressWarnings(preprocess_lipidomics(inputs, cfg)),
        error = function(e) {
            # The simple methods (none / sum / median / PQN) only fail when the input is
            # wrong (column names, sample IDs, ...): stop with the real message instead
            # of producing an empty review. Model-based methods (EigenMS) may legitimately
            # not be applicable to a data set and are skipped.
            if (method %in% c("none", "sum", "median", "pqn"))
                stop("lipidomics QC review: the '", method, "' variant failed -- ",
                     conditionMessage(e), call. = FALSE)
            message("lipidomics QC review: normalization '", method,
                    "' could not be applied and is skipped: ", conditionMessage(e))
            NULL
        }
    )
}


#' QC suite (PCA, density, boxplots, RLE, heatmaps, metrics) for one stage
#'
#' @param pre    result of lipid_norm_variant() (or NULL -> stage skipped).
#' @param stage  one of LIPID_QC_STAGES.
#' @return character vector of written files (as mod_met_qc_suite()).
mod_lipid_qc_suite <- function(pre, stage, out_dir, config) {
    if (is.null(pre)) return(character(0))
    cfg_l  <- config$modes$lipidomics
    meta   <- as.data.frame(pre$meta)

    # The suite finds QC / pool samples through a flag column (default is_QC).
    # Derive it from the group column when the metadata has none.
    flag_col <- cfg_l$qc$qc_flag_column %||% "is_QC"
    if (!flag_col %in% colnames(meta)) {
        sample_col <- cfg_l$effects$samples %||% "sample_id"
        cond_col   <- cfg_l$de$condition_column %||% cfg_l$effects$color
        if (!is.null(cond_col) && cond_col %in% colnames(meta)) {
            is_bio <- lipid_identify_biological_samples(meta, cond_col, sample_col)
            if (any(!is_bio)) meta[[flag_col]] <- !is_bio
        }
    }

    mod_met_qc_suite(list(mat = as.matrix(pre$expr_log), meta = meta),
                     stage = stage, out_dir = out_dir,
                     config = .lipid_qc_config(config))
}


#' Cross-stage benchmark table (median RSD per group, PCA variance, ...)
mod_lipid_qc_comparison <- function(log_qc_files, tss_qc_files, median_qc_files,
                                    pqn_qc_files, eigenms_qc_files,
                                    eigenms_forced_qc_files, out_dir, config) {
    mod_met_qc_comparison_table(
        log_qc_files            = log_qc_files,
        tss_qc_files            = tss_qc_files,
        median_qc_files         = median_qc_files,
        pqn_qc_files            = pqn_qc_files,
        eigenms_qc_files        = eigenms_qc_files,
        eigenms_forced_qc_files = eigenms_forced_qc_files,
        out_dir                 = out_dir,
        config                  = .lipid_qc_config(config)
    )
}


#' Render the standalone normalization review report (lipidomics)
#'
#' @return path of the HTML file (\code{<out_dir>/qc/normalization_review_report_<round>.html}).
mod_lipid_qc_summary_report <- function(qc_comparison_file, qc_suite_files,
                                        config, out_dir, rt_model = NULL) {
    if (!requireNamespace("rmarkdown", quietly = TRUE)) {
        warning("rmarkdown not available -- skipping QC review report")
        return(character(0))
    }
    template <- file.path("R", "pipeline", "lipidomics", "templates",
                          "qc_summary_report_lipidomics.Rmd")
    if (!file.exists(template)) stop("Lipidomics QC review template not found at: ", template)

    qc_dir <- file.path(out_dir, "qc")
    ensure_dir(qc_dir)
    out_file <- file.path(qc_dir, paste0("normalization_review_report_",
                                         config$project$analysis_round, ".html"))
    message("Rendering lipidomics normalization review report -> ", out_file)

    # Resolve to absolute paths NOW (not inside the params list): render() changes
    # the working directory to the template folder before it evaluates `params`,
    # which would turn the relative target paths into non-existent locations.
    abs_paths <- function(x) if (length(x) > 0) normalizePath(x, mustWork = FALSE) else x
    qc_comparison_abs <- abs_paths(qc_comparison_file)
    qc_suite_abs      <- abs_paths(qc_suite_files)
    qc_cfg            <- .lipid_qc_config(config)
    rt_html <- tryCatch(lipid_rt_widget_html(rt_model), error = function(e) {
        message("RT model viewer could not be built: ", conditionMessage(e)); ""
    })
    options(multiomics.report_out_dir = normalizePath(dirname(out_file), mustWork = FALSE))  # SVG links (00_figure_export.R)
    rmarkdown::render(
        input       = template,
        output_file = basename(out_file),
        output_dir  = dirname(out_file),
        params = list(
            qc_comparison_file = qc_comparison_abs,
            qc_suite_files     = qc_suite_abs,
            config             = qc_cfg,
            rt_widget_html     = rt_html
        ),
        envir = new.env(parent = globalenv()),
        quiet = TRUE
    )
    out_file
}
