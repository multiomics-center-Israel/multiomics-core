# R/domain/lipidomics/05_outputs_legacy.R
#
# Write standardized lipidomics outputs (expression matrices, metadata, annotations)
# for downstream integration (MOFA+, PCA, DIABLO) and the dashboard app.


#' Write standardized lipidomics outputs
#'
#' Saves the normalized expression matrix, raw matrix, metadata, and feature
#' annotations as TSV files in the Datasets/ directory — mirroring the
#' metabolomics output contract so that the dashboard integration layer
#' can discover lipidomics data for MOFA+, PCA, and DIABLO.
#'
#' @param pre Preprocessing results (requires expr_work, expr_raw, meta, row_data).
#' @param config Full pipeline config.
#' @param out_dir Output directory (will create Datasets/ inside).
#' @return Character vector of written file paths.
write_lipidomics_outputs <- function(pre, config, out_dir) {
    dirs <- create_legacy_output_dirs(out_dir)
    out_ds <- dirs$datasets

    written <- character(0)

    # Expression matrix (normalized)
    expr_df <- as.data.frame(pre$expr_work)
    expr_df$feature_id <- rownames(pre$expr_work)
    expr_df <- expr_df[, c("feature_id", setdiff(colnames(expr_df), "feature_id")),
                       drop = FALSE]
    written <- c(written, save_tsv(expr_df, out_ds, "expr_normalized.tsv"))

    # Expression matrix (raw)
    if (!is.null(pre$expr_raw)) {
        raw_df <- as.data.frame(pre$expr_raw)
        raw_df$feature_id <- rownames(pre$expr_raw)
        raw_df <- raw_df[, c("feature_id", setdiff(colnames(raw_df), "feature_id")),
                         drop = FALSE]
        written <- c(written, save_tsv(raw_df, out_ds, "expr_raw.tsv"))
    }

    # Metadata
    written <- c(written, save_tsv(pre$meta, out_ds, "metadata_aligned.tsv"))

    # Feature annotations (lipid class, chains, etc.)
    if (!is.null(pre$row_data)) {
        written <- c(written, save_tsv(pre$row_data, out_ds, "feature_annotations.tsv"))
    }

    message("lipidomics outputs: wrote ", length(written), " files to ", out_ds)
    written
}


#' The lipidomics final-results table
#'
#' One row per lipid with its annotations, the analysed values and the DE
#' statistics of every contrast: the data.frame behind the final-results TSV,
#' both Excel workbooks and the Shiny payload's \code{de_final_table}. Built by
#' the shared \code{build_final_results_metabolomics()}; nothing is computed
#' here.
#'
#' @param pre Preprocessing results for the analysed samples (expr_work, meta,
#'   row_data); the pipeline passes \code{lipid_biological_pre()}.
#' @param de_res DE results from \code{mod_lipidomics_de()}.
#' @return data.frame, or NULL when DE did not run (no \code{summary_df}).
build_lipidomics_final_results <- function(pre, de_res) {
    if (is.null(de_res) || is.null(de_res$summary_df)) return(NULL)
    contrast_labels <- names(de_res$de_tables)
    if (is.null(contrast_labels) || length(contrast_labels) == 0) {
        stop("lipidomics final_results: no contrast labels found in de_res$de_tables")
    }

    # build_final_results_generic() matches annotations by row name.
    row_data <- pre$row_data
    if (!is.null(row_data)) rownames(row_data) <- as.character(row_data$feature_id)

    build_final_results_metabolomics(
        pre             = pre,
        summary_df      = de_res$summary_df,
        contrast_labels = contrast_labels,
        row_data        = row_data,
        feature_id_col  = "feature_id",
        mode            = "lipidomics"
    )
}


#' Write lipidomics final results (TSV + Excel)
#'
#' The same deliverable as the other omics, built by the shared writers: one
#' row per lipid with its annotations, the normalized intensities and the DE
#' statistics of every contrast.
#' \itemize{
#'   \item \code{Datasets/Final_results_lipidomics.tsv}
#'   \item \code{Final_results_ALL_P_*.xlsx}: every lipid
#'   \item \code{Final_results_DE_P_*.xlsx}: the lipids passing the cutoffs
#' }
#' Whether the cutoffs use the raw or the adjusted p-value is read by the
#' workbook writer through \code{de_uses_adjusted_p()}, the resolver
#' \code{run_lipidomics_de()} uses for the pass flags.
#'
#' Adapted from write_lipidomics_final_results() of the reference
#' implementation (PR #496).
#'
#' @param pre Preprocessing results for the analysed samples (expr_work, meta,
#'   row_data); the pipeline passes \code{lipid_biological_pre()}.
#' @param de_res DE results from \code{mod_lipidomics_de()}.
#' @param config Full pipeline config.
#' @param out_dir Output directory of the lipidomics mode.
#' @param clustering_res Optional clustering results (row order of the DE sheet).
#' @return Character vector of written file paths; empty when DE did not run.
write_lipidomics_final_results <- function(pre, de_res, config, out_dir,
                                           clustering_res = NULL) {
    if (is.null(de_res) || is.null(de_res$summary_df)) {
        message("lipidomics final_results: skipped (no DE results)")
        return(character(0))
    }
    final_results <- build_lipidomics_final_results(pre, de_res)

    dirs  <- create_legacy_output_dirs(out_dir)
    files <- save_tsv(final_results, dirs$datasets, "Final_results_lipidomics.tsv")

    cfg_mode  <- config$modes$lipidomics
    excel_cfg <- cfg_mode$excel %||% list()
    files <- c(files, write_final_results_excels_legacy_generic(
        final_results     = final_results,
        config            = config,
        out_dir           = out_dir,
        mode              = "lipidomics",
        id_col            = "feature_id",
        expr_for_de       = pre$expr_work,
        with_cutoffs      = TRUE,
        clustering_res    = clustering_res,
        sample_meta       = pre$meta,
        sample_id_col     = cfg_mode$effects$samples %||% "sample_id",
        annotation_rows   = excel_cfg$annotation_rows,
        sample_label_cols = excel_cfg$sample_label_cols
    ))

    message("lipidomics final_results: wrote ", length(files), " files (",
            nrow(final_results), " lipids)")
    unique(files)
}
