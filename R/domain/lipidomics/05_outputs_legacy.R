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


#' Write lipidomics final results (TSV + Excel)
#'
#' Same deliverable as the metabolomics pipeline: one table per lipid with the
#' annotations (name, class, formula, m/z, RT, ...), the normalized intensities,
#' and the DE statistics of every contrast.
#' - Datasets/Final_results_lipidomics.tsv
#' - Final_results_ALL_P_*.xlsx (all lipids; sample annotation rows on top,
#'   statistics grouped by contrast, Cutoffs sheet with live up/down formulas)
#' - Final_results_DE_P_*.xlsx (significant lipids only, with hierarchical order
#'   from the clustering module and z-scores)
#'
#' @param pre Preprocessing results (expr_work, meta, row_data).
#' @param de_res DE results from mod_lipidomics_de().
#' @param config Full config.
#' @param out_dir Output directory of the lipidomics mode.
#' @param clustering_res Optional clustering results (row order of the DE sheet).
#' @return Character vector of written file paths.
write_lipidomics_final_results <- function(pre, de_res, config, out_dir,
                                           clustering_res = NULL) {
    if (is.null(de_res) || is.null(de_res$summary_df)) {
        message("lipidomics final_results: skipped (no DE results)")
        return(character(0))
    }

    dirs  <- create_legacy_output_dirs(out_dir)
    files <- character(0)

    contrast_labels <- names(de_res$de_tables)
    if (is.null(contrast_labels) || length(contrast_labels) == 0)
        stop("lipidomics final_results: no contrast labels found in de_res$de_tables")

    # build_final_results_generic() matches annotations by rownames
    rd <- pre$row_data
    if (!is.null(rd) && "feature_id" %in% colnames(rd))
        rownames(rd) <- as.character(rd$feature_id)

    final_results <- lipid_build_final_results_metabolomics(
        pre             = pre,
        summary_df      = de_res$summary_df,
        contrast_labels = contrast_labels,
        row_data        = rd,
        feature_id_col  = "feature_id"
    )

    files <- c(files, save_tsv(final_results, dirs$datasets,
                               "Final_results_lipidomics.tsv"))

    # The lipidomics DE flags a lipid on the ADJUSTED p-value (build_de_summary),
    # so the Cutoffs sheet / live up-down formulas must use FDR as well.
    cfg_x <- config
    cfg_x$modes$lipidomics$de$use_adj_for_pass1 <- TRUE

    excel_cfg     <- config$modes$lipidomics$excel %||% list()
    sample_id_col <- config$modes$lipidomics$effects$samples %||% "sample_id"

    excel_files <- tryCatch(
        write_final_results_excels_legacy_generic(
            final_results     = final_results,
            config            = cfg_x,
            out_dir           = out_dir,
            mode              = "lipidomics",
            id_col            = "feature_id",
            expr_for_de       = pre$expr_work,
            with_cutoffs      = TRUE,
            clustering_res    = clustering_res,
            sample_meta       = pre$meta,
            sample_id_col     = sample_id_col,
            annotation_rows   = excel_cfg$annotation_rows,
            sample_label_cols = excel_cfg$sample_label_cols
        ),
        error = function(e) {
            warning("Excel export failed: ", e$message)
            character(0)
        }
    )
    files <- c(files, excel_files)

    message("lipidomics final_results: wrote ", length(files), " files (",
            nrow(final_results), " lipids)")
    unique(files)
}
