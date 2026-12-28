# R/modules/lipidomics/10_mod_shiny_qc.R
#
# QC views of the lipidomics Shiny payload: PCA, 3-D PCA and sample-distance
# heatmap of the analysed samples, and separately of every sample. Built with
# the core QC functions and the heatmap annotation helper the QC modules use;
# the payload builder (R/domain/lipidomics/15_shiny_export.R) receives them.


# ---- one view ---------------------------------------------------------------

#' PCA, 3-D PCA and sample-distance heatmap of one set of samples
#'
#' Calls the core QC functions the QC module uses, without writing files.
#' The PCA rows and \code{sample_meta} rows are in the same order, the order
#' the app relies on when it pairs them by position.
#'
#' @param pre    A preprocessed lipidomics object: \code{lipid_pre} (every
#'   sample) or \code{lipid_pre_bio} (the analysed samples).
#' @param config Full pipeline config.
#' @return list(sample_meta, pca_object, pca_scores, pca_3d, samples_hm).
#'   \code{pca_3d} is NULL below \code{qc.thresholds.min_samples_for_pca3d}
#'   samples (default 10) and \code{samples_hm} above
#'   \code{qc.thresholds.max_samples_for_heatmaps} (default 120).
lipid_shiny_qc_view <- function(pre, config) {
    cfg        <- config$modes$lipidomics
    sample_col <- cfg$effects$samples %||% "sample_id"
    meta       <- pre$meta
    rownames(meta) <- as.character(meta[[sample_col]])
    expr <- pre$expr_work

    # The QC module colours by the first configured column; one missing from
    # the metadata is skipped there too.
    candidates <- c(as.character(unlist(cfg$effects$color)),
                    cfg$de$condition_column %||% "sample_type")
    color_col <- intersect(candidates, colnames(meta))[1]
    if (is.na(color_col)) {
        stop("lipidomics Shiny QC: none of the colour columns (",
             paste(unique(candidates), collapse = ", "), ") is in the sample metadata.",
             call. = FALSE)
    }
    cfg_view <- cfg
    cfg_view$effects$samples <- sample_col
    cfg_view$effects$color   <- color_col

    p12 <- qc_pca_scatter(expr, meta, cfg_view, pcs = c(1, 2), out_file = NULL)

    thresholds <- cfg$qc$thresholds %||% list()
    pca_3d <- NULL
    if (ncol(expr) >= (thresholds$min_samples_for_pca3d %||% 10)) {
        pca_3d <- qc_pca_3d(expr, meta, cfg_view, out_file = NULL)
    }
    samples_hm <- NULL
    if (ncol(expr) <= (thresholds$max_samples_for_heatmaps %||% 120)) {
        # pheatmap() also draws on the current device: draw on a null one.
        grDevices::pdf(NULL)
        on.exit(grDevices::dev.off(), add = TRUE)
        samples_hm <- qc_sample_distance_heatmap(
            expr, meta, cfg_view, out_file = NULL,
            annot_cols = build_heatmap_annotation(meta, cfg_view))
    }

    pca <- attr(p12, "pca_result")
    if (!identical(rownames(pca$x), rownames(meta))) {
        stop("lipidomics Shiny QC: the PCA rows are not the samples of the metadata in ",
             "its order, which the app relies on.", call. = FALSE)
    }

    list(sample_meta = meta,
         pca_object  = pca,
         pca_scores  = attr(p12, "scores"),
         pca_3d      = pca_3d,
         samples_hm  = samples_hm)
}


#' The QC views of the Shiny payload: analysed samples, and all samples
#'
#' Two separate fits. \code{analysed} is on \code{lipid_pre_bio}, the samples
#' every group comparison uses. \code{all_samples} is on \code{lipid_pre},
#' QC / pool / blank samples included, with a logical \code{analysed} column
#' in its \code{sample_meta} from \code{lipid_is_biological()}, the rule that
#' made \code{lipid_pre_bio}. It is NULL when every sample is biological,
#' since both views would then be the same.
#'
#' @param pre     \code{lipid_pre}.
#' @param pre_bio \code{lipid_pre_bio}.
#' @param config  Full pipeline config.
#' @return list(analysed, all_samples), each from \code{lipid_shiny_qc_view()}.
mod_lipidomics_shiny_qc <- function(pre, pre_bio, config) {
    is_bio <- lipid_is_biological(pre$meta, config$modes$lipidomics)
    all_samples <- NULL
    if (!all(is_bio)) {
        all_samples <- lipid_shiny_qc_view(pre, config)
        if ("analysed" %in% colnames(all_samples$sample_meta)) {
            warning("lipidomics Shiny payload: the sample metadata already has a column ",
                    "'analysed'; in qc_all_samples it is replaced by the pipeline's flag.",
                    call. = FALSE)
        }
        # sample_meta keeps the row order of pre$meta, as is_bio does.
        all_samples$sample_meta$analysed <- is_bio
    }
    list(analysed = lipid_shiny_qc_view(pre_bio, config), all_samples = all_samples)
}
