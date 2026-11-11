# R/domain/proteomics/07g_sample_figures.R
#
# Inputs shared by the whole-matrix sample figures (correlation and z-score
# heatmaps, PCA before/after covariate removal) and the DE clustering heatmap:
# which metadata columns annotate the samples, their colours, and which
# proteins enter a top-N-by-variance set.

#' Metadata columns that annotate samples in the report's heatmaps and PCA
#'
#' The single reader of \code{report$sample_annotation_cols}.
#'
#' @param p_cfg The \code{modes$proteomics} config branch.
#' @return Character vector of column names, or NULL when the key is unset
#'   (callers then keep the condition column, as before).
get_proteomics_sample_annotation_cols <- function(p_cfg) {
    cols <- (p_cfg$report %||% list())[["sample_annotation_cols"]]
    if (is.null(cols) || length(cols) == 0) return(NULL)
    as.character(unlist(cols))
}

#' Sample annotation data.frame for pheatmap and PCA
#'
#' With \code{report$sample_annotation_cols} set, those columns in that order,
#' each as a factor: numeric columns get levels in numeric order (so a time
#' column reads 0, 4, 24 rather than 0, 24, 4), other columns keep the order of
#' first appearance in the metadata. Without the key it is
#' \code{build_heatmap_annotation_col()}, the annotation the clustering heatmap
#' has always used, so nothing changes for other projects.
#'
#' @param meta Sample metadata.
#' @param p_cfg The \code{modes$proteomics} config branch.
#' @return data.frame with sample IDs as rownames, or NULL.
build_proteomics_sample_annotation <- function(meta, p_cfg) {
    cols <- get_proteomics_sample_annotation_cols(p_cfg)
    if (is.null(cols)) return(build_heatmap_annotation_col(meta, p_cfg))

    missing <- setdiff(cols, colnames(meta))
    if (length(missing) > 0) {
        stop("report$sample_annotation_cols names column(s) not in the sample metadata: ",
             paste(missing, collapse = ", "), ".\n",
             "  Available columns: ", paste(colnames(meta), collapse = ", "),
             call. = FALSE)
    }
    sample_col <- p_cfg$effects$samples %||% p_cfg$id_columns$sample_col %||% "SampleID"
    annot <- as.data.frame(lapply(meta[, cols, drop = FALSE], function(x) {
        num <- suppressWarnings(as.numeric(as.character(x)))
        if (is.numeric(x) || (!all(is.na(x)) && identical(is.na(num), is.na(x)))) {
            # Numbers, or numbers read in as text: numeric level order.
            lv <- sort(unique(num[!is.na(num)]))
            factor(num, levels = lv, labels = as.character(lv))
        } else {
            factor(as.character(x), levels = unique(as.character(x[!is.na(x)])))
        }
    }), stringsAsFactors = FALSE)
    colnames(annot) <- cols
    rownames(annot) <- as.character(meta[[sample_col]])
    annot
}

#' Muted colours for the sample annotation bars
#'
#' A sequential purple ramp for columns whose levels came from numbers (an
#' ordered quantity such as time), grey and ochre for two-level columns, and a
#' muted qualitative palette otherwise.
#'
#' @param annot Output of [build_proteomics_sample_annotation()].
#' @return Named list of named colour vectors, as pheatmap's
#'   \code{annotation_colors} expects; NULL for a NULL annotation.
build_sample_annotation_colors <- function(annot) {
    if (is.null(annot) || ncol(annot) == 0) return(NULL)
    out <- lapply(names(annot), function(col) {
        lv <- levels(factor(annot[[col]]))
        n <- length(lv)
        numeric_levels <- !anyNA(suppressWarnings(as.numeric(lv)))
        pal <- if (numeric_levels && n >= 2) {
            grDevices::colorRampPalette(c("#DADAEB", "#54278F"))(n)
        } else if (n == 2) {
            c("#BDBDBD", "#B8864B")
        } else {
            grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(max(n, 1))[seq_len(n)]
        }
        stats::setNames(pal, lv)
    })
    stats::setNames(out, names(annot))
}

#' Proteins for a whole-matrix sample figure
#'
#' Only fully measured proteins are eligible (observed in every sample, so no
#' imputed value enters the set or its ranking). With \code{n} given, the
#' \code{n} with the largest variance across samples, ranked on
#' \code{expr_mat}; ties keep their input order.
#'
#' @param expr_mat Numeric matrix, features x samples (the matrix drawn).
#' @param observed Logical matrix of the same shape, TRUE where measured.
#' @param n Number of proteins, or NULL for every fully measured protein.
#' @return Character vector of feature IDs: in decreasing variance for a
#'   top-N set, in matrix order for the full set.
#' @examples
#' x <- matrix(c(1, 2, 3, 1, 5, 9, 2, 2, 3), nrow = 3, byrow = TRUE,
#'             dimnames = list(c("a", "b", "c"), c("s1", "s2", "s3")))
#' obs <- x > 0
#' obs["b", "s2"] <- FALSE
#' select_top_variable_measured(x, obs, n = 1)  # "a": "b" is not fully measured
select_top_variable_measured <- function(expr_mat, observed, n = NULL) {
    expr_mat <- as.matrix(expr_mat)
    observed <- as.matrix(observed)
    if (!identical(dim(expr_mat), dim(observed))) {
        stop("select_top_variable_measured(): expr_mat and observed must have the same shape.",
             call. = FALSE)
    }
    complete <- select_complete_case_features(!observed)
    ids <- rownames(expr_mat)[complete]
    if (is.null(n)) return(ids)
    v <- apply(expr_mat[complete, , drop = FALSE], 1, stats::var)
    ids[order(-v, seq_along(v))][seq_len(min(n, length(ids)))]
}
