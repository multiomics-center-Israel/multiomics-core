#' Compute PCA on a features x samples matrix and return scores + variance explained
#'
#' @param expr_mat numeric matrix (features x samples)
#' @param pcs integer vector of PCs to return (e.g. c(1,2) or 1:3)
#' @param center logical; center features (default TRUE)
#' @param scale logical; scale features (default FALSE)
#'
#' @return list with:
#'  - pca: prcomp object
#'  - scores: data.frame with columns PC<k> for requested pcs + sample
#'  - var_expl: numeric vector (length = nPCs) of fraction variance explained
compute_pca_scores <- function(expr_mat, pcs = c(1, 2), center = TRUE, scale = FALSE) {
  expr_mat <- as.matrix(expr_mat)
  
  # Replace Inf/NaN with NA, then drop features that are all-NA or zero-variance
  expr_mat[!is.finite(expr_mat)] <- NA
  keep <- apply(expr_mat, 1, function(x) {
    vals <- x[!is.na(x)]
    length(vals) >= 2 && stats::var(vals) > 0
  })
  expr_mat <- expr_mat[keep, , drop = FALSE]
  
  # Impute remaining NAs with row medians for PCA (display only)
  if (any(is.na(expr_mat))) {
    row_meds <- apply(expr_mat, 1, median, na.rm = TRUE)
    for (i in which(rowSums(is.na(expr_mat)) > 0)) {
      expr_mat[i, is.na(expr_mat[i, ])] <- row_meds[i]
    }
  }
  
  pca <- stats::prcomp(t(expr_mat), center = center, scale. = scale)
  
  var_expl <- (pca$sdev^2) / sum(pca$sdev^2)
  
  pcs <- as.integer(pcs)
  if (any(is.na(pcs)) || any(pcs < 1)) stop("pcs must be positive integers.")
  if (max(pcs) > ncol(pca$x)) stop("pcs contains PC index larger than available PCs.")
  
  scores <- as.data.frame(pca$x[, pcs, drop = FALSE])
  colnames(scores) <- paste0("PC", pcs)
  scores$sample <- rownames(scores)
  
  list(
    pca_obj = pca,
    scores = scores,
    var_expl = var_expl
  )
}
#' PCA scatter plot
#'
#' @param expr_mat numeric matrix (features x samples), normalized/imputed.
#' @param meta     metadata table.
#' @param cfg      config$modes$proteomics (effects$samples/color/shape).
#' @param pcs      length-2 vector of PCs to plot, e.g. c(1, 2) or c(1, 3).
#' @param out_file optional path to save plot.
qc_pca_scatter <- function(expr_mat, meta, cfg, pcs = c(1, 2), out_file = NULL) {
  expr_mat <- as.matrix(expr_mat)
  
  # Basic input validation
  if (is.null(colnames(expr_mat)) || length(colnames(expr_mat)) == 0) {
    stop("qc_pca_scatter(): expr_mat must have sample column names.")
  }
  pcs <- as.integer(pcs)
  if (length(pcs) != 2 || anyNA(pcs) || any(pcs < 1)) {
    stop("qc_pca_scatter(): pcs must be a length-2 vector of positive integers, e.g. c(1,2).")
  }
  
  eff <- cfg$effects
  sample_col <- eff$samples
  color_col <- eff$color
  shape_col <- eff$shape
  
  expr_mat <- align_matrix_to_meta(expr_mat, meta, sample_col)
  sample_ids <- colnames(expr_mat)
  meta_sub <- align_meta_to_matrix(sample_ids, meta, sample_col)
  
  # Ensure color_col exists (fail-fast with clear error)
  if (is.null(color_col) || !color_col %in% colnames(meta)) {
    stop("Color column '", color_col, "' not found in metadata.")
  }
  
  # PCA via shared helper
  res <- compute_pca_scores(expr_mat, pcs = pcs, center = TRUE, scale = FALSE)
  scores <- res$scores
  var_expl <- res$var_expl
  
  # Ensure expected PC columns exist (should always be true now)
  needed_pc_cols <- paste0("PC", pcs)
  if (!all(needed_pc_cols %in% colnames(scores))) {
    stop(
      "qc_pca_scatter(): PCA scores missing expected columns: ",
      paste(setdiff(needed_pc_cols, colnames(scores)), collapse = ", ")
    )
  }
  
  pc_labels <- sprintf("PC%d: %.2f%% of variance", seq_along(var_expl), 100 * var_expl)
  
  pc_x <- pcs[1]
  pc_y <- pcs[2]
  
  # Attach ALL metadata columns to scores (not just color/shape)
  # This ensures Shiny has access to all metadata via pca_scores
  for (col in colnames(meta_sub)) {
    if (!col %in% colnames(scores)) {
      scores[[col]] <- meta_sub[[col]]
    }
  }
  
  p <- plot_pca_scatter(
    scores    = scores,
    color_col = color_col,
    shape_col = shape_col,
    pc_x      = pc_x,
    pc_y      = pc_y,
    pc_labels = pc_labels
  )
  
  if (!is.null(out_file)) {
    ggplot2::ggsave(out_file, plot = p, width = 6, height = 5)
  }
  
  # Attach PCA results as attributes (backward compatible - plot is still returned)
  attr(p, "pca_result") <- res$pca_obj
  attr(p, "scores") <- scores # scores now include all metadata
  attr(p, "var_expl") <- var_expl

  p
}


#' Write the labeled-PNG and scores-CSV companions for a PCA scatter
#'
#' The report template renders a "With Sample Names" tab and an interactive
#' plotly tab from two side files (`*_labeled.png` and `*_scores.csv`) that the
#' plain PCA PNG does not provide. This writes both from a plot returned by
#' [qc_pca_scatter()], reusing its attached `scores` so the points stay
#' identical to the plain PNG.
#'
#' @param p A ggplot from [qc_pca_scatter()] (carries `scores` as an attribute).
#' @param out_dir Directory to write the companion files into.
#' @param pcs Length-2 vector of the PCs `p` was built from, e.g. `c(1, 2)`.
#' @return Character vector of file paths written (invisibly).
write_pca_companions <- function(p, out_dir, pcs = c(1, 2)) {
  scores <- attr(p, "scores")
  if (is.null(scores)) {
    warning("write_pca_companions(): plot has no `scores` attribute; skipping.")
    return(invisible(character(0)))
  }
  pcs <- as.integer(pcs)
  base <- sprintf("PCA_PC%d.vs.PC%d", pcs[1], pcs[2])

  # Scores CSV powers the interactive plotly tab (needs sample + PC + color col).
  f_scores <- file.path(out_dir, paste0(base, "_scores.csv"))
  utils::write.csv(scores, f_scores, row.names = FALSE)

  # Labeled PNG: same scatter with sample names. ggrepel keeps labels readable
  # at small n; fall back to geom_text if the package is unavailable.
  label_layer <- if (requireNamespace("ggrepel", quietly = TRUE)) {
    ggrepel::geom_text_repel(ggplot2::aes(label = sample), size = 3,
                             max.overlaps = Inf, show.legend = FALSE)
  } else {
    ggplot2::geom_text(ggplot2::aes(label = sample), size = 3,
                       vjust = -0.6, show.legend = FALSE)
  }
  f_labeled <- file.path(out_dir, paste0(base, "_labeled.png"))
  ggplot2::ggsave(f_labeled, plot = p + label_layer, width = 6, height = 5)

  invisible(c(f_scores, f_labeled))
}


#' 3D PCA plot (PC1 vs PC2 vs PC3)
#'
#' @param expr_mat numeric matrix (features x samples), normalized/imputed.
#' @param meta     metadata table.
#' @param cfg      config$modes$proteomics (effects$samples/color/shape).
#' @param out_file optional HTML path to save widget (if NULL, does not save).
#' @param title    optional plot title; NULL (default) keeps the default title.
#'
#' @return plotly object (interactive 3D PCA).
qc_pca_3d <- function(expr_mat, meta, cfg, out_file = NULL, title = NULL) {
  expr_mat <- as.matrix(expr_mat)
  meta <- as.data.frame(meta)
  
  eff <- cfg$effects
  sample_col <- eff$samples
  color_col <- eff$color
  shape_col <- eff$shape
  label_col <- eff$label
  if (is.null(shape_col)) shape_col <- NULL
  
  if (!sample_col %in% colnames(meta)) {
    stop("Sample column '", sample_col, "' not found in metadata.")
  }
  
  expr_mat <- align_matrix_to_meta(expr_mat, meta, sample_col)
  sample_ids <- colnames(expr_mat)
  meta_sub <- align_meta_to_matrix(sample_ids, meta, sample_col)
  
  # PCA via shared helper
  res <- compute_pca_scores(expr_mat, pcs = 1:3, center = TRUE, scale = FALSE)
  scores <- res$scores
  var_expl <- res$var_expl
  
  pc_labels <- sprintf("PC%d (%.1f%%)", seq_along(var_expl), 100 * var_expl)
  
  # Attach metadata (order is aligned)
  scores[[color_col]] <- as.factor(meta_sub[[color_col]])
  if (!is.null(shape_col) && shape_col %in% colnames(meta_sub)) {
    scores[[shape_col]] <- as.factor(meta_sub[[shape_col]])
  }
  
  # Attach label column if configured
  if (!is.null(label_col) && label_col %in% colnames(meta_sub)) {
    scores[[label_col]] <- meta_sub[[label_col]]
  }
  
  # Hover text
  hover_text <- if ("sample" %in% colnames(scores)) scores$sample else colnames(expr_mat)
  if (!is.null(label_col) && label_col %in% colnames(scores)) {
    hover_text <- paste0(hover_text, "<br>", label_col, ": ", scores[[label_col]])
  }
  if (!is.null(color_col)) {
    hover_text <- paste0(hover_text, "<br>", color_col, ": ", scores[[color_col]])
  }
  if (!is.null(shape_col) && shape_col %in% colnames(scores)) {
    hover_text <- paste0(hover_text, "<br>", shape_col, ": ", scores[[shape_col]])
  }
  
  has_shape <- !is.null(shape_col) && shape_col %in% colnames(scores)
  
  scores[[color_col]] <- as.factor(meta_sub[[color_col]])
  color_levels <- levels(scores[[color_col]])
  default_colors <- c(
    "#636EFA", "#EF553B", "#00CC96", "#AB63FA", "#FFA15A",
    "#19D3F3", "#FF6692", "#B6E880", "#FF97FF", "#FECB52"
  )
  color_map <- stats::setNames(
    default_colors[seq_along(color_levels)],
    color_levels
  )
  
  plotly_symbols <- c("circle", "square", "diamond", "cross",
                      "x", "triangle-up", "triangle-down", "star")
  if (has_shape) {
    shape_levels <- levels(scores[[shape_col]])
    symbol_map <- stats::setNames(
      plotly_symbols[seq_along(shape_levels)],
      shape_levels
    )
  }
  
  legend_title <- if (has_shape) {
    paste(color_col, shape_col, sep = " / ")
  } else {
    color_col
  }
  
  scores$.hover <- hover_text
  plt <- plotly::plot_ly()
  
  # One trace per color x shape combination, single combined legend
  for (clr in color_levels) {
    if (has_shape) {
      for (shp in shape_levels) {
        idx <- scores[[color_col]] == clr & scores[[shape_col]] == shp
        if (!any(idx)) next
        sub <- scores[idx, , drop = FALSE]
        combo_name <- paste0(clr, "\n", shp)
        plt <- plotly::add_markers(
          plt, data = sub, x = ~PC1, y = ~PC2, z = ~PC3,
          type = "scatter3d",
          marker = list(
            color = color_map[[clr]],
            symbol = symbol_map[[shp]],
            size = 6
          ),
          text = sub$.hover, hoverinfo = "text",
          name = combo_name,
          showlegend = TRUE
        )
      }
    } else {
      idx <- scores[[color_col]] == clr
      sub <- scores[idx, , drop = FALSE]
      plt <- plotly::add_markers(
        plt, data = sub, x = ~PC1, y = ~PC2, z = ~PC3,
        type = "scatter3d",
        marker = list(color = color_map[[clr]], size = 6),
        text = sub$.hover, hoverinfo = "text",
        name = clr,
        showlegend = TRUE
      )
    }
  }
  
  plt <- plotly::layout(
    plt,
    scene = list(
      xaxis = list(title = pc_labels[1]),
      yaxis = list(title = pc_labels[2]),
      zaxis = list(title = pc_labels[3])
    ),
    title = title %||% "3D PCA: PC1 vs PC2 vs PC3",
    legend = list(title = list(text = legend_title))
  )
  
  if (!is.null(out_file)) {
    if (!rmarkdown::pandoc_available()) {
      warning("3D PCA not saved to disk (pandoc required for self-contained HTML).")
    } else {
      tryCatch(
        htmlwidgets::saveWidget(widget = plt, file = out_file, selfcontained = TRUE),
        error = function(e) {
          warning("3D PCA save failed: ", conditionMessage(e))
        }
      )
    }
    # Defense-in-depth: remove any auxiliary _files directory
    if (grepl("\\.html$", out_file, ignore.case = TRUE)) {
      lib_dir <- sub("\\.html$", "_files", out_file, ignore.case = TRUE)
      if (dir.exists(lib_dir)) unlink(lib_dir, recursive = TRUE)
    }
  }
  
  plt
}

#------- HELPERS -------

#' Prepare data for QC plotting
#'
#' Handles common tasks: matrix conversion, metadata matching, and annotation creation.
#' Includes strict validation to fail fast on data inconsistencies (duplicates, missing samples).
#'
#' @param expr Numeric matrix or data.frame.
#' @param meta Metadata data.frame.
#' @param cfg Config object containing effects$samples and effects$color.
#' @return A list containing aligned expr, meta, annot, and column names.
prepare_qc_data <- function(expr, meta, cfg) {
  # 1. Ensure Expression is a Matrix with Names
  expr <- as.matrix(expr)
  sample_ids <- colnames(expr)
  
  # FIX: Handle empty matrix or NULL colnames
  if (is.null(sample_ids) || length(sample_ids) == 0) {
    stop("Expression matrix must have non-empty column names (sample IDs).")
  }
  
  if (anyDuplicated(sample_ids)) {
    stop("Expression matrix contains duplicate column names/sample IDs.")
  }
  
  # 2. Extract Config & Validate Keys
  eff <- cfg$effects
  if (is.null(eff$samples) || is.null(eff$color)) {
    stop("Config must contain cfg$effects$samples and cfg$effects$color")
  }
  sample_col <- eff$samples
  color_col <- eff$color
  
  # NEW: Extract shape column from config if it exists
  shape_col <- eff$shape
  
  # 3. Ensure Metadata is a base data.frame (safe against tibbles)
  meta <- as.data.frame(meta)
  
  # 4. Validate Columns Existence in Metadata
  if (!sample_col %in% colnames(meta)) {
    stop(sprintf("Sample column '%s' not found in metadata.", sample_col))
  }
  if (!color_col %in% colnames(meta)) {
    stop(sprintf("Color/Condition column '%s' not found in metadata.", color_col))
  }
  
  # NEW: Validate shape column existence if defined in config
  if (!is.null(shape_col) && !shape_col %in% colnames(meta)) {
    stop(sprintf("Shape column '%s' defined in config but not found in metadata.", shape_col))
  }
  
  # FIX: Critical check for duplicates in metadata ID column
  # match() returns the first hit, so duplicates would be silently ignored without this.
  if (anyDuplicated(meta[[sample_col]])) {
    stop(sprintf("Metadata column '%s' contains duplicate sample IDs.", sample_col))
  }
  
  # 5. Match Metadata to Expression Columns
  # This guarantees that meta_sub rows are 1:1 with expr columns
  meta_sub <- meta[match(sample_ids, meta[[sample_col]]), , drop = FALSE]
  
  # 6. Verify Integrity (Missing samples)
  # FIX: Detailed error message with count + examples
  if (any(is.na(meta_sub[[sample_col]]))) {
    missing_mask <- is.na(meta_sub[[sample_col]])
    missing_samples <- sample_ids[missing_mask]
    
    stop(sprintf(
      "Found %d samples in expression matrix missing from metadata column '%s'. Examples: %s",
      length(missing_samples),
      sample_col,
      paste(head(missing_samples, 3), collapse = ", ")
    ))
  }
  
  # FIX: Extra sanity check for 1:1 alignment
  if (nrow(meta_sub) != ncol(expr)) {
    stop("Internal error: metadata alignment failed (meta_sub rows != expr columns).")
  }
  
  # 7. Create Generic Annotation (for pheatmap)
  # Start with the mandatory Condition/Color column
  annot <- data.frame(
    Condition = meta_sub[[color_col]],
    row.names = sample_ids,
    stringsAsFactors = FALSE
  )
  
  # NEW: Dynamically add the shape column to the annotation data frame if present
  if (!is.null(shape_col)) {
    annot[[shape_col]] <- meta_sub[[shape_col]]
  }
  
  list(
    expr = expr,
    meta = meta_sub, # Perfectly aligned with expr columns
    annot = annot,
    sample_col = sample_col,
    color_col = color_col,
    shape_col = shape_col, # Added to the returned list for traceability
    sample_ids = sample_ids
  )
}
#' Convert Expression Matrix to Long Format
#'
#' Used for ggplot2. Optimized to use 'rep' since data is already aligned.
to_long_format <- function(prep_data) {
  n_features <- nrow(prep_data$expr)
  
  # Vectorized creation of long vectors
  norm_expr_long <- data.frame(
    sample = rep(prep_data$sample_ids, each = n_features),
    value = as.vector(prep_data$expr),
    stringsAsFactors = FALSE
  )
  
  # OPTIMIZATION: Use rep() instead of match()
  # Since prep_data$meta is guaranteed to be sorted by sample_ids (from prepare_qc_data),
  # we can simply repeat each condition n_features times.
  cond_values <- prep_data$meta[[prep_data$color_col]]
  norm_expr_long[[prep_data$color_col]] <- rep(cond_values, each = n_features)
  
  # Filter non-finite values (NA/NaN/Inf) to keep plots clean
  norm_expr_long[is.finite(norm_expr_long$value), , drop = FALSE]
}


#------- MAIN PLOTTING FUNCTIONS -------


#' Boxplots of normalized expression per sample
#' @param expr_norm Expression matrix (genes x samples)
#' @param meta Sample metadata data.frame
#' @param cfg Mode config with effects$color, effects$samples
#' @param out_file Optional output file path
#' @param title Optional custom title (default: "Normalized expression boxplots")
norm_boxplot <- function(expr_norm, meta, cfg, out_file = NULL, title = NULL,
                         y_label = "log2(normalized intensity)") {
  d <- prepare_qc_data(expr_norm, meta, cfg)
  norm_expr_long <- to_long_format(d)

  if (is.null(title)) title <- "Normalized expression boxplots"

  plot_title <- title %||% "Normalized expression boxplots"

  p <- ggplot2::ggplot(
    norm_expr_long,
    ggplot2::aes(x = sample, y = value, colour = .data[[d$color_col]])
  ) +
    ggplot2::geom_boxplot(outlier.size = 0.4) +
    ggplot2::labs(
      title  = plot_title,
      x      = "Sample",
      y      = y_label,
      colour = d$color_col
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1)
    )
  
  if (!is.null(out_file)) {
    ggplot2::ggsave(out_file, plot = p, width = 8, height = 5)
  }
  
  invisible(p)
}


#' RLE (Relative Log Expression) boxplot per sample
#'
#' Computes per-feature deviation from the row median and draws a boxplot
#' per sample.  Well-normalized data centers around zero with tight IQRs.
#' @param expr_norm Expression matrix (features x samples, log2 scale)
#' @param meta Sample metadata data.frame
#' @param cfg Mode config with effects$color, effects$samples
#' @param out_file Optional output file path
qc_rle_boxplot <- function(expr_norm, meta, cfg, out_file = NULL) {
  d <- prepare_qc_data(expr_norm, meta, cfg)
  
  row_medians <- apply(d$expr, 1, stats::median, na.rm = TRUE)
  rle_mat <- d$expr - row_medians
  
  n_features <- nrow(rle_mat)
  rle_long <- data.frame(
    sample = rep(d$sample_ids, each = n_features),
    value  = as.vector(rle_mat),
    stringsAsFactors = FALSE
  )
  cond_values <- d$meta[[d$color_col]]
  rle_long[[d$color_col]] <- rep(cond_values, each = n_features)
  rle_long <- rle_long[is.finite(rle_long$value), , drop = FALSE]
  
  p <- ggplot2::ggplot(
    rle_long,
    ggplot2::aes(x = sample, y = value, colour = .data[[d$color_col]])
  ) +
    ggplot2::geom_boxplot(outlier.size = 0.4) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    ggplot2::labs(
      title  = "Relative Log Expression (RLE)",
      x      = "Sample",
      y      = "Deviation from feature median",
      colour = d$color_col
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1)
    )
  
  if (!is.null(out_file)) {
    ggplot2::ggsave(out_file, plot = p, width = 8, height = 5)
  }
  
  invisible(p)
}


#' Histogram summary of normalized expression by condition
norm_histogram_summary <- function(expr_norm, meta, cfg, out_file = NULL) {
  d <- prepare_qc_data(expr_norm, meta, cfg)
  norm_expr_long <- to_long_format(d)
  
  p <- ggplot2::ggplot(
    norm_expr_long,
    ggplot2::aes(x = value, fill = .data[[d$color_col]])
  ) +
    ggplot2::geom_histogram(alpha = 0.6, bins = 60, position = "identity") +
    ggplot2::facet_wrap(as.formula(paste("~", d$color_col)), nrow = 1, scales = "free_y") +
    ggplot2::labs(
      title = "Normalized expression histograms by condition",
      x     = "log2(normalized intensity)",
      y     = "Frequency",
      fill  = d$color_col
    ) +
    ggplot2::theme_minimal()
  
  if (!is.null(out_file)) {
    ggplot2::ggsave(out_file, plot = p, width = 8, height = 4)
  }
  
  invisible(p)
}

#' QC expression heatmap of the top variable features
#'
#' @param expr_mat Expression matrix (features x samples).
#' @param meta Sample metadata.
#' @param cfg Mode config with \code{effects} (samples, color, shape).
#' @param stage Label used in the title, e.g. \code{"rna"}.
#' @param out_file Optional PNG path.
#' @param cluster_cols,cluster_rows Passed to \code{plot_heatmap_core()}.
#' @param annot_cols Metadata columns for the sample annotation bars. NULL
#'   (default) keeps the color column plus the shape column, as before.
#' @param annot Optional ready-made annotation data.frame (rownames = sample
#'   IDs), used as is after alignment to the matrix columns; overrides
#'   \code{annot_cols}. NULL (default) changes nothing.
#' @param annot_colors Optional pheatmap \code{annotation_colors} list.
#' @param title Optional plot title; NULL (default) keeps the stage title.
#' @return The pheatmap object.
wrap_qc_heatmap <- function(expr_mat, meta, cfg, stage, out_file = NULL,
                            cluster_cols = TRUE, cluster_rows = TRUE,
                            annot_cols = NULL, annot = NULL, annot_colors = NULL,
                            title = NULL) {
  # 1. Prepare Data
  d <- prepare_qc_data(expr_mat, meta, cfg)

  if (!is.null(annot)) {
    annot <- annot[d$sample_ids, , drop = FALSE]
  } else if (!is.null(annot_cols)) {
    # Same columns as the sibling QC heatmaps, so the clustered and unclustered
    # views carry the same annotation bars.
    # d$meta is already aligned 1:1 with the matrix columns.
    annot <- as.data.frame(d$meta)[, annot_cols, drop = FALSE]
    rownames(annot) <- d$sample_ids
  } else {
    # Rename column to match config
    col_name <- d$color_col
    annot <- d$annot
    if ("Condition" %in% names(annot)) {
      colnames(annot)[which(names(annot) == "Condition")] <- col_name
    }
  }
  
  ph <- plot_heatmap_core(
    expr_mat = d$expr,
    annotation_col = annot,
    title = title %||% paste0("QC: Sample ", stage, " Expression"),
    max_rows = 2000,
    cluster_rows = cluster_rows,
    cluster_cols = cluster_cols,
    annotation_colors = if (is.null(annot_colors)) NA else annot_colors
  )
  
  if (!is.null(out_file)) {
    save_heatmap_to_file(ph, out_file)
  }
  
  return(ph)
}

#' Sample–sample correlation heatmap (proteomics QC)
#' @param annot_cols Character vector of metadata columns for annotations.
#'   If NULL (default), uses cfg$effects$color only (backward compatible).
#' @param show_labels Show sample names on axes (default FALSE to prevent overload)
#' @param cluster_samples Enable hierarchical clustering (default TRUE)
#' @param adjust_scale Adjust color scale for tight correlation ranges (default TRUE)
#' @param annot Optional ready-made annotation data.frame (rownames = sample
#'   IDs), aligned to the matrix columns; overrides annot_cols. NULL changes nothing.
#' @param annot_colors Optional pheatmap annotation_colors list.
# qc_sample_correlation_heatmap <- function(expr_mat, meta, cfg, out_file,
#                                           annot_cols = NULL,
#                                           method = "pearson",
#                                           fontsize = 10,
#                                           show_labels = TRUE,
#                                           cluster_samples = TRUE,
#                                           adjust_scale = TRUE) {
#   d <- prepare_qc_data(expr_mat, meta, cfg)
# 
#   # Build annotations: use multi-column if provided, otherwise default
#   if (!is.null(annot_cols)) {
#     annot <- d$meta[d$sample_ids, annot_cols, drop = FALSE]
#     rownames(annot) <- d$sample_ids
#   } else {
#     annot <- d$annot  # Default single-column annotation
#   }
# 
#   ph <- plot_sample_correlation_heatmap(
#     expr_mat = d$expr,
#     method = method,
#     annotation_col = annot,
#     fontsize = fontsize,
#     show_labels = show_labels,
#     cluster_rows = cluster_samples,
#     cluster_cols = cluster_samples,
#     adjust_scale = adjust_scale
#   )
# 
#   # Issue 3 & 6 FIX: Larger canvas for better legend placement and readability
#   save_heatmap_to_file(ph, out_file, width = 2400, height = 2000, res = 150)
#   invisible(ph)
# }
# 
# 
# 



qc_sample_correlation_heatmap <- function(expr_mat, meta, cfg, out_file,
                                          annot_cols = NULL,
                                          method = "pearson",
                                          fontsize = 10,
                                          show_labels = TRUE,
                                          cluster_samples = TRUE,
                                          adjust_scale = FALSE,
                                          annot = NULL,
                                          annot_colors = NULL,
                                          title = NULL) {
  d <- prepare_qc_data(expr_mat, meta, cfg)
  
  # Build annotations: a ready-made one (aligned here), else multi-column if
  # provided, otherwise default
  if (!is.null(annot)) {
    annot <- annot[d$sample_ids, , drop = FALSE]
  } else if (!is.null(annot_cols)) {
    annot <- d$meta[d$sample_ids, annot_cols, drop = FALSE]
    rownames(annot) <- d$sample_ids
  } else {
    annot <- d$annot  # Default single-column annotation
  }
  
  # --- CUSTOM COLOR FIX: High correlation = Dark Blue ---
  # Define a high-contrast palette from white/light blue to dark blue
  custom_colors <- grDevices::colorRampPalette(c("#F7FBFF", "#084594"))(100)
  # ------------------------------------------------------
  
  ph <- plot_sample_correlation_heatmap(
    expr_mat = d$expr,
    method = method,
    annotation_col = annot,
    colors = custom_colors,  # Passing the custom colors here
    main = title,
    fontsize = fontsize,
    show_labels = show_labels,
    cluster_rows = cluster_samples,
    cluster_cols = cluster_samples,
    adjust_scale = adjust_scale,
    annotation_colors = annot_colors
  )
  
  # Issue 3 & 6 FIX: Larger canvas for better legend placement and readability
  save_heatmap_to_file(ph, out_file, width = 2400, height = 2000, res = 150)
  invisible(ph)
}

#' Features a sample-distance computation uses
#'
#' The one place that decides which features enter a QC sample distance, so the
#' heatmap and an exported distance matrix cannot disagree about it.
#'
#' @param expr_mat Numeric matrix or data.frame (features x samples).
#' @param with_na  FALSE (default) keeps only features observed in every sample
#'   of \code{expr_mat}; TRUE keeps every feature.
#' @return The numeric matrix restricted to those features, columns unchanged.
#' @examples
#' m <- matrix(c(1, NA, 3, 4, 5, 6), nrow = 3,
#'             dimnames = list(c("f1", "f2", "f3"), c("S1", "S2")))
#' qc_distance_features(m)   # f2 is dropped
qc_distance_features <- function(expr_mat, with_na = FALSE) {
  # as.matrix first: complete.cases() on a data.frame would coerce differently.
  expr_mat <- as.matrix(expr_mat)
  if (!with_na) {
    expr_mat <- expr_mat[stats::complete.cases(expr_mat), , drop = FALSE]
  }
  expr_mat
}


#' Sample–sample distance matrix (QC)
#'
#' The distances \code{qc_sample_distance_heatmap()} draws, as numbers: the
#' same features (\code{qc_distance_features()}) and the same
#' \code{stats::dist()} call as \code{plot_sample_distance_heatmap()}.
#'
#' @param expr_mat    Numeric matrix (features x samples), columns named by
#'   sample ID.
#' @param dist_method Distance passed to \code{stats::dist()}; the heatmap's
#'   default is \code{"euclidean"}.
#' @param with_na     As in \code{qc_distance_features()}.
#' @return A symmetric numeric matrix (samples x samples) with the column
#'   order of \code{expr_mat}, and attribute \code{n_features}: the number of
#'   features the distances are computed over.
#' @examples
#' m <- matrix(c(0, 0, 3, 4), nrow = 2, dimnames = list(c("f1", "f2"), c("S1", "S2")))
#' qc_sample_distance_matrix(m)   # distance 5 between S1 and S2
qc_sample_distance_matrix <- function(expr_mat, dist_method = "euclidean",
                                      with_na = FALSE) {
  expr_mat <- qc_distance_features(expr_mat, with_na = with_na)
  d <- as.matrix(stats::dist(t(expr_mat), method = dist_method))
  attr(d, "n_features") <- nrow(expr_mat)
  d
}


#' Sample–sample distance heatmap (QC)
#' @param annot_cols Character vector of metadata columns for annotations.
#'   If NULL (default), uses cfg$effects$color only (backward compatible).
#' @param show_labels Show sample names on axes (default FALSE to prevent overload)
#' @param cluster_samples Enable hierarchical clustering (default TRUE)
#' @param title Optional plot title; NULL (default) keeps the default title.
qc_sample_distance_heatmap <- function(expr_mat, meta, cfg, out_file,
                                       annot_cols = NULL,
                                       with_na = FALSE,
                                       fontsize = 10,
                                       show_labels = TRUE,
                                       cluster_samples = TRUE,
                                       title = NULL) {
  expr_mat <- qc_distance_features(expr_mat, with_na = with_na)

  # Validate & Prepare (after filtering NAs)
  d <- prepare_qc_data(expr_mat, meta, cfg)
  
  # Build annotations: use multi-column if provided, otherwise default
  if (!is.null(annot_cols)) {
    annot <- d$meta[d$sample_ids, annot_cols, drop = FALSE]
    rownames(annot) <- d$sample_ids
  } else {
    annot <- d$annot  # Default single-column annotation
  }
  
  ph <- plot_sample_distance_heatmap(
    expr_mat = d$expr,
    annotation_col = annot,
    main = title,
    fontsize = fontsize,
    show_labels = show_labels,
    cluster_rows = cluster_samples,
    cluster_cols = cluster_samples
  )
  
  # Issue 3 & 6 FIX: Larger canvas for better legend placement and readability
  save_heatmap_to_file(ph, out_file, width = 2400, height = 2000, res = 150)
  invisible(ph)
}


#' Density overlay of normalized expression
qc_omic_density <- function(expr_mat, meta, cfg, out_file = NULL,
                            alpha = 0.3, show_legend = TRUE,
                            title = "Density plot of normalized intensities") {
  # Keeping prepare_qc_data here intentionally.
  d <- prepare_qc_data(expr_mat, meta, cfg)
  norm_expr_long <- to_long_format(d)
  
  # Task 2: Density line only (no fill) - remove fill aesthetic, set alpha=1
  p <- ggplot2::ggplot(norm_expr_long, ggplot2::aes(x = value, colour = .data[["sample"]])) +
    ggplot2::geom_density(alpha = 1) +
    ggplot2::labs(title = title, x = "Intensity", colour = d$color_col) +
    ggplot2::theme_minimal()
  
  if (!show_legend) {
    p <- p + ggplot2::theme(legend.position = "none")
  }
  
  
  
  if (!is.null(out_file)) {
    if (!grepl("\\.png$", out_file, ignore.case = TRUE)) {
      out_file <- paste0(out_file, ".png")
    }
    ggplot2::ggsave(out_file, p, width = 10, height = 6, dpi = 150)
  }
  
  invisible(p)
}

# (Existing function, kept for completeness)
#' Imputation QC Summary (Wrapper)
#'
#' @param imputed Numeric matrix (imputed expression)
#' @param imputed_flag Logical matrix (TRUE if imputed)
#' @param cfg Config object (optional, for consistency but unused logic-wise)
#' @param out_file Output file path
#' @return ggplot object
qc_imputation_summary <- function(imputed, imputed_flag, cfg = NULL, out_file = NULL) {
  imp_width <- cfg$imputation$width %||% NULL
  imp_shift <- cfg$imputation$downshift %||% NULL
  p <- plot_imputation_summary(imputed, imputed_flag, width = imp_width, downshift = imp_shift)
  
  if (!is.null(out_file)) {
    # Ensure correct extension if missing
    if (!grepl("\\.png$", out_file, ignore.case = TRUE)) {
      out_file <- paste0(out_file, ".png")
    }
    ggplot2::ggsave(out_file, plot = p, width = 12, height = 8, dpi = 150)
  }
  
  invisible(p)
}


#' Write per-sample imputation histograms (Batch writer)
#' Refactored: Uses ggsave and returns objects
write_imputation_histograms_per_sample <- function(expr_mat, imputed_flag, out_dir) {
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  sample_ids <- colnames(expr_mat)
  files <- character(0)
  plots <- list()
  for (s in sample_ids) {
    p <- plot_imputation_histogram_one_sample(expr_mat, imputed_flag, s)
    f <- file.path(out_dir, paste0("X", s, ".png"))
    ggplot2::ggsave(filename = f, plot = p, width = 3.33, height = 6, dpi = 150)
    files <- c(files, f)
    plots[[paste0("sample_", s)]] <- p
  }
  
  return(list(files = files, plots = plots))
}