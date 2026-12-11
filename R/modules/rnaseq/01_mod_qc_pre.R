#' RNA-seq pre-DE QC module
#'
#' QC plots that depend only on preprocessing outputs.
#' Mirrors Proteomics logic using core plotting functions.
#'
#' @param pre List returned by preprocess_rna()
#' @param config Full config list
#' @param out_dir Output root directory
#' @return list(plots, files, objects, ...)
mod_rnaseq_qc_pre <- function(pre, config, out_dir) {
    stage <- "rna"
    assert_pre_contract(pre, stage = stage)

    dirs <- create_legacy_output_dirs(out_dir, create = TRUE)
    out_qc <- dirs$diagnostic_plots
    cfg <- with_rna_sample_col(config$modes$rna)

    plots <- list()
    files <- character(0)

    # expr_work (the analysis matrix) is shown only by the distribution plots;
    # every sample-structure plot (PCA, sample and expression heatmaps) uses the
    # QC matrix, which for TMMlogCPM is log2(TMM CPM + qc$cpm_pseudocount).
    mat <- pre$expr_work
    qc_mat <- rna_qc_expr(pre, cfg$qc)
    qc_transform <- resolve_rna_qc_transform(pre$info, cfg$qc)
    message(sprintf("  QC plots use %s; the analysis matrix (expr_work) is %s",
                    qc_transform$label, pre$info$expr_work_method %||% "of unknown method"))
    meta <- pre$meta

    # --- Validate color/shape configuration ---
    validate_effects_config(cfg$effects)

    primary_color <- rna_qc_color_values(cfg)[1]

    # ---------- Sample-structure plots (PCA, sample and expression heatmaps) ----------
    structure <- draw_rna_sample_structure_plots(qc_mat, meta, cfg, out_qc, stage = stage)
    files <- c(files, structure$files)
    plots <- c(plots, structure$plots)
    primary_pca <- structure$plots$pca_1_2

    # ---------- Density (primary color only) ----------
    cfg_temp <- cfg
    cfg_temp$effects$color <- primary_color
    f_hist <- file.path(out_qc, "rna_histograms_summary.png")
    p_dens <- qc_omic_density(
        mat, meta, cfg_temp,
        out_file = f_hist,
        title = sprintf("Density of normalized expression (analysis matrix, %s)",
                        pre$info$expr_work_method %||% "normalized")
    )
    files <- c(files, f_hist)
    plots$density <- p_dens

    # ---------- Boxplots (primary color only) ----------
    # Raw counts boxplot (before normalization)
    f_box_raw <- file.path(out_qc, "raw_boxplot.png")
    raw_log2 <- log2(pre$expr_filt + 1)  # log2(counts + 1) for visualization
    p_bp_raw <- norm_boxplot(raw_log2, meta, cfg_temp, out_file = f_box_raw,
                             title = "Raw Counts (log2 + 1) — Before Normalization")
    files <- c(files, f_box_raw)
    plots$boxplot_raw <- p_bp_raw

    # Normalized boxplot
    f_box <- file.path(out_qc, "norm_boxplot.png")
    p_bp <- norm_boxplot(mat, meta, cfg_temp, out_file = f_box,
                         title = sprintf("Normalized expression (analysis matrix, %s)",
                                         pre$info$expr_work_method %||% "normalized"))
    files <- c(files, f_box)
    plots$boxplot <- p_bp

    # ---------- Extract PCA objects from plot attributes (primary PCA plot) ----------
    pca_obj <- attr(primary_pca, "pca_result")
    scores <- attr(primary_pca, "scores")
    var_expl <- attr(primary_pca, "var_expl")

    eff_color <- cfg$effects$color %||% NULL
    eff_shape <- cfg$effects$shape %||% NULL

    # objects list (Proteomics style)
    objs <- list(
        norm_log_counts_pca = pca_obj,
        pca_scores = assert_pca_scores(scores, context = "rnaseq QC"),
        var_expl = var_expl,
        color = eff_color,
        shape = eff_shape
    )

    list(
        files = unique(files),
        plots = plots,
        objects = objs,
        # Kept at top level: build_shiny_payload_rnaseq() reads them from here
        norm_log_counts_pca = pca_obj,
        pca_scores = assert_pca_scores(scores, context = "rnaseq QC"),
        # What produced expr_work (a failed VST falls back to TMMlogCPM).
        expr_work_method = pre$info$expr_work_method
    )
}

#' Colour columns of the RNA QC plots
#'
#' @param cfg The `config$modes$rna` list.
#' @return Character vector of `effects$color` values; the first is the
#'   primary colour.
rna_qc_color_values <- function(cfg) {
    color_config <- cfg$effects$color
    if (is.null(color_config)) {
        stop("Config error: effects$color is required but missing")
    }
    as.character(color_config)
}

#' Draw the RNA sample-structure QC plots for one matrix
#'
#' PCA (PC1 vs PC2 and PC1 vs PC3 per colour column, 3D, top variable genes),
#' the sample distance and correlation heatmaps and the three expression
#' heatmaps. Called for the QC matrix by [mod_rnaseq_qc_pre()] and, with a
#' suffix and a title tag, for its batch-corrected copy by
#' [mod_rnaseq_batch_qc()], so both sets are drawn by the same code.
#'
#' Two of these plots show a subset of the genes chosen by variance: the
#' top-variable-gene PCAs and the expression heatmaps (the 2,000 most variable
#' genes). For a before/after pair the subset must be the same on both sides,
#' so the batch-corrected call passes the uncorrected matrix as `reference`:
#' the genes are chosen there and those exact genes are plotted from `qc_mat`.
#' Without a reference the genes are chosen from `qc_mat` itself, as before.
#'
#' A chosen gene can be undrawable in `qc_mat`: a PCA needs two finite values
#' and some variance ([rna_pca_usable_rows()]), a row-scaled heatmap needs
#' variance. Such a gene is left out by the plotting method and is not
#' replaced by another gene. With a reference this is reported in one warning
#' that gives the numbers per kind of plot, so the before/after plots show the
#' same chosen genes except for these reported exclusions.
#'
#' @param qc_mat Matrix to plot (features x samples).
#' @param meta Sample metadata.
#' @param cfg The `config$modes$rna` list.
#' @param out_qc Directory for the plots.
#' @param stage Label used in heatmap titles.
#' @param suffix Appended to every file name before the extension (default
#'   none, the established names).
#' @param title_tag Text that marks the plots (e.g. "batch-corrected (limma)"),
#'   or NULL (default) to keep the established titles.
#' @param reference Matrix in which the variance-ranked gene subsets are
#'   chosen, or NULL (default) to choose them in `qc_mat`. It must hold the
#'   same genes and samples as `qc_mat`.
#' @return list(files, plots, excluded). `excluded` counts the reference-chosen
#'   genes that could not be drawn from `qc_mat`: `pca_top` (named by the
#'   number of top genes) and `heatmap`; both are empty/zero without a
#'   reference.
draw_rna_sample_structure_plots <- function(qc_mat, meta, cfg, out_qc, stage = "rna",
                                            suffix = "", title_tag = NULL,
                                            reference = NULL) {
    cfg <- with_rna_sample_col(cfg)
    plots <- list()
    files <- character(0)
    excluded <- list(pca_top = integer(0), heatmap = 0L)

    if (!is.null(reference)) {
        # The subsets are taken from qc_mat by gene ID. A gene or sample that
        # one matrix lacks would mean a different subset on each side, so
        # this stops rather than plot whatever is available.
        missing_genes <- setdiff(rownames(reference), rownames(qc_mat))
        extra_genes <- setdiff(rownames(qc_mat), rownames(reference))
        if (is.null(rownames(reference)) || is.null(rownames(qc_mat)) ||
            length(missing_genes) > 0 || length(extra_genes) > 0 ||
            !setequal(colnames(reference), colnames(qc_mat))) {
            stop("[rnaseq QC] The matrix to plot and its reference do not hold the same ",
                 "genes and samples (", length(missing_genes), " gene(s) only in the ",
                 "reference, ", length(extra_genes), " only in the plotted matrix), so the ",
                 "same gene subsets cannot be shown on both sides.", call. = FALSE)
        }
    }

    out_path <- function(base, ext = "png") {
        file.path(out_qc, sprintf("%s%s.%s", base, suffix, ext))
    }
    tagged <- function(title) {
        if (is.null(title_tag)) title else sprintf("%s — %s", title, title_tag)
    }
    # Untagged: exactly the call made before this helper existed.
    pca_scatter <- function(mat, plot_cfg, pcs, out_file) {
        if (is.null(title_tag)) {
            return(qc_pca_scatter(mat, meta, plot_cfg, pcs = pcs, out_file = out_file))
        }
        p <- qc_pca_scatter(mat, meta, plot_cfg, pcs = pcs) + ggplot2::ggtitle(title_tag)
        ggplot2::ggsave(out_file, plot = p, width = 6, height = 5)
        p
    }


    # --- Determine if adaptive plotting is enabled ---
    adaptive_enabled <- if (!is.null(cfg$qc) && !is.null(cfg$qc$adaptive_plots)) {
        isTRUE(cfg$qc$adaptive_plots)
    } else {
        TRUE  # Default: adaptive plotting ON
    }

    # --- Get thresholds (use defaults if not configured) ---
    thresh <- if (!is.null(cfg$qc)) cfg$qc$thresholds else NULL
    thresh <- thresh %||% list()
    min_samples_pca3d <- thresh$min_samples_for_pca3d %||% 4
    max_samples_heatmaps <- thresh$max_samples_for_heatmaps %||% 120
    max_samples_expr_heatmap <- thresh$max_samples_for_expr_heatmap %||% 60

    n_samples <- nrow(meta)

    n_samples <- nrow(meta)
    color_values <- rna_qc_color_values(cfg)
    primary_color <- color_values[1]

    # ---------- PCA plots (one per color value) ----------
    # PCA 1v2 (always generated for each color)
    for (i in seq_along(color_values)) {
        color_var <- color_values[i]

        # Create temporary config with this color
        cfg_temp <- cfg
        cfg_temp$effects$color <- color_var

        # Determine filename
        if (i == 1) {
            f_pca12 <- out_path("PCA_PC1.vs.PC2")
        } else {
            safe_name <- gsub("[^A-Za-z0-9_]", "_", color_var)
            f_pca12 <- out_path(sprintf("PCA_PC1.vs.PC2_by_%s", safe_name))
        }

        p12 <- pca_scatter(qc_mat, cfg_temp, pcs = c(1, 2), out_file = f_pca12)
        files <- c(files, f_pca12)

        # Store first plot for object extraction later
        if (i == 1) {
            plots$pca_1_2 <- p12
        } else {
            plots[[sprintf("pca_1_2_by_%s", color_var)]] <- p12
        }
    }

    # PCA 1v3 (always generated, all colors)
    for (i in seq_along(color_values)) {
        color_var <- color_values[i]
        cfg_temp <- cfg
        cfg_temp$effects$color <- color_var

        if (i == 1) {
            f_pca13 <- out_path("PCA_PC1.vs.PC3")
        } else {
            safe_name <- gsub("[^A-Za-z0-9_]", "_", color_var)
            f_pca13 <- out_path(sprintf("PCA_PC1.vs.PC3_by_%s", safe_name))
        }

        p13 <- pca_scatter(qc_mat, cfg_temp, pcs = c(1, 3), out_file = f_pca13)
        files <- c(files, f_pca13)

        if (i == 1) {
            plots$pca_1_3 <- p13
        } else {
            plots[[sprintf("pca_1_3_by_%s", color_var)]] <- p13
        }
    }

    # PCA 3D (conditional: requires minimum sample count, primary color only)
    should_generate_pca3d <- !isTRUE(adaptive_enabled) || (n_samples >= min_samples_pca3d)
    if (should_generate_pca3d) {
        f_pca3d <- out_path("PCA_3D", ext = "html")
        cfg_temp <- cfg
        cfg_temp$effects$color <- primary_color
        p_3d <- qc_pca_3d(qc_mat, meta, cfg_temp, out_file = f_pca3d,
                          title = if (!is.null(title_tag)) tagged("3D PCA"))
        files <- c(files, f_pca3d)
        if (!is.null(p_3d)) plots$pca_3d <- p_3d
    } else if (isTRUE(adaptive_enabled)) {
        message(sprintf("Skipping 3D PCA (%d samples < %d threshold)",
                        n_samples, min_samples_pca3d))
    }

    # ---------- PCA with top variable genes (for report dropdown) ----------
    n_top_values <- c(500, 1000, 2000, 5000)
    cfg_temp <- cfg
    cfg_temp$effects$color <- primary_color
    rank_mat <- if (is.null(reference)) qc_mat else reference
    gene_vars <- apply(rank_mat, 1, var, na.rm = TRUE)
    ranked <- order(gene_vars, decreasing = TRUE)

    for (n_top in n_top_values) {
        f_pca_top <- out_path(sprintf("PCA_top%d", n_top))
        p_top <- NULL
        if (n_top <= length(ranked)) {
            # With a reference, the genes ranked there, taken by ID.
            top_rows <- if (is.null(reference)) {
                ranked[seq_len(n_top)]
            } else {
                rownames(reference)[ranked[seq_len(n_top)]]
            }
            if (!is.null(reference)) {
                excluded$pca_top[[as.character(n_top)]] <-
                    sum(!rna_pca_usable_rows(qc_mat[top_rows, , drop = FALSE]))
            }
            p_top <- tryCatch(
                pca_scatter(qc_mat[top_rows, , drop = FALSE], cfg_temp,
                            pcs = c(1, 2), out_file = f_pca_top),
                error = function(e) {
                    warning(sprintf("[rnaseq QC] PCA with top %d variable genes was not generated: %s",
                                    n_top, conditionMessage(e)), call. = FALSE)
                    NULL
                }
            )
        }
        if (is.null(p_top)) {
            # A plot left by an earlier run would otherwise be shown as this run's.
            if (file.exists(f_pca_top)) file.remove(f_pca_top)
        } else {
            files <- c(files, f_pca_top)
            plots[[sprintf("pca_top%d", n_top)]] <- p_top
            message(sprintf("  Generated PCA with top %d variable genes", n_top))
        }
    }

    # --- Heatmap annotation columns and visualization settings ---
    hm_settings <- rna_qc_heatmap_settings(cfg)
    annot_cols <- hm_settings$annot_cols
    show_labels <- hm_settings$show_labels
    cluster_samples <- hm_settings$cluster_samples
    adjust_scale <- hm_settings$adjust_scale

    # ---------- Sample distance heatmap (conditional: skip for large datasets) ----------
    should_generate_dist_heatmap <- !isTRUE(adaptive_enabled) || (n_samples <= max_samples_heatmaps)
    if (should_generate_dist_heatmap) {
        f_dist <- out_path("sample_distance_heatmap")
        ph_dist <- build_rna_dist_heatmap(qc_mat, meta, cfg, title_tag = title_tag,
                                          out_file = f_dist)
        files <- c(files, f_dist)
        plots$dist_heatmap <- ph_dist
    } else if (isTRUE(adaptive_enabled)) {
        message(sprintf("Skipping distance heatmap (%d samples > %d threshold)",
                        n_samples, max_samples_heatmaps))
    }

    # ---------- Correlation heatmap (conditional: skip for large datasets) ----------
    should_generate_corr_heatmap <- !isTRUE(adaptive_enabled) || (n_samples <= max_samples_heatmaps)
    if (should_generate_corr_heatmap) {
        f_cor <- out_path("sample_correlation_heatmap")
        # Use primary color for heatmap
        cfg_temp <- cfg
        cfg_temp$effects$color <- primary_color
        p_cor <- qc_sample_correlation_heatmap(
            qc_mat, meta, cfg_temp,
            annot_cols = annot_cols,
            out_file = f_cor,
            show_labels = show_labels,
            cluster_samples = cluster_samples,
            adjust_scale = adjust_scale,
            title = if (!is.null(title_tag)) tagged("Sample correlation heatmap")
        )
        files <- c(files, f_cor)
        plots$correlation <- p_cor
    } else if (isTRUE(adaptive_enabled)) {
        message(sprintf("Skipping correlation heatmap (%d samples > %d threshold)",
                        n_samples, max_samples_heatmaps))
    }

    # ---------- Expression heatmaps (conditional: skip for large datasets) ----------
    should_generate_expr_heatmap <- !isTRUE(adaptive_enabled) || (n_samples <= max_samples_expr_heatmap)
    if (should_generate_expr_heatmap) {
        # Prepare annotations
        if (!is.null(annot_cols)) {
            # Use configured annotation columns
            annot <- meta[, annot_cols, drop = FALSE]
            rownames(annot) <- meta[[cfg$effects$samples]]
        } else {
            # Fallback to primary color
            annot <- data.frame(
                Condition = meta[[primary_color]],
                row.names = meta[[cfg$effects$samples]]
            )
        }

        # With a reference, the rows the uncorrected heatmaps show.
        hm_mat <- if (is.null(reference)) {
            qc_mat
        } else {
            qc_mat[rna_heatmap_rows(reference, max_rows = 2000), , drop = FALSE]
        }
        if (!is.null(reference)) {
            hm_vars <- apply(hm_mat, 1, stats::var, na.rm = TRUE)
            excluded$heatmap <- sum(is.na(hm_vars) | hm_vars == 0)
        }

        # Heatmap with column clustering
        f_hm <- out_path("samples_rna_heatmap")
        # Use primary color for heatmap
        cfg_temp <- cfg
        cfg_temp$effects$color <- primary_color
        hm_clusters <- wrap_qc_heatmap(hm_mat, meta, cfg_temp, stage = stage, out_file = f_hm,
                                       annot_cols = annot_cols,
                                       title = if (!is.null(title_tag)) {
                                           tagged("QC: Sample RNA Expression")
                                       })
        files <- c(files, f_hm)
        plots$heatmap_clusters <- hm_clusters

        # Heatmap without column clustering
        f_hm_nocol <- out_path("samples_rna_heatmap_wo_col")
        p_hm_nocol <- plot_heatmap_core(
            expr_mat = hm_mat,
            annotation_col = annot,
            title = tagged("QC: Sample RNA Expression"),
            max_rows = 2000,
            cluster_rows = TRUE,
            cluster_cols = FALSE
        )
        save_heatmap_to_file(p_hm_nocol, f_hm_nocol)
        files <- c(files, f_hm_nocol)
        plots$heatmap_nocol <- p_hm_nocol

        # Fully unclustered heatmap (rows + cols both in original order)
        f_hm_uncl <- out_path("samples_rna_heatmap_unclustered")
        p_hm_uncl <- plot_heatmap_core(
            expr_mat = hm_mat,
            annotation_col = annot,
            title = tagged("QC: Sample RNA Expression"),
            max_rows = 2000,
            cluster_rows = FALSE,
            cluster_cols = FALSE
        )
        save_heatmap_to_file(p_hm_uncl, f_hm_uncl)
        files <- c(files, f_hm_uncl)
        plots$heatmap_unclustered <- p_hm_uncl
    } else if (isTRUE(adaptive_enabled)) {
        message(sprintf("Skipping expression heatmap (%d samples > %d threshold)",
                        n_samples, max_samples_expr_heatmap))
    }

    # One report for all plots of this call: the three heatmaps share their
    # rows and the top-N gene sets are nested, so per-plot warnings would
    # repeat the same genes.
    parts <- c(
        if (any(excluded$pca_top > 0)) {
            hit <- excluded$pca_top[excluded$pca_top > 0]
            sprintf("top-variable-gene PCAs: %s (fewer than two finite values or no variance)",
                    paste(sprintf("%d of the top %s", hit, names(hit)), collapse = ", "))
        },
        if (excluded$heatmap > 0) {
            sprintf("expression heatmaps: %d of %d (no variance, so the row cannot be scaled)",
                    excluded$heatmap, nrow(hm_mat))
        }
    )
    if (length(parts) > 0) {
        warning(sprintf(paste0(
            "[rnaseq QC] %s: genes chosen in the uncorrected matrix that cannot be drawn ",
            "from the plotted matrix were left out and not replaced by other genes. %s."),
            title_tag %||% "Plots with a reference", paste(parts, collapse = "; ")),
            call. = FALSE)
    }

    list(files = unique(files), plots = plots, excluded = excluded)
}

#' Heatmap settings of the RNA QC plots
#'
#' The one reading of `effects$heatmap_annotations` and `qc$heatmap_viz` for
#' the sample-structure heatmaps ([draw_rna_sample_structure_plots()],
#' [build_rna_dist_heatmap()]).
#'
#' @param cfg The `config$modes$rna` list.
#' @return A list with `annot_cols` (character, or NULL for the default
#'   single-column annotation), `show_labels`, `cluster_samples` and
#'   `adjust_scale` (logical).
#' @examples
#' rna_qc_heatmap_settings(list(qc = list(heatmap_viz = list(cluster_samples = FALSE))))
rna_qc_heatmap_settings <- function(cfg) {
    hm_viz <- cfg$qc$heatmap_viz %||% list()
    list(
        annot_cols      = cfg$effects$heatmap_annotations %||% NULL,
        show_labels     = hm_viz$show_sample_labels %||% TRUE,
        cluster_samples = hm_viz$cluster_samples %||% TRUE,
        adjust_scale    = hm_viz$adjust_correlation_scale %||% TRUE
    )
}

#' Sample distance heatmap of one RNA QC matrix
#'
#' Coloured by the primary colour column, with the configured annotations and
#' display settings ([rna_qc_heatmap_settings()]). Used by
#' [draw_rna_sample_structure_plots()], which writes it, and by
#' [mod_rnaseq_batch_qc_payload()], which keeps the object for the Shiny
#' payload. Whether the heatmap is drawn at all (the sample-count limit) is
#' decided by the caller.
#'
#' @param qc_mat QC matrix (features x samples).
#' @param meta Sample metadata.
#' @param cfg The `config$modes$rna` list.
#' @param title_tag Text that marks the plot (e.g. "batch-corrected (limma)"),
#'   or NULL (default) for the established title.
#' @param out_file PNG path, or NULL (default) to build without writing.
#' @return A pheatmap object.
build_rna_dist_heatmap <- function(qc_mat, meta, cfg, title_tag = NULL, out_file = NULL) {
    cfg <- with_rna_sample_col(cfg)
    settings <- rna_qc_heatmap_settings(cfg)
    cfg_temp <- cfg
    cfg_temp$effects$color <- rna_qc_color_values(cfg)[1]
    qc_sample_distance_heatmap(
        qc_mat, meta, cfg_temp,
        annot_cols = settings$annot_cols,
        out_file = out_file,
        show_labels = settings$show_labels,
        cluster_samples = settings$cluster_samples,
        title = if (!is.null(title_tag)) sprintf("Sample distance heatmap — %s", title_tag)
    )
}

#' Rows a PCA can use
#'
#' The rule of `compute_pca_scores()`: at least two finite values and some
#' variance among them.
#'
#' @param mat Numeric matrix (features x samples).
#' @return Logical vector, one per row.
#' @examples
#' rna_pca_usable_rows(rbind(c(1, 2, 3), c(5, 5, 5), c(1, NA, Inf)))  # TRUE FALSE FALSE
rna_pca_usable_rows <- function(mat) {
    unname(apply(as.matrix(mat), 1, function(x) {
        v <- x[is.finite(x)]
        length(v) >= 2 && stats::var(v) > 0
    }))
}

#' Rows that the QC expression heatmaps show for a matrix
#'
#' The rule `plot_heatmap_core()` applies with `max_rows`: rows without
#' variance are dropped, and when more than `max_rows` remain the most
#' variable ones are kept, in their input order. Used to choose the rows in
#' the uncorrected matrix and show the same ones for the batch-corrected
#' matrix ([draw_rna_sample_structure_plots()]).
#'
#' @param mat Numeric matrix (features x samples) with row names.
#' @param max_rows Largest number of rows to keep.
#' @return Character vector of row names, in the row order of `mat`.
#' @examples
#' m <- rbind(a = c(1, 2, 3), b = c(5, 5, 5), c = c(1, 5, 9), d = c(1, 1, 2))
#' rna_heatmap_rows(m, max_rows = 2)  # "a" "c"
rna_heatmap_rows <- function(mat, max_rows = 2000) {
    mat <- as.matrix(mat)
    row_vars <- apply(mat, 1, stats::var, na.rm = TRUE)
    keep <- which(!is.na(row_vars) & row_vars > 0)
    if (length(keep) > max_rows) {
        top <- order(row_vars[keep], decreasing = TRUE, na.last = TRUE)[seq_len(max_rows)]
        keep <- keep[sort(top)]
    }
    rownames(mat)[keep]
}

#' Validate effects configuration for color/shape conflicts
#'
#' Ensures that:
#' 1. Both color and shape cannot be arrays/lists
#' 2. Color and shape cannot overlap (same column in both)
#'
#' @param effects The effects configuration list
validate_effects_config <- function(effects) {
    if (is.null(effects)) return(invisible(NULL))

    color <- effects$color
    shape <- effects$shape

    # Check if both are arrays/lists (more defensive)
    n_color <- if (!is.null(color)) length(color) else 0
    n_shape <- if (!is.null(shape)) length(shape) else 0

    color_is_multi <- n_color > 1
    shape_is_multi <- n_shape > 1

    # Use explicit TRUE checks to ensure scalar logicals
    if (isTRUE(color_is_multi) && isTRUE(shape_is_multi)) {
        stop(
            "Invalid effects configuration: Both 'color' and 'shape' cannot be arrays/lists.\n",
            "Please specify only one as an array for multiple plots.\n",
            "Current config:\n",
            "  color: ", paste(color, collapse = ", "), "\n",
            "  shape: ", paste(shape, collapse = ", ")
        )
    }

    # Check for overlap
    if (!is.null(color) && !is.null(shape)) {
        color_values <- if (is.list(color)) unlist(color) else as.character(color)
        shape_values <- if (is.list(shape)) unlist(shape) else as.character(shape)

        overlap <- intersect(color_values, shape_values)
        n_overlap <- length(overlap)
        if (n_overlap > 0) {
            stop(
                "Invalid effects configuration: 'color' and 'shape' cannot overlap.\n",
                "The following column(s) appear in both: ", paste(overlap, collapse = ", "), "\n",
                "Current config:\n",
                "  color: ", paste(color_values, collapse = ", "), "\n",
                "  shape: ", paste(shape_values, collapse = ", ")
            )
        }
    }

    invisible(NULL)
}
