# R/domain/metabolomics/04_feature_selection.R
#
# Feature selection for metabolomics:
#   1. Random forest importance (ranger / randomForest)
#   2. PLS-DA + VIP scores (mixOmics)
#
# Operates on the standard pre-processing contract (expr_work, meta).
# Reuses: assert_numeric_matrix, %||%


# ==== HELPERS ================================================================

# Truncate long labels for plot axes so a single huge IUPAC name does not
# stretch the whole panel. Used by plot_rf_importance and plot_plsda_vip.
.trunc_label <- function(x, max_len = 40) {
    x <- as.character(x)
    long <- !is.na(x) & nchar(x) > max_len
    x[long] <- paste0(substr(x[long], 1, max_len - 1), "\u2026")
    x
}


#' Build a contrast-restricted copy of the pre contract for feature selection
#'
#' Restricts samples to a single contrast's two groups and (optionally)
#' features to a configured identification-level subset, so run_metabolomics_rf()
#' / run_metabolomics_plsda() can be re-run per contrast instead of once
#' across every group. A shallow copy — only expr_work/expr_log/expr_filt/
#' meta/row_data are subset; every other pre field is passed through as-is.
#'
#' @param pre           List from preprocess_metabolomics() (pre contract).
#' @param config        Full pipeline config.
#' @param numerator     Character: one group level to keep.
#' @param denominator   Character: the other group level to keep.
#' @param feature_ids   Optional character vector of feature_ids to restrict
#'                       to (e.g. via filter_by_level()). NULL = all features.
#' @param mode          config$modes block to read ("metabolomics" / "lipidomics").
#' @return A pre-contract list restricted to the two groups (and features).
subset_pre_for_contrast <- function(pre, config, numerator, denominator, feature_ids = NULL,
                                    mode = "metabolomics") {
    # `mode` selects the config block (lipidomics reuses this helper, 2026-09-25)
    cfg <- config$modes[[mode]]
    condition_col <- cfg$de$condition_column %||% cfg$effects$color %||% "sample_type"
    sample_col    <- cfg$effects$samples %||% "sample_id"

    meta <- pre$meta
    keep_samples <- as.character(meta[[sample_col]][meta[[condition_col]] %in% c(numerator, denominator)])

    subset_mat <- function(m) {
        if (is.null(m)) return(NULL)
        cols <- intersect(colnames(m), keep_samples)
        rows <- if (is.null(feature_ids)) rownames(m) else intersect(rownames(m), feature_ids)
        m[rows, cols, drop = FALSE]
    }

    out <- pre
    out$expr_work <- subset_mat(pre$expr_work)
    out$expr_log  <- subset_mat(pre$expr_log)
    out$expr_filt <- subset_mat(pre$expr_filt)
    out$expr_norm_lin <- subset_mat(pre$expr_norm_lin)   # lipidomics (NULL-safe)
    out$meta      <- meta[meta[[sample_col]] %in% keep_samples, , drop = FALSE]
    if (!is.null(pre$row_data)) {
        rd_rows <- if (is.null(feature_ids)) rownames(out$expr_work) else
            intersect(pre$row_data$feature_id, feature_ids)
        out$row_data <- pre$row_data[pre$row_data$feature_id %in% rd_rows, , drop = FALSE]
    }
    out
}


#' Build a feature-restricted copy of the pre contract (no sample subsetting)
#'
#' Used by the single-fit feature-selection path (0 or 1 contrast configured)
#' to apply an identification-level restriction (e.g. levels 1 & 2 only)
#' without touching which samples/groups are included — unlike
#' subset_pre_for_contrast(), which restricts both.
#'
#' @param pre         List from preprocess_metabolomics() (pre contract).
#' @param feature_ids Character vector of feature_ids to keep, or NULL (no-op).
#' @return A pre-contract list restricted to those features.
subset_pre_by_features <- function(pre, feature_ids) {
    if (is.null(feature_ids)) return(pre)

    subset_rows <- function(m) {
        if (is.null(m)) return(NULL)
        m[intersect(rownames(m), feature_ids), , drop = FALSE]
    }

    out <- pre
    out$expr_work <- subset_rows(pre$expr_work)
    out$expr_log  <- subset_rows(pre$expr_log)
    out$expr_filt <- subset_rows(pre$expr_filt)
    if (!is.null(pre$row_data)) {
        out$row_data <- pre$row_data[pre$row_data$feature_id %in% feature_ids, , drop = FALSE]
    }
    out
}


# ==== RANDOM FOREST ==========================================================

# ---- public entry point -----------------------------------------------------

#' Run random forest feature importance
#'
#' @param pre    List from preprocess_metabolomics() (pre contract).
#' @param config Full pipeline config.
#' @return list(importance_df, model, method) or NULL if disabled/unavailable.
run_metabolomics_rf <- function(pre, config) {
    cfg <- config$modes$metabolomics
    rf_cfg <- cfg$rf %||% list()

    if (!isTRUE(rf_cfg$run_rf)) {
        message("metabolomics RF: disabled in config — skipping")
        return(NULL)
    }

    condition_col <- rf_cfg$condition_column %||%
                     cfg$de$condition_column %||%
                     cfg$effects$color %||% "sample_type"
    sample_col <- cfg$effects$samples %||% "sample_id"

    mat  <- pre$expr_work
    meta <- pre$meta
    assert_numeric_matrix(mat, "metab_expr_work")

    # Exclude QC/blank samples before RF
    meta <- meta[match(colnames(mat), meta[[sample_col]]), , drop = FALSE]
    bio  <- filter_to_biological(mat, meta, condition_col, sample_col,
                                 label = "metabolomics RF")
    mat  <- bio$mat
    meta <- bio$meta

    condition <- factor(meta[[condition_col]])

    # Prepare X: samples (rows) x features (cols)
    X <- t(mat)

    # Impute NAs with column medians
    for (j in seq_len(ncol(X))) {
        nas <- is.na(X[, j])
        if (any(nas)) X[nas, j] <- stats::median(X[!nas, j], na.rm = TRUE)
    }

    n_trees    <- rf_cfg$n_trees    %||% 500
    importance <- rf_cfg$importance  %||% "permutation"
    seed       <- rf_cfg$seed       %||% 1234

    # Try ranger first, then randomForest
    use_ranger <- requireNamespace("ranger", quietly = TRUE)

    if (use_ranger) {
        message("metabolomics RF: using ranger (", n_trees, " trees, ",
                importance, " importance)")
        set.seed(seed)
        rf_fit <- ranger::ranger(
            x = X, y = condition,
            num.trees = n_trees, importance = importance, seed = seed
        )
        imp <- ranger::importance(rf_fit)
        backend <- "ranger"
    } else if (requireNamespace("randomForest", quietly = TRUE)) {
        message("metabolomics RF: ranger unavailable, using randomForest")
        set.seed(seed)
        # randomForest needs safe column names
        orig_names <- colnames(X)
        safe_names <- paste0("F", seq_len(ncol(X)))
        colnames(X) <- safe_names
        name_map <- stats::setNames(orig_names, safe_names)

        rf_fit <- randomForest::randomForest(
            x = X, y = condition, ntree = n_trees, importance = TRUE
        )
        imp <- randomForest::importance(rf_fit)[, "MeanDecreaseAccuracy"]
        names(imp) <- name_map[names(imp)]
        backend <- "randomForest"
    } else {
        message("metabolomics RF: no RF package available — skipping")
        return(NULL)
    }

    # Build importance table
    imp_df <- data.frame(
        feature_id = names(imp),
        importance = unname(imp),
        stringsAsFactors = FALSE
    )
    imp_df <- imp_df[order(imp_df$importance, decreasing = TRUE), ]
    rownames(imp_df) <- NULL

    # Annotate with compound names when available
    if (!is.null(pre$row_data) && "Name" %in% colnames(pre$row_data)) {
        name_map <- stats::setNames(
            as.character(pre$row_data$Name),
            as.character(pre$row_data$feature_id)
        )
        imp_df$Name <- name_map[imp_df$feature_id]
    }

    message("metabolomics RF complete: ", nrow(imp_df), " features scored")

    list(
        importance_df = imp_df,
        model         = rf_fit,
        method        = backend
    )
}


# ---- RF plot helper ---------------------------------------------------------

#' Random forest importance bar plot
#'
#' @param imp_df data.frame with feature_id and importance columns.
#' @param top_n  Number of top features to display.
#' @return ggplot object.
plot_rf_importance <- function(imp_df, top_n = 20) {
    top_df <- utils::head(imp_df, top_n)
    # Use compound Name when available; fall back to feature_id
    if ("Name" %in% names(top_df)) {
        labels <- ifelse(
            !is.na(top_df$Name) & nzchar(as.character(top_df$Name)) &
                top_df$Name != top_df$feature_id,
            as.character(top_df$Name),
            top_df$feature_id
        )
    } else {
        labels <- top_df$feature_id
    }
    top_df$display_label <- .trunc_label(labels, 40)
    top_df$display_label <- factor(top_df$display_label,
                                    levels = rev(top_df$display_label))

    ggplot2::ggplot(top_df, ggplot2::aes(x = display_label, y = importance)) +
        ggplot2::geom_col(fill = "steelblue") +
        ggplot2::coord_flip() +
        ggplot2::labs(
            title = paste0("Random Forest \u2014 Top ", nrow(top_df), " Features"),
            x = NULL, y = "Importance"
        ) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold", size = 13)
        )
}


# ==== PLS-DA ==================================================================

# ---- public entry point -----------------------------------------------------

#' Run PLS-DA analysis with VIP scores
#'
#' @param pre    List from preprocess_metabolomics() (pre contract).
#' @param config Full pipeline config.
#' @return list(model, vip_scores, explained_variance, vip_df) or NULL.
run_metabolomics_plsda <- function(pre, config) {
    cfg <- config$modes$metabolomics
    plsda_cfg <- cfg$plsda %||% list()

    if (!isTRUE(plsda_cfg$run_plsda)) {
        message("metabolomics PLS-DA: disabled in config — skipping")
        return(NULL)
    }

    if (!requireNamespace("mixOmics", quietly = TRUE)) {
        message("metabolomics PLS-DA: mixOmics not available — skipping")
        return(NULL)
    }

    condition_col <- plsda_cfg$condition_column %||%
                     cfg$de$condition_column %||%
                     cfg$effects$color %||% "sample_type"
    sample_col <- cfg$effects$samples %||% "sample_id"

    mat  <- pre$expr_work
    meta <- pre$meta
    assert_numeric_matrix(mat, "metab_expr_work")

    # Exclude QC/blank samples before PLS-DA
    meta <- meta[match(colnames(mat), meta[[sample_col]]), , drop = FALSE]
    bio  <- filter_to_biological(mat, meta, condition_col, sample_col,
                                 label = "metabolomics PLS-DA")
    mat  <- bio$mat
    meta <- bio$meta

    condition <- factor(meta[[condition_col]])

    # Prepare X: samples (rows) x features (cols)
    X <- t(mat)

    # Impute NAs with column medians
    for (j in seq_len(ncol(X))) {
        nas <- is.na(X[, j])
        if (any(nas)) X[nas, j] <- stats::median(X[!nas, j], na.rm = TRUE)
    }

    # Remove zero-variance features
    col_vars <- apply(X, 2, stats::var, na.rm = TRUE)
    keep <- col_vars > 0
    if (sum(keep) < ncol(X)) {
        message("metabolomics PLS-DA: removed ", sum(!keep),
                " zero-variance features")
        X <- X[, keep, drop = FALSE]
    }

    # Feature scaling for PLS-DA (config normalization$scaling), applied to X's
    # columns (features) so it matches the QC PCA scaling while DE stays on
    # unscaled log2. scale_metab operates on features-in-rows, so transpose in
    # and out. mixOmics' own scaling is disabled below to avoid double-scaling.
    # Note: with scaling = "none", PLS-DA is centered-only (no forced autoscale).
    scaling_method <- tolower(cfg$normalization$scaling %||% "none")
    if (scaling_method != "none") {
        X <- t(scale_metab(t(X), method = scaling_method))
        message("metabolomics PLS-DA: applied '", scaling_method, "' feature scaling")
    }

    # Fit PLS-DA
    ncomp <- min(2, ncol(X), nrow(X) - 1)
    message("metabolomics PLS-DA: fitting ", nrow(X), " samples x ",
            ncol(X), " features, ncomp=", ncomp)

    plsda_model <- mixOmics::plsda(X, condition, ncomp = ncomp, scale = FALSE)
    expl_var    <- plsda_model$prop_expl_var$X
    vip_scores  <- mixOmics::vip(plsda_model)

    # Build VIP table
    vip_df <- data.frame(
        feature_id = rownames(vip_scores),
        VIP_comp1  = vip_scores[, 1],
        stringsAsFactors = FALSE
    )
    if (ncol(vip_scores) >= 2) vip_df$VIP_comp2 <- vip_scores[, 2]

    # Annotate with molecule names from row_data; put Name first for readability
    if (!is.null(pre$row_data) && "Name" %in% colnames(pre$row_data)) {
        name_map <- stats::setNames(
            as.character(pre$row_data$Name),
            as.character(pre$row_data$feature_id)
        )
        vip_df$Name <- name_map[vip_df$feature_id]
        vip_df <- vip_df[, c("feature_id", "Name",
                              setdiff(names(vip_df), c("feature_id", "Name")))]
    }

    vip_df <- vip_df[order(vip_df$VIP_comp1, decreasing = TRUE), ]
    rownames(vip_df) <- NULL

    message("metabolomics PLS-DA complete: variance explained = ",
            paste(round(expl_var * 100, 1), "%", collapse = ", "))

    list(
        model              = plsda_model,
        vip_scores         = vip_scores,
        explained_variance = expl_var,
        vip_df             = vip_df,
        X                  = X,
        condition          = condition
    )
}


# ---- PLS-DA plot helpers ----------------------------------------------------

#' PLS-DA scores plot
#'
#' @param plsda_res Result from run_metabolomics_plsda().
#' @param colors    Optional character vector of colors.
#' @return ggplot object.
plot_plsda_scores <- function(plsda_res, colors = NULL) {
    model     <- plsda_res$model
    condition <- plsda_res$condition
    expl_var  <- plsda_res$explained_variance

    scores  <- model$variates$X
    pct_var <- round(expl_var * 100, 1)

    df <- data.frame(
        Comp1     = scores[, 1],
        Comp2     = scores[, 2],
        condition = condition,
        stringsAsFactors = FALSE
    )

    # by group NAME, so a 2-group (per-contrast) fit keeps each group's colour (2026-11-14)
    colors <- resolve_group_colors(levels(condition), colors)

    p <- ggplot2::ggplot(df, ggplot2::aes(x = Comp1, y = Comp2,
                                           color = condition)) +
        ggplot2::geom_point(size = 3.5, alpha = 0.85) +
        ggplot2::scale_color_manual(values = colors)

    # 95% confidence ellipses (need >= 3 per group)
    grp_counts <- table(condition)
    if (all(grp_counts >= 3)) {
        p <- p + ggplot2::stat_ellipse(type = "norm", level = 0.95,
                                        linewidth = 0.8, show.legend = FALSE)
    }

    p +
        ggplot2::labs(
            title = "PLS-DA Scores Plot",
            x = paste0("Component 1 (", pct_var[1], "%)"),
            y = paste0("Component 2 (", pct_var[2], "%)"),
            color = ""
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(
            plot.title     = ggplot2::element_text(hjust = 0.5, face = "bold",
                                                    size = 14),
            axis.title     = ggplot2::element_text(size = 12),
            legend.text    = ggplot2::element_text(size = 11),
            legend.position = "bottom"
        )
}


#' PLS-DA VIP scores lollipop plot with group heatmap sidebar
#'
#' Produces a MetaboAnalyst-style VIP plot: a lollipop/dot plot on the left
#' showing VIP scores, and a heatmap strip on the right showing z-scored
#' group means (blue = low, white = mid, red = high) for each feature.
#' Falls back to the VIP-only plot when patchwork is not installed.
#'
#' @param plsda_res Result from run_metabolomics_plsda().
#' @param top_n     Number of top features to display.
#' @param colors    Optional character vector of colors.
#' @return ggplot (or patchwork) object.
plot_plsda_vip <- function(plsda_res, top_n = 15, colors = NULL) {
    vip_scores <- plsda_res$vip_scores
    X          <- plsda_res$X
    condition  <- plsda_res$condition
    row_data   <- plsda_res$vip_df

    # Top features by comp1 VIP
    vip_vec    <- vip_scores[, 1]
    vip_sorted <- sort(vip_vec, decreasing = TRUE)
    top_feats  <- names(vip_sorted)[seq_len(min(top_n, length(vip_sorted)))]

    # Determine which group has highest mean
    groups <- levels(condition)
    high_group <- vapply(top_feats, function(feat) {
        means <- tapply(X[, feat], condition, mean, na.rm = TRUE)
        groups[which.max(means)]
    }, character(1))

    # Display names from vip_df if Name column exists
    display_names <- top_feats
    if ("Name" %in% colnames(row_data)) {
        name_map <- stats::setNames(row_data$Name, row_data$feature_id)
        display_names <- ifelse(
            is.na(name_map[top_feats]) | name_map[top_feats] == "",
            top_feats, name_map[top_feats]
        )
    }

    # De-duplicate display names (append feature_id suffix when names collide)
    if (anyDuplicated(display_names)) {
        dup_mask <- duplicated(display_names) | duplicated(display_names, fromLast = TRUE)
        display_names[dup_mask] <- paste0(display_names[dup_mask], " (", top_feats[dup_mask], ")")
    }

    # Truncate long compound names so the y-axis doesn't get stretched
    display_names <- .trunc_label(display_names, 40)

    # Shared factor levels — reversed so highest VIP is at the top
    feat_levels <- rev(display_names)

    df <- data.frame(
        feature = factor(display_names, levels = feat_levels),
        VIP     = vip_sorted[top_feats],
        high_in = high_group,
        stringsAsFactors = FALSE
    )

    n_groups <- length(groups)
    group_colors <- resolve_group_colors(groups, colors)   # by group name (2026-11-14)

    # ---- Left panel: VIP lollipop -------------------------------------------
    p_vip <- ggplot2::ggplot(df, ggplot2::aes(x = VIP, y = feature,
                                               color = high_in)) +
        ggplot2::geom_segment(
            ggplot2::aes(x = 0, xend = VIP, y = feature, yend = feature),
            color = "grey70", linewidth = 0.5
        ) +
        ggplot2::geom_point(size = 4) +
        ggplot2::scale_color_manual(
            values = group_colors,
            labels = paste("High in", names(group_colors))
        ) +
        ggplot2::geom_vline(xintercept = 1, linetype = "dashed",
                             color = "grey40", linewidth = 0.4) +
        ggplot2::labs(
            title = paste0("PLS-DA VIP Scores \u2014 Top ", nrow(df), " Features"),
            x = "VIP Score", y = NULL, color = ""
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(
            plot.title     = ggplot2::element_text(hjust = 0.5, face = "bold",
                                                    size = 14),
            axis.title     = ggplot2::element_text(size = 12),
            axis.text.y    = ggplot2::element_text(size = 9),
            legend.text    = ggplot2::element_text(size = 11),
            legend.position = "bottom"
        )

    # ---- Right panel: group-mean heatmap sidebar ----------------------------
    if (!requireNamespace("patchwork", quietly = TRUE)) {
        return(p_vip)
    }

    # Compute z-scored group means for each top feature
    heat_list <- lapply(seq_along(top_feats), function(i) {
        feat <- top_feats[i]
        grp_means <- tapply(X[, feat], condition, mean, na.rm = TRUE)
        z <- if (stats::sd(grp_means) == 0) {
            rep(0, length(grp_means))
        } else {
            as.numeric(scale(grp_means))
        }
        data.frame(
            feature = display_names[i],
            group   = names(grp_means),
            mean_z  = z,
            stringsAsFactors = FALSE
        )
    })
    heat_df <- do.call(rbind, heat_list)
    heat_df$feature <- factor(heat_df$feature, levels = feat_levels)

    p_heat <- ggplot2::ggplot(heat_df, ggplot2::aes(x = group, y = feature,
                                                      fill = mean_z)) +
        ggplot2::geom_tile(color = "white", linewidth = 0.5) +
        ggplot2::scale_fill_gradient2(
            low = "#2166AC", mid = "white", high = "#B2182B",
            midpoint = 0, name = "Relative\nLevel"
        ) +
        ggplot2::labs(x = NULL, y = NULL) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            axis.text.y      = ggplot2::element_blank(),
            axis.ticks.y     = ggplot2::element_blank(),
            axis.text.x      = ggplot2::element_text(size = 9, angle = 45,
                                                      hjust = 1),
            panel.grid       = ggplot2::element_blank(),
            legend.position  = "bottom",
            legend.key.width = ggplot2::unit(0.6, "cm"),
            plot.margin      = ggplot2::margin(t = 5.5, r = 5.5, b = 5.5,
                                                l = 0)
        )

    # Combine with patchwork
    p_vip + p_heat + patchwork::plot_layout(widths = c(4, 1))
}
