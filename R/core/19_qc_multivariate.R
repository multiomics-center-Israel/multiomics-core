# R/core/19_qc_multivariate.R
#
# Multivariate QC helpers shared by metabolomics and lipidomics:
#   plot_pca_scree(), plot_pca_loading(), run_permanova_mat()
#
# plot_pca_scree / plot_pca_loading were lipidomics-only
# (R/domain/lipidomics/08_qc_enhancements.R); moved here 2026-09-25 so the
# metabolomics QC section gets the same PCA Scree / Loadings / PERMANOVA tabs.


#' PCA scree plot
#'
#' Bar plot of per-PC variance explained with cumulative variance line overlay.
#'
#' @param pca_result  A prcomp (or equivalent) PCA result object.
#' @param max_pcs     Maximum number of PCs to display (default 10).
#' @param title       Plot title.
#' @return ggplot object.
plot_pca_scree <- function(pca_result, max_pcs = 10,
                           title = "PCA Scree Plot") {
    importance <- summary(pca_result)$importance
    var_pct <- importance[2, ] * 100
    cum_pct <- importance[3, ] * 100

    n_show <- min(max_pcs, length(var_pct))
    df <- data.frame(
        PC         = factor(seq_len(n_show), levels = seq_len(n_show)),
        variance   = var_pct[seq_len(n_show)],
        cumulative = cum_pct[seq_len(n_show)]
    )

    ggplot2::ggplot(df, ggplot2::aes(x = PC, y = variance)) +
        ggplot2::geom_col(fill = "steelblue", width = 0.6, alpha = 0.85) +
        ggplot2::geom_line(
            ggplot2::aes(x = as.numeric(PC), y = cumulative),
            color = "firebrick", linewidth = 0.8, group = 1
        ) +
        ggplot2::geom_point(
            ggplot2::aes(x = as.numeric(PC), y = cumulative),
            color = "firebrick", size = 2
        ) +
        ggplot2::scale_y_continuous(
            name = "Variance Explained (%)",
            sec.axis = ggplot2::sec_axis(~ ., name = "Cumulative Variance (%)")
        ) +
        ggplot2::labs(title = title, x = "Principal Component") +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold", size = 13, hjust = 0.5)
        )
}


#' PCA loading plot (biplot-style arrows for the top-contributing features)
#'
#' @param pca_result  A prcomp result (needs $rotation).
#' @param pcs         Two PCs to plot.
#' @param top_n       Number of top-contributing features to label.
#' @param labels      Optional named character feature_id -> display name, used
#'                    for the text labels (feature ids otherwise).
#' @param title       Plot title (auto-generated if NULL).
#' @return ggplot object or NULL.
plot_pca_loading <- function(pca_result, pcs = c(1, 2), top_n = 20,
                             labels = NULL, title = NULL) {
    stopifnot(length(pcs) == 2)

    loadings <- pca_result$rotation
    if (is.null(loadings)) {
        warning("plot_pca_loading: no rotation matrix found in PCA result")
        return(NULL)
    }

    pc_labels <- paste0("PC", pcs)
    if (!all(pc_labels %in% colnames(loadings))) {
        warning("plot_pca_loading: requested PCs not found in rotation matrix")
        return(NULL)
    }

    var_expl <- summary(pca_result)$importance[2, pcs] * 100

    df <- data.frame(
        feature = rownames(loadings),
        x       = loadings[, pc_labels[1]],
        y       = loadings[, pc_labels[2]],
        stringsAsFactors = FALSE
    )
    df$abs_load <- sqrt(df$x^2 + df$y^2)
    if (!is.null(labels)) {
        nm <- labels[df$feature]
        df$feature <- ifelse(!is.na(nm) & nzchar(nm), nm, df$feature)
    }

    top_n <- min(top_n, nrow(df))
    top_idx <- order(df$abs_load, decreasing = TRUE)[seq_len(top_n)]
    df$label <- ""
    df$label[top_idx] <- df$feature[top_idx]
    df$is_top <- FALSE
    df$is_top[top_idx] <- TRUE

    title <- title %||% paste0("PCA Loadings: ", pc_labels[1], " vs ", pc_labels[2])

    ggplot2::ggplot(df, ggplot2::aes(x = x, y = y)) +
        ggplot2::geom_point(
            ggplot2::aes(color = is_top),
            size = 1.5, alpha = 0.6
        ) +
        ggplot2::scale_color_manual(values = c("FALSE" = "grey60", "TRUE" = "firebrick"),
                                    guide = "none") +
        ggplot2::geom_segment(
            data = df[df$is_top, ],
            ggplot2::aes(xend = 0, yend = 0),
            arrow = grid::arrow(length = grid::unit(0.15, "cm")),
            color = "firebrick", alpha = 0.5
        ) +
        ggplot2::geom_text(
            ggplot2::aes(label = label),
            size = 2.8, hjust = -0.1, vjust = -0.3, check_overlap = TRUE
        ) +
        ggplot2::labs(
            title = title,
            x = sprintf("%s (%.1f%%)", pc_labels[1], var_expl[1]),
            y = sprintf("%s (%.1f%%)", pc_labels[2], var_expl[2])
        ) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold", size = 13, hjust = 0.5)
        )
}


#' PERMANOVA (+ dispersion check) on a features x samples matrix
#'
#' vegan::adonis2 on Euclidean distances between samples: tests whether the
#' overall profile differs between groups (omnibus -- it does not say WHICH
#' groups differ). Because a significant PERMANOVA can also come from unequal
#' within-group spread, vegan::betadisper + permutest is run as well; a
#' non-significant dispersion p supports reading PERMANOVA as a location
#' (centroid) difference.
#'
#' Callers pass the matrix the PCA was computed on (normalised, scaled as
#' configured) restricted to BIOLOGICAL samples -- QC pools would otherwise act
#' as an extra "group".
#'
#' @param mat       Numeric matrix (features x samples).
#' @param condition Group labels aligned to colnames(mat).
#' @param n_perm    Number of permutations (default 999).
#' @return list(F_statistic, R2, p_value, dispersion_p, n_samples, n_groups,
#'   full_result) or NULL (vegan missing, < 2 groups, or failure).
run_permanova_mat <- function(mat, condition, n_perm = 999) {
    if (!requireNamespace("vegan", quietly = TRUE)) {
        message("run_permanova: vegan not available -- skipping")
        return(NULL)
    }
    condition <- droplevels(factor(condition))
    if (nlevels(condition) < 2 || ncol(mat) < 3) return(NULL)

    X <- t(mat)
    # Impute NAs with column medians
    for (j in seq_len(ncol(X))) {
        nas <- is.na(X[, j])
        if (any(nas)) X[nas, j] <- stats::median(X[!nas, j], na.rm = TRUE)
    }
    X <- X[, colSums(is.na(X)) == 0, drop = FALSE]

    tryCatch({
        dist_mat <- stats::dist(X, method = "euclidean")
        perm_df  <- data.frame(condition = condition)
        result <- vegan::adonis2(dist_mat ~ condition, data = perm_df,
                                 permutations = n_perm)
        disp_p <- tryCatch({
            bd <- vegan::betadisper(dist_mat, condition)
            vegan::permutest(bd, permutations = n_perm)$tab[["Pr(>F)"]][1]
        }, error = function(e) NA_real_)
        list(
            F_statistic  = result$F[1],
            R2           = result$R2[1],
            p_value      = result$`Pr(>F)`[1],
            dispersion_p = disp_p,
            n_samples    = ncol(mat),
            n_groups     = nlevels(condition),
            full_result  = result
        )
    }, error = function(e) {
        warning("run_permanova failed: ", conditionMessage(e))
        NULL
    })
}


#' Tidy table of a run_permanova_mat() result (for TSV export)
permanova_table <- function(perm) {
    if (is.null(perm)) return(NULL)
    data.frame(
        statistic = c("F", "R2", "p_value", "dispersion_p", "n_samples", "n_groups"),
        value     = c(perm$F_statistic, perm$R2, perm$p_value,
                      perm$dispersion_p %||% NA_real_,
                      perm$n_samples %||% NA_real_, perm$n_groups %||% NA_real_),
        stringsAsFactors = FALSE
    )
}


#' PCA scree + loading plots and PERMANOVA for a QC module
#'
#' Shared by mod_metabolomics_qc_pre() and mod_lipidomics_qc_enhanced().
#' Writes pca_scree_plot.png, pca_loading_plot.png and permanova_result.tsv.
#'
#' @param pca_obj   prcomp result of the (biological) PCA.
#' @param mat       Matrix the PCA was computed on (features x samples), or NULL
#'                  to skip PERMANOVA.
#' @param condition Group labels aligned to colnames(mat).
#' @param labels    Optional feature_id -> display name map (loading labels).
#' @param out_qc,out_ds Output dirs (Diagnostic_plots / Datasets).
#' @return list(plots = list(pca_scree, pca_loading), permanova, files)
qc_pca_extras <- function(pca_obj, mat, condition, labels = NULL, out_qc, out_ds) {
    plots <- list(); files <- character(0); permanova <- NULL
    if (!is.null(pca_obj)) {
        f_loading <- file.path(out_qc, "pca_loading_plot.png")
        p_loading <- tryCatch({
            pl <- plot_pca_loading(pca_obj, pcs = c(1, 2), top_n = 20, labels = labels)
            ggsave_png_svg(f_loading, pl, width = 9, height = 8, dpi = 300)
            pl
        }, error = function(e) { warning("PCA loading plot failed: ", e$message); NULL })
        if (!is.null(p_loading)) { files <- c(files, f_loading); plots$pca_loading <- p_loading }

        f_scree <- file.path(out_qc, "pca_scree_plot.png")
        p_scree <- tryCatch({
            ps <- plot_pca_scree(pca_obj)
            ggsave_png_svg(f_scree, ps, width = 8, height = 5, dpi = 300)
            ps
        }, error = function(e) { warning("PCA scree plot failed: ", e$message); NULL })
        if (!is.null(p_scree)) { files <- c(files, f_scree); plots$pca_scree <- p_scree }
    }
    if (!is.null(mat) && !is.null(condition)) {
        permanova <- tryCatch(run_permanova_mat(mat, condition),
                              error = function(e) { warning("PERMANOVA failed: ", e$message); NULL })
        if (!is.null(permanova)) {
            files <- c(files, save_tsv(permanova_table(permanova), out_ds, "permanova_result.tsv"))
        }
    }
    list(plots = plots, permanova = permanova, files = files)
}
