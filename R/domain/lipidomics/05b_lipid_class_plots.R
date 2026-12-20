# R/domain/lipidomics/05b_lipid_class_plots.R
#
# Plots of the lipid class analysis. Each takes the tables computed in
# 05_lipid_class_analysis.R and decides nothing statistical itself.
#
# Plot designs from the reference implementation (PR #496).


#' The FDR below which a class-level statistic is called significant
#'
#' One value for the lipid class analysis: the significance brackets of the
#' grouped bars, the colours of the class ORA plot and the Shiny payload read
#' it here. It is a fixed convention of the class analysis, independent of the
#' lipid-level rule of differential analysis (\code{lipid_de_thresholds()}).
#'
#' @return Numeric scalar, 0.05.
#' @examples
#' lipid_class_fdr_cutoff()
lipid_class_fdr_cutoff <- function() {
    0.05
}


#' Significance stars for an FDR
#'
#' @param fdr Numeric vector of BH-adjusted p-values.
#' @return Character vector: "***" (< 0.001), "**" (< 0.01), "*" (< 0.05), "".
fdr_stars <- function(fdr) {
    ifelse(is.na(fdr), "",
    ifelse(fdr < 0.001, "***", ifelse(fdr < 0.01, "**", ifelse(fdr < 0.05, "*", ""))))
}


#' Grouped bars (mean +/- SE per group) with significance brackets
#'
#' A bracket joins the two groups of a contrast whose BH-adjusted p-value
#' (\code{fdr}) is below \code{lipid_class_fdr_cutoff()}, with stars from
#' \code{fdr_stars()}. Raw p-values
#' never draw a bracket.
#'
#' @param long   Per-sample data.frame(category, group, value[, panel]).
#' @param stats  Output of \code{category_contrast_stats()} (category, num, den,
#'   fdr[, panel]), or NULL for no brackets.
#' @param title,y_lab,x_lab Labels.
#' @param x_is_category TRUE: x = category, bars dodged by group. FALSE: one
#'   facet per category, x = group.
#' @param cat_levels Category order; defaults to order of appearance.
#' @param colors Optional named vector or list, group -> colour. Used only when
#'   it names every group; otherwise the ggplot2 default palette.
#' @param facet_ncol Facet columns when \code{x_is_category} is FALSE.
#' @param log_y  Log10 y axis; drawn as points, since a bar has no baseline on
#'   a log scale.
#' @param points Overlay each sample of \code{long} as a point, jittered
#'   sideways only (fixed seed), and lift the brackets above the highest
#'   sample. Faceted bars only (\code{x_is_category = FALSE}).
#' @return ggplot object.
plot_group_bars_stats <- function(long, stats, title, y_lab, x_is_category = TRUE,
                                  cat_levels = NULL, colors = NULL,
                                  facet_ncol = 4, x_lab = NULL, log_y = FALSE,
                                  points = FALSE) {
    if (points && x_is_category) {
        stop("plot_group_bars_stats: sample points are drawn only on faceted bars ",
             "(x_is_category = FALSE); dodged bars would need dodged points.", call. = FALSE)
    }
    grp_levels <- unique(long$group)
    has_panel  <- "panel" %in% names(long)
    keys <- c("category", "group", if (has_panel) "panel")
    agg <- stats::aggregate(value ~ ., data = long[, c(keys, "value")],
                            FUN = function(v) c(m = mean(v), se = stats::sd(v) / sqrt(length(v))))
    agg <- do.call(data.frame, agg)
    names(agg)[names(agg) == "value.m"]  <- "mean"
    names(agg)[names(agg) == "value.se"] <- "se"
    agg$se[is.na(agg$se)] <- 0
    if (has_panel) {
        agg$panel <- factor(agg$panel, levels = if (is.factor(long$panel)) {
            levels(long$panel)
        } else {
            unique(long$panel)
        })
    }
    # On a log axis the lower end of an error bar must stay above zero.
    agg$lo <- if (log_y) pmax(agg$mean - agg$se, agg$mean * 0.5) else agg$mean - agg$se
    if (is.null(cat_levels)) cat_levels <- unique(long$category)
    # Only the categories that occur: the discrete x scale drops unused levels,
    # and the brackets are placed by position on that scale.
    cat_levels <- cat_levels[cat_levels %in% long$category]
    agg$category <- factor(agg$category, levels = cat_levels)
    agg$group    <- factor(agg$group, levels = grp_levels)

    dodge <- 0.8
    n_grp <- length(grp_levels)
    dodge_offset <- function(g) (match(g, grp_levels) - (n_grp + 1) / 2) * dodge / n_grp

    if (x_is_category && log_y) {
        p <- ggplot2::ggplot(agg, ggplot2::aes(x = category, y = mean, fill = group)) +
            ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = mean + se, colour = group),
                                   position = ggplot2::position_dodge(width = dodge), width = 0.3) +
            ggplot2::geom_point(position = ggplot2::position_dodge(width = dodge), shape = 21,
                                size = 2.6, colour = "black", stroke = 0.3) +
            ggplot2::guides(colour = "none")
    } else if (x_is_category) {
        p <- ggplot2::ggplot(agg, ggplot2::aes(x = category, y = mean, fill = group)) +
            ggplot2::geom_col(position = ggplot2::position_dodge(width = dodge),
                              width = dodge * 0.92) +
            ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = mean + se),
                                   position = ggplot2::position_dodge(width = dodge), width = 0.2)
    } else {
        p <- ggplot2::ggplot(agg, ggplot2::aes(x = group, y = mean, fill = group)) +
            ggplot2::geom_col(width = 0.7)
        if (points) {
            # Same factor levels as the bars, so facets and groups keep their order.
            pts <- long[long$category %in% cat_levels, , drop = FALSE]
            pts$category <- factor(pts$category, levels = cat_levels)
            pts$group    <- factor(pts$group, levels = grp_levels)
            p <- p + ggplot2::geom_point(
                data = pts, ggplot2::aes(x = group, y = value), inherit.aes = FALSE,
                position = ggplot2::position_jitter(width = 0.15, height = 0, seed = 1),
                size = 1.2, alpha = 0.5, colour = "black")
        }
        p <- p +
            ggplot2::geom_errorbar(ggplot2::aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
            ggplot2::facet_wrap(~ category, scales = "free_y", ncol = facet_ncol)
    }
    # Free y only: x positions stay fixed across panels, so a bracket's x is the
    # category index.
    if (has_panel && x_is_category) {
        p <- p + ggplot2::facet_wrap(~ panel, scales = "free_y", ncol = 1)
    }

    if (!is.null(stats) && nrow(stats) > 0) {
        sig <- stats[!is.na(stats$fdr) & stats$fdr < lipid_class_fdr_cutoff() &
                     stats$category %in% cat_levels &
                     stats$num %in% grp_levels & stats$den %in% grp_levels, , drop = FALSE]
        if (nrow(sig) > 0 && !has_panel) sig$panel <- "all"
        if (nrow(sig) > 0) {
            agg_panel <- if (has_panel) as.character(agg$panel) else rep("all", nrow(agg))
            br <- do.call(rbind, lapply(split(sig, paste(sig$panel, sig$category)), function(s) {
                in_cat   <- agg$category == s$category[1] & agg_panel == s$panel[1]
                in_panel <- agg_panel == s$panel[1]
                top  <- max((agg$mean + agg$se)[in_cat], na.rm = TRUE)
                # With the samples drawn, a bracket must also clear the highest
                # one; the step below adds the padding.
                if (points) {
                    in_cat_long <- long$category == s$category[1] &
                        (if (has_panel) as.character(long$panel) == s$panel[1] else TRUE)
                    top <- max(top, long$value[in_cat_long], na.rm = TRUE)
                }
                step <- if (x_is_category) {
                    max((agg$mean + agg$se)[in_panel], na.rm = TRUE) * 0.07
                } else {
                    top * 0.09
                }
                s <- s[order(abs(match(s$num, grp_levels) - match(s$den, grp_levels))), ,
                       drop = FALSE]
                s$y <- if (log_y) top * 1.3^seq_len(nrow(s)) else top + step * seq_len(nrow(s))
                s
            }))
            # Same panel levels as the bars, or ggplot2 merges the layers' panel
            # values and sorts them alphabetically.
            if (has_panel) {
                br$panel <- factor(br$panel, levels = levels(agg$panel))
            } else {
                br$panel <- NULL
            }
            cat_index <- as.numeric(factor(br$category, levels = cat_levels))
            br$xmin <- if (x_is_category) cat_index + dodge_offset(br$num) else match(br$num, grp_levels)
            br$xmax <- if (x_is_category) cat_index + dodge_offset(br$den) else match(br$den, grp_levels)
            br$lab  <- fdr_stars(br$fdr)
            br$category <- factor(br$category, levels = cat_levels)
            p <- p +
                ggplot2::geom_segment(data = br,
                                      ggplot2::aes(x = xmin, xend = xmax, y = y, yend = y),
                                      inherit.aes = FALSE, linewidth = 0.35) +
                ggplot2::geom_text(data = br,
                                   ggplot2::aes(x = (xmin + xmax) / 2, y = y, label = lab),
                                   inherit.aes = FALSE, vjust = -0.2, size = 3.6)
        }
    }

    colors <- unlist(colors)
    if (!is.null(colors) && all(grp_levels %in% names(colors))) {
        p <- p + ggplot2::scale_fill_manual(values = colors[grp_levels], breaks = grp_levels) +
            ggplot2::scale_colour_manual(values = colors[grp_levels], breaks = grp_levels)
    }
    # Category names repeated above the plot, so tall multi-panel figures can
    # be read without scrolling to the bottom axis.
    if (x_is_category) p <- p + ggplot2::guides(x.sec = ggplot2::guide_axis())
    # Headroom so the top bracket's stars are not clipped.
    p <- p + if (log_y) {
        ggplot2::scale_y_log10(expand = ggplot2::expansion(mult = c(0.02, 0.1)))
    } else {
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.1)))
    }
    p + ggplot2::labs(title = title, x = x_lab, y = y_lab, fill = "Group") +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold", size = 13, hjust = 0.5),
            axis.text.x = ggplot2::element_text(angle = if (x_is_category) 35 else 45,
                                                hjust = 1, size = 9),
            axis.text.x.top = ggplot2::element_text(angle = 0, hjust = 0.5, vjust = 0,
                                                    face = "bold", size = 11),
            strip.text = ggplot2::element_text(face = "bold"),
            legend.position = "right")
}


#' Dot plot of the class ORA of one contrast (Up / Down panels)
#'
#' @param ora   Rows of \code{lipid_class_ora_by_contrast()} for one contrast.
#' @param title Plot title.
#' @return ggplot object, or NULL without rows.
plot_class_ora_contrast <- function(ora, title) {
    if (is.null(ora) || nrow(ora) == 0) return(NULL)
    ora$neglog10 <- -log10(pmax(ora$p_value, 1e-300))
    fdr_cut <- lipid_class_fdr_cutoff()
    lab_fdr <- sprintf("FDR < %s", format(fdr_cut))
    lab_raw <- sprintf("p < 0.05 (FDR >= %s)", format(fdr_cut))
    ora$sig <- ifelse(ora$fdr < fdr_cut, lab_fdr,
               ifelse(ora$p_value < 0.05, lab_raw, "n.s."))
    ord <- stats::aggregate(neglog10 ~ lipid_class, ora, max)
    ora$lipid_class <- factor(ora$lipid_class, levels = ord$lipid_class[order(ord$neglog10)])
    ora$direction   <- factor(ora$direction, levels = c("Up", "Down"))
    ggplot2::ggplot(ora, ggplot2::aes(x = neglog10, y = lipid_class,
                                      size = n_changed, colour = sig)) +
        ggplot2::geom_point(alpha = 0.85) +
        ggplot2::geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
        ggplot2::facet_wrap(~ direction, drop = FALSE) +
        ggplot2::scale_colour_manual(values = stats::setNames(
            c("#c0392b", "#e67e22", "grey60"), c(lab_fdr, lab_raw, "n.s."))) +
        ggplot2::scale_size_continuous(range = c(1.5, 8)) +
        ggplot2::labs(title = title, x = "-log10(p), one-sided Fisher exact test", y = NULL,
                      size = "# changed lipids", colour = NULL) +
        ggplot2::theme_minimal() +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13, hjust = 0.5),
                       strip.text = ggplot2::element_text(face = "bold"))
}


#' Per-class structure map of one contrast
#'
#' One panel per lipid class: x = total carbons, y = total double bonds of each
#' lipid, fill = log2 fold change. Changed lipids are large with a black
#' outline, the others small and faded, so the shape of the whole class stays
#' visible. Lipids sharing a total C:DB are jittered apart, with a fixed seed.
#'
#' @param map_data data.frame from \code{lipid_structure_map_data()}.
#' @param title    Plot title.
#' @return ggplot object with attribute \code{"n_panels"}, or NULL without data.
plot_lipid_structure_map <- function(map_data, title = NULL) {
    if (is.null(map_data) || nrow(map_data) == 0) return(NULL)
    df <- map_data
    classes <- sort(unique(df$lipid_class))
    df$lipid_class <- factor(df$lipid_class, levels = classes)
    # Colour scale clipped at the 98th percentile so one extreme lipid does not
    # wash out the rest.
    lim <- stats::quantile(abs(df$logFC), 0.98, na.rm = TRUE)
    if (!is.finite(lim) || lim == 0) lim <- 1
    df$fc_clip <- pmax(pmin(df$logFC, lim), -lim)
    jitter <- function() ggplot2::position_jitter(width = 0.15, height = 0.15, seed = 1)
    p <- ggplot2::ggplot(df, ggplot2::aes(x = total_carbons, y = total_double_bonds)) +
        # An outline colour is needed: with colour = NA ggplot2 drops the points.
        ggplot2::geom_point(data = df[!df$changed, , drop = FALSE],
                            ggplot2::aes(fill = fc_clip), shape = 21, size = 1.8,
                            alpha = 0.45, colour = "grey55", stroke = 0.15, position = jitter()) +
        ggplot2::geom_point(data = df[df$changed, , drop = FALSE],
                            ggplot2::aes(fill = fc_clip), shape = 21, size = 3.2,
                            colour = "black", stroke = 0.35, position = jitter()) +
        ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                                      midpoint = 0, limits = c(-lim, lim), name = "log2FC") +
        ggplot2::facet_wrap(~ lipid_class, scales = "free", ncol = min(4, length(classes))) +
        ggplot2::labs(title = title, x = "Total carbon atoms (all chains)",
                      y = "Total double bonds (all chains)") +
        ggplot2::theme_bw() +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12, hjust = 0.5),
                       strip.text = ggplot2::element_text(face = "bold"))
    attr(p, "n_panels") <- length(classes)
    p
}


#' Correlation between lipid classes across samples
#'
#' Pearson (by default) correlation of \code{log2(total + 1)} class totals: the
#' totals of the class abundance analysis, so the two sections describe the
#' same numbers.
#'
#' The heatmap orders the classes by hierarchical clustering on the
#' correlation distance \code{1 - r}, complete linkage, the same order on both
#' axes, with a dendrogram above and to the right. A class without a defined
#' correlation (a constant total has none) cannot be placed by \code{1 - r}:
#' it is set aside, shown after the clustered classes with its NA cells, and
#' the other classes are still clustered. The correlation matrix itself is
#' returned as computed, in the order of \code{class_totals}.
#'
#' @param class_totals Classes x samples matrix (linear scale), the
#'   \code{totals} of \code{class_abundance_analysis()}.
#' @param method       "pearson", "spearman" or "kendall".
#' @return list(cor, plot, clustered, excluded): the correlation matrix, its
#'   heatmap, whether the order comes from clustering (at least two classes
#'   with defined correlations), and the classes set aside; NULL with fewer
#'   than two classes.
lipid_class_correlation <- function(class_totals, method = "pearson") {
    if (is.null(class_totals) || nrow(class_totals) < 2) {
        message("lipid class correlation: fewer than 2 classes -- skipping")
        return(NULL)
    }
    cor_mat <- stats::cor(t(log2(pmax(class_totals, 0) + 1)), method = method,
                          use = "pairwise.complete.obs")

    # A class with no correlation even with itself is set aside first. Any NA
    # left in the remaining submatrix then removes one class at a time, the one
    # with most NAs, so a single such class never takes the others with it.
    usable <- rownames(cor_mat)[!is.na(diag(cor_mat))]
    while (length(usable) > 1 && anyNA(cor_mat[usable, usable])) {
        usable <- usable[-which.max(colSums(is.na(cor_mat[usable, usable, drop = FALSE])))]
    }
    excluded <- setdiff(rownames(cor_mat), usable)
    hc <- NULL
    if (length(usable) >= 2) {
        hc <- stats::hclust(stats::as.dist(1 - cor_mat[usable, usable]), method = "complete")
        usable <- hc$labels[hc$order]
    }
    ord <- c(usable, excluded)

    df <- expand.grid(Class1 = rownames(cor_mat), Class2 = colnames(cor_mat),
                      stringsAsFactors = FALSE)
    df$correlation <- as.vector(cor_mat)
    # y runs top to bottom in the same order, so the diagonal goes from the
    # top-left corner down.
    df$Class1 <- factor(df$Class1, levels = ord)
    df$Class2 <- factor(df$Class2, levels = rev(ord))

    p <- ggplot2::ggplot(df, ggplot2::aes(x = Class1, y = Class2, fill = correlation)) +
        ggplot2::geom_tile(color = "white", linewidth = 0.3) +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", correlation)), size = 2.5) +
        ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                                      midpoint = 0, limits = c(-1, 1), name = method) +
        ggplot2::labs(title = paste0("Lipid Class Correlation (", method, ")"),
                      x = NULL, y = NULL) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            plot.title  = ggplot2::element_text(face = "bold", size = 13, hjust = 0.5),
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 9),
            axis.text.y = ggplot2::element_text(size = 9),
            panel.grid  = ggplot2::element_blank())

    if (!is.null(hc)) {
        # Each leaf sits at the position its class has on that axis, read from
        # the axis levels, so the trees follow the tiles whatever the order.
        n     <- length(ord)
        base  <- n + 0.6
        h_scale <- 0.15 * n / max(hc$height, .Machine$double.eps)
        top   <- .dendro_segments(hc, match(hc$labels, levels(df$Class1)))
        right <- .dendro_segments(hc, match(hc$labels, levels(df$Class2)))
        top_df <- data.frame(dendro = "top", x = top$pos, xend = top$pos_end,
                             y = base + top$h * h_scale, yend = base + top$h_end * h_scale)
        right_df <- data.frame(dendro = "right", y = right$pos, yend = right$pos_end,
                               x = base + right$h * h_scale, xend = base + right$h_end * h_scale)
        for (seg in list(top_df, right_df)) {
            p <- p + ggplot2::geom_segment(
                data = seg, ggplot2::aes(x = x, xend = xend, y = y, yend = yend),
                inherit.aes = FALSE, linewidth = 0.4, colour = "grey30")
        }
    }
    list(cor = cor_mat, plot = p, clustered = !is.null(hc), excluded = excluded)
}


#' Line segments of a dendrogram, with its leaves at given positions
#'
#' Each merge of \code{hc} is drawn as two vertical legs, from each child up to
#' the merge height, and the horizontal bar joining them; a merge sits midway
#' between its two children.
#'
#' @param hc       An \code{hclust} object.
#' @param leaf_pos Position of each leaf, in the order of \code{hc$labels}.
#' @return data.frame(pos, h, pos_end, h_end): along the leaf axis and in
#'   merge height, three rows per merge.
#' @examples
#' hc <- stats::hclust(stats::dist(c(a = 1, b = 2, c = 10)))
#' .dendro_segments(hc, c(1, 2, 3))
.dendro_segments <- function(hc, leaf_pos) {
    node_pos <- numeric(nrow(hc$merge))
    segs <- vector("list", nrow(hc$merge))
    for (i in seq_len(nrow(hc$merge))) {
        kids <- hc$merge[i, ]
        pos  <- vapply(kids, function(k) if (k < 0) leaf_pos[[-k]] else node_pos[[k]], numeric(1))
        h    <- vapply(kids, function(k) if (k < 0) 0 else hc$height[[k]], numeric(1))
        top  <- hc$height[[i]]
        node_pos[i] <- mean(pos)
        segs[[i]] <- data.frame(pos = c(pos, pos[1]), h = c(h, top),
                                pos_end = c(pos, pos[2]), h_end = c(top, top, top))
    }
    do.call(rbind, segs)
}
