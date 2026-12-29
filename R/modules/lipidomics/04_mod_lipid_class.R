# R/modules/lipidomics/04_mod_lipid_class.R
#
# Lipid class analysis module: class abundance, chain saturation, chain length,
# per-class chain profiles, class correlation, directional class ORA and the
# structure map.
#
# Each analysis is computed once. Its table is what the TSV holds, and its
# figure object is what is saved as PNG and what the report prints.


#' Bundle a plot with the size it is meant to be drawn at
#'
#' @param plot   ggplot object, or NULL.
#' @param width,height Size in inches.
#' @return list(plot, width, height), or NULL when \code{plot} is NULL.
.class_fig <- function(plot, width, height) {
    if (is.null(plot)) return(NULL)
    list(plot = plot, width = width, height = height)
}


#' Figures of one grouped-bar analysis: all groups, plus one per contrast
#'
#' The per-contrast figures show only the two groups of a contrast with that
#' contrast's brackets. They are made only with more than two groups; with two,
#' the all-groups figure already is the contrast.
#'
#' @param long,stats Per-sample table and statistics of the analysis.
#' @param ctx        Context from \code{lipid_class_context()}.
#' @param make_plot  function(long, stats, title_suffix) returning a ggplot.
#' @param size,size_contrast c(width, height) in inches.
#' @return Named list of figures: "all", then one per contrast label.
.class_bar_figs <- function(long, stats, ctx, make_plot, size, size_contrast = size) {
    figs <- list(all = .class_fig(make_plot(long, stats, ""), size[1], size[2]))
    if (length(ctx$groups) <= 2) return(figs)
    for (i in seq_len(nrow(ctx$contrasts))) {
        pair <- c(ctx$contrasts$num[i], ctx$contrasts$den[i])
        long_i <- long[long$group %in% pair, , drop = FALSE]
        # Numerator first, so the bars read in the direction of the fold change.
        long_i <- long_i[order(match(long_i$group, pair)), , drop = FALSE]
        stats_i <- if (is.null(stats)) NULL else {
            stats[stats$contrast == ctx$contrasts$label[i], , drop = FALSE]
        }
        figs[[ctx$contrasts$label[i]]] <- .class_fig(
            make_plot(long_i, stats_i, paste0(" - ", ctx$contrasts$expression[i])),
            size_contrast[1], size_contrast[2])
    }
    figs
}


#' Save the figures of one analysis as PNG
#'
#' @param figs  Named list from \code{.class_bar_figs()} (or any named list of
#'   figures).
#' @param dir   Output directory.
#' @param stem  File name without extension; figures other than "all" get
#'   "__<name>" appended.
#' @return Character vector of the files written.
.save_class_figs <- function(figs, dir, stem) {
    files <- character(0)
    for (nm in names(figs)) {
        fig <- figs[[nm]]
        if (is.null(fig)) next
        suffix <- if (identical(nm, "all")) "" else paste0("__", gsub("[^A-Za-z0-9_.-]+", "_", nm))
        path <- file.path(dir, paste0(stem, suffix, ".png"))
        ggplot2::ggsave(path, fig$plot, width = fig$width, height = fig$height,
                        dpi = 200, bg = "white", limitsize = FALSE)
        files <- c(files, path)
    }
    files
}


#' Lipidomics class analysis module
#'
#' An analysis that fails stops the module: nothing is skipped silently. The
#' chain-level analyses are NULL, with a warning that says why, only when no
#' lipid name resolves into fatty chains: the names are not LIPID MAPS
#' shorthand, or are all sum compositions. \code{coverage$by_status} counts
#' what became of every name either way.
#'
#' @param pre     Biological-samples view of the preprocessed data
#'   (\code{lipid_biological_pre()}).
#' @param de_res  DE result list, or NULL: the ORA and the structure map then
#'   stay NULL.
#' @param config  Full config.
#' @param out_dir Output directory for this mode.
#' @return list(annotation, chains, coverage, contrasts, class_summary,
#'   abundance, saturation, length, per_class, correlation, ora, ora_figs,
#'   structure_map, files). The analyses are lists with \code{stats} and
#'   \code{figs}; \code{coverage} holds the shorthand source, the numbers of
#'   lipids, resolved lipids, lipids contributing fatty chains and fatty-chain
#'   occurrences, \code{by_status}, the number of lipids per parsing
#'   outcome, \code{by_class_source}, the number of lipids per source of
#'   their class (\code{resolve_lipid_annotation()}), and \code{per_lipid},
#'   the per-lipid table written to lipid_chain_coverage.tsv (parse outcome
#'   and \code{class_source}).
#'   A paired study adds \code{pairing}: list(column, method).
mod_lipidomics_class_analysis <- function(pre, de_res = NULL, config, out_dir) {
    assert_pre_contract(pre, stage = "lipidomics")

    dirs   <- create_legacy_output_dirs(out_dir)
    out_qc <- dirs$diagnostic_plots
    out_ds <- dirs$datasets
    cfg    <- config$modes$lipidomics
    colors <- cfg$effects$colors
    y_class     <- "Summed Normalized Lipid Intensity (Mean \u00b1 SE)"
    y_chain     <- "Chain-Weighted Lipid Intensity (Mean \u00b1 SE)"
    y_chain_log <- "Chain-Weighted Lipid Intensity (Mean \u00b1 SE, log10 axis)"
    files  <- character(0)
    save_stats <- function(stats, filename) {
        if (is.null(stats) || nrow(stats) == 0) return(character(0))
        save_tsv(stats, out_ds, filename)
    }

    ctx        <- lipid_class_context(pre, config, de_res)
    annotation <- lipid_annotation(pre$row_data)
    chains     <- lipid_chain_table(annotation)
    per_lipid  <- attr(chains, "coverage")
    by_status  <- as.data.frame(
        table(chain_status = factor(per_lipid$chain_status, levels = .chain_status_levels)),
        responseName = "n_lipids", stringsAsFactors = FALSE)
    # Where each class came from, as preprocessing resolved it; NA for a pre
    # built before class_source existed.
    per_lipid$class_source <- if ("class_source" %in% colnames(pre$row_data)) {
        as.character(pre$row_data$class_source)[
            match(per_lipid$feature_id, as.character(pre$row_data$feature_id))]
    } else NA_character_
    by_class_source <- as.data.frame(table(class_source = per_lipid$class_source),
                                     responseName = "n_lipids", stringsAsFactors = FALSE)
    coverage <- list(
        shorthand_source    = pre$info$shorthand_source %||% NA_character_,
        n_lipids            = attr(chains, "n_lipids"),
        n_resolved          = attr(chains, "n_resolved"),
        n_contributing      = attr(chains, "n_contributing"),
        n_chain_occurrences = attr(chains, "n_chain_occurrences"),
        by_status           = by_status,
        by_class_source     = by_class_source,
        excluded_classes    = .chain_excluded_classes,
        # The table lipid_chain_coverage.tsv holds: the parse outcome and class
        # source of every lipid.
        per_lipid           = per_lipid
    )
    message(sprintf(
        "lipid class analysis: shorthand names from '%s'; %d of %d lipids resolved, %d contribute fatty chains (%d chain occurrences)",
        coverage$shorthand_source, coverage$n_resolved, coverage$n_lipids,
        coverage$n_contributing, coverage$n_chain_occurrences))
    n_unsupported <- sum(per_lipid$chain_status %in% .chain_status_levels[5:6])
    if (coverage$n_contributing == 0) {
        warning("lipid class analysis: no lipid name resolved into fatty chains, so there is ",
                "no chain saturation, chain length or per-class chain analysis. ",
                n_unsupported, " of ", coverage$n_lipids, " names (column '",
                coverage$shorthand_source, "') are not parseable LIPID MAPS shorthand such ",
                "as 'PC 16:0_18:1'; the rest are sum compositions or carry no fatty chain. ",
                "If the shorthand names are in another column, set id_columns$shorthand_col.",
                call. = FALSE)
    } else if (n_unsupported > 0) {
        message(sprintf(
            "lipid class analysis: %d lipid name(s) are not parseable shorthand and are left out of the chain-level analyses; see lipid_chain_coverage.tsv",
            n_unsupported))
    }
    files <- c(files,
               save_tsv(chains, out_ds, "lipid_chain_table.tsv"),
               save_tsv(per_lipid, out_ds, "lipid_chain_coverage.tsv"))

    # ---- Class abundance ----
    abundance <- class_abundance_analysis(ctx, annotation)
    n_class   <- nrow(abundance$totals)
    abundance$figs <- .class_bar_figs(
        abundance$long, abundance$stats, ctx,
        function(long, stats, suffix) plot_group_bars_stats(
            long, stats, paste0("Lipid Class Abundance", suffix), y_class,
            x_is_category = FALSE, cat_levels = rownames(abundance$totals),
            colors = colors, facet_ncol = if (nzchar(suffix)) 6 else 5,
            x_lab = "Experimental Group", points = TRUE),
        size          = c(14, 2.6 * ceiling(n_class / 5) + 1),
        size_contrast = c(14, 2.4 * ceiling(n_class / 6) + 1))
    totals_df <- data.frame(lipid_class = rownames(abundance$totals), abundance$totals,
                            check.names = FALSE, stringsAsFactors = FALSE)
    files <- c(files,
               .save_class_figs(abundance$figs, out_qc, "lipid_class_abundance"),
               save_tsv(totals_df, out_ds, "lipid_class_abundance_totals.tsv"),
               save_stats(abundance$stats, "lipid_class_abundance_stats.tsv"))

    # ---- Class correlation (the class abundance totals) ----
    correlation <- lipid_class_correlation(abundance$totals)
    if (!is.null(correlation)) {
        correlation$figs <- list(all = .class_fig(correlation$plot, 10, 8))
        correlation$plot <- NULL
        files <- c(files, .save_class_figs(correlation$figs, out_qc, "lipid_class_correlation"))
    }

    # ---- Chain saturation ----
    saturation <- chain_saturation_analysis(ctx, chains)
    if (!is.null(saturation)) {
        n_panel <- length(unique(saturation$long$panel))
        saturation$figs <- .class_bar_figs(
            saturation$long, saturation$stats, ctx,
            function(long, stats, suffix) plot_group_bars_stats(
                long, stats, paste0("Fatty Chain Saturation Profile", suffix), y_chain,
                cat_levels = .chain_sat_levels, colors = colors,
                x_lab = "Saturation Category"),
            size          = c(9, 3.2 * n_panel + 1),
            size_contrast = c(8, 3.2 * n_panel + 1))
        files <- c(files,
                   .save_class_figs(saturation$figs, out_qc, "chain_saturation"),
                   save_stats(saturation$stats, "chain_saturation_stats.tsv"))
    }

    # ---- Chain length: categories and carbon number ----
    chain_length <- chain_length_analysis(ctx, chains)
    if (!is.null(chain_length)) {
        chain_length$figs <- .class_bar_figs(
            chain_length$long, chain_length$stats, ctx,
            function(long, stats, suffix) plot_group_bars_stats(
                long, stats, paste0("Fatty Chain Length Distribution by Category", suffix),
                y_chain, cat_levels = .chain_length_levels, colors = colors,
                x_lab = "Chain Length Category"),
            size = c(9, 5.5), size_contrast = c(8, 5.5))
        chain_length$figs_c <- .class_bar_figs(
            chain_length$long_c, chain_length$stats_c, ctx,
            function(long, stats, suffix) plot_group_bars_stats(
                long, stats, paste0("Fatty Chain Carbon Number Distribution", suffix),
                y_chain_log, cat_levels = rownames(chain_length$totals_c), colors = colors,
                x_lab = "Carbon Number", log_y = TRUE),
            size = c(12, 5.5), size_contrast = c(11, 5.5))
        length_stats <- rbind(
            if (!is.null(chain_length$stats))   cbind(level = "category", chain_length$stats),
            if (!is.null(chain_length$stats_c)) cbind(level = "carbons", chain_length$stats_c))
        files <- c(files,
                   .save_class_figs(chain_length$figs, out_qc, "chain_length_categories"),
                   .save_class_figs(chain_length$figs_c, out_qc, "chain_length_carbons"),
                   save_stats(length_stats, "chain_length_stats.tsv"))
    }

    # ---- Per-class chain profiles ----
    per_class <- per_class_chain_analysis(ctx, chains)
    # File stems stay distinct for classes that differ only in punctuation.
    class_stems <- stats::setNames(
        make.unique(gsub("[^A-Za-z0-9]+", "_", names(per_class)), sep = "_"),
        names(per_class))
    for (cl in names(per_class)) {
        chain_levels <- rownames(per_class[[cl]]$totals)
        n_chains     <- length(chain_levels)
        per_class[[cl]]$figs <- .class_bar_figs(
            per_class[[cl]]$long, per_class[[cl]]$stats, ctx,
            function(long, stats, suffix) plot_group_bars_stats(
                long, stats, paste0("Fatty Chain Profile \u2013 ", cl, suffix),
                y_chain_log, cat_levels = chain_levels, colors = colors,
                x_lab = "Fatty Chain (C:DB)", log_y = TRUE),
            size          = c(min(30, max(7, 0.45 * n_chains * length(ctx$groups) + 3)), 5.5),
            size_contrast = c(min(24, max(6, 0.45 * n_chains * 2 + 3)), 5.5))
        files <- c(files, .save_class_figs(
            per_class[[cl]]$figs, out_qc,
            paste0("chain_profile_", class_stems[[cl]])))
    }
    per_class_stats <- do.call(rbind, lapply(names(per_class), function(cl) {
        if (is.null(per_class[[cl]]$stats)) return(NULL)
        cbind(lipid_class = cl, per_class[[cl]]$stats, stringsAsFactors = FALSE)
    }))
    files <- c(files, save_stats(per_class_stats, "chain_profile_stats.tsv"))

    # ---- Directional class ORA and structure map (need the DE result) ----
    ora <- NULL
    ora_figs <- list()
    structure_map <- list()
    if (!is.null(de_res) && !is.null(de_res$summary_df)) {
        ora <- lipid_class_ora_by_contrast(de_res, annotation, ctx$contrasts)
        files <- c(files, save_stats(ora, "lipid_class_ora.tsv"))
        for (i in seq_len(nrow(ctx$contrasts))) {
            label <- ctx$contrasts$label[i]
            expr  <- ctx$contrasts$expression[i]
            if (!is.null(ora)) {
                ora_figs[[label]] <- .class_fig(
                    plot_class_ora_contrast(ora[ora$contrast == label, , drop = FALSE],
                                            paste0("Lipid class over-representation - ", expr)),
                    10, 6)
            }
            map_plot <- plot_lipid_structure_map(
                lipid_structure_map_data(de_res, label, pre$row_data, annotation),
                title = paste0("Lipid structure map: ", expr))
            if (!is.null(map_plot)) {
                structure_map[[label]] <- .class_fig(
                    map_plot, 13, 3.2 * ceiling(attr(map_plot, "n_panels") / 4) + 1)
            }
        }
        # Named by contrast label, so no figure is "all": give each its own stem.
        for (label in names(ora_figs)) {
            files <- c(files, .save_class_figs(
                list(all = ora_figs[[label]]), out_qc,
                paste0("lipid_class_ora__", gsub("[^A-Za-z0-9_.-]+", "_", label))))
        }
        for (label in names(structure_map)) {
            files <- c(files, .save_class_figs(
                list(all = structure_map[[label]]), out_qc,
                paste0("lipid_structure_map__", gsub("[^A-Za-z0-9_.-]+", "_", label))))
        }
    }

    res <- list(
        annotation    = annotation,
        chains        = chains,
        coverage      = coverage,
        contrasts     = ctx$contrasts,
        class_summary = abundance$n_lipids,
        abundance     = abundance,
        saturation    = saturation,
        length        = chain_length,
        per_class     = per_class,
        correlation   = correlation,
        ora           = ora,
        ora_figs      = ora_figs,
        structure_map = structure_map,
        files         = unique(files)
    )
    # Present only for a paired study, so an unpaired result is unchanged: what
    # the statistics above were paired by, and the engine they used.
    if (!is.null(ctx$pairing)) res$pairing <- ctx$pairing[c("column", "method")]
    res
}
