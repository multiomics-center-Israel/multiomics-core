# R/modules/lipidomics/04_mod_lipid_class.R
#
# Lipidomics-specific module: lipid class composition, chain profiling,
# and class-level enrichment.


#' Lipidomics class analysis module
#'
#' @param pre     List from preprocess_lipidomics().
#' @param de_res  DE result list (or NULL).
#' @param config  Full config.
#' @param out_dir Output directory for this mode.
#' @return list(class_comp, chain_sat, chain_len, class_ora, plots, files)
mod_lipidomics_class_analysis <- function(pre, de_res = NULL, config, out_dir) {
    assert_pre_contract(pre, stage = "lipidomics")

    dirs   <- create_legacy_output_dirs(out_dir)
    out_qc <- dirs$diagnostic_plots
    out_ds <- dirs$datasets

    plots <- list()
    files <- character(0)

    # ---- Lipid class composition ----
    class_comp <- tryCatch(
        compute_lipid_class_composition(pre, config),
        error = function(e) {
            warning("Lipid class composition failed: ", e$message)
            NULL
        }
    )

    if (!is.null(class_comp)) {
        # Save class composition tables
        abs_df <- as.data.frame(class_comp$class_abs)
        abs_df$lipid_class <- rownames(abs_df)
        f_abs <- save_tsv(abs_df, out_ds, "lipid_class_composition_absolute.tsv")
        files <- c(files, f_abs)

        norm_df <- as.data.frame(class_comp$class_norm)
        norm_df$lipid_class <- rownames(norm_df)
        f_norm <- save_tsv(norm_df, out_ds, "lipid_class_composition_normalized.tsv")
        files <- c(files, f_norm)

        # Plots
        f_abs_plot <- file.path(out_qc, "lipid_class_absolute.png")
        p_abs <- tryCatch({
            pa <- plot_lipid_class_barplot(class_comp, type = "absolute")
            ggsave_png_svg(f_abs_plot, pa, width = 10, height = 7, dpi = 300)
            pa
        }, error = function(e) NULL)
        if (!is.null(p_abs)) {
            files <- c(files, f_abs_plot)
            plots$class_absolute <- p_abs
        }

        f_norm_plot <- file.path(out_qc, "lipid_class_normalized.png")
        p_norm <- tryCatch({
            pn <- plot_lipid_class_barplot(class_comp, type = "normalized")
            ggsave_png_svg(f_norm_plot, pn, width = 10, height = 7, dpi = 300)
            pn
        }, error = function(e) NULL)
        if (!is.null(p_norm)) {
            files <- c(files, f_norm_plot)
            plots$class_normalized <- p_norm
        }
    }

    # ---- Chain saturation ----
    chain_sat <- tryCatch(
        compute_chain_saturation(pre, config),
        error = function(e) {
            warning("Chain saturation failed: ", e$message)
            NULL
        }
    )

    if (!is.null(chain_sat)) {
        f_sat <- save_tsv(chain_sat, out_ds, "chain_saturation.tsv")
        files <- c(files, f_sat)

        f_sat_plot <- file.path(out_qc, "chain_saturation.png")
        # Wider plot if faceted by bond type
        sat_width <- if ("bond_type" %in% colnames(chain_sat) &&
                         length(unique(chain_sat$bond_type)) > 1) 14 else 8
        p_sat <- tryCatch({
            ps <- plot_chain_saturation(chain_sat)
            ggsave_png_svg(f_sat_plot, ps, width = sat_width, height = 6, dpi = 300)
            ps
        }, error = function(e) NULL)
        if (!is.null(p_sat)) {
            files <- c(files, f_sat_plot)
            plots$chain_saturation <- p_sat
        }
    }

    # ---- Chain length ----
    chain_len <- tryCatch(
        compute_chain_length_distribution(pre, config),
        error = function(e) {
            warning("Chain length failed: ", e$message)
            NULL
        }
    )

    if (!is.null(chain_len)) {
        f_len <- save_tsv(chain_len, out_ds, "chain_length_distribution.tsv")
        files <- c(files, f_len)

        f_len_plot <- file.path(out_qc, "chain_length_distribution.png")
        # Wider plot if faceted by bond type
        len_width <- if ("bond_type" %in% colnames(chain_len) &&
                         length(unique(chain_len$bond_type)) > 1) 14 else 8
        p_len <- tryCatch({
            pl <- plot_chain_length(chain_len)
            ggsave_png_svg(f_len_plot, pl, width = len_width, height = 6, dpi = 300)
            pl
        }, error = function(e) NULL)
        if (!is.null(p_len)) {
            files <- c(files, f_len_plot)
            plots$chain_length <- p_len
        }
    }

    # ---- Per-class chain profiles ----
    chain_profiles <- tryCatch(
        compute_per_class_chain_profiles(pre, config),
        error = function(e) {
            warning("Per-class chain profiles failed: ", e$message)
            NULL
        }
    )

    if (!is.null(chain_profiles) && length(chain_profiles) > 0) {
        for (cls in names(chain_profiles)) {
            cls_df <- chain_profiles[[cls]]
            plot_key <- paste0("chain_profile_", cls)
            f_cls_plot <- file.path(out_qc, paste0("chain_profile_", cls, ".png"))
            p_cls <- tryCatch({
                pc <- plot_per_class_chain_profile(cls_df, cls)
                ggsave_png_svg(f_cls_plot, pc, width = 10, height = 6, dpi = 300)
                pc
            }, error = function(e) NULL)
            if (!is.null(p_cls)) {
                files <- c(files, f_cls_plot)
                plots[[plot_key]] <- p_cls
            }
        }
    }

    # ---- DE-aware structural bubble (per contrast) ----
    if (!is.null(de_res) && !is.null(de_res$summary_df)) {
        cfg_li      <- config$modes$lipidomics %||% list()
        de_cfg      <- cfg_li$de %||% list()
        sig_cutoff  <- de_cfg$p_cutoff %||% 0.05
        contrasts   <- de_cfg$contrasts
        if (is.list(contrasts)) contrasts <- unlist(contrasts)

        if (!is.null(de_cfg$logfc_cutoff)) {
            logfc_cut <- de_cfg$logfc_cutoff
        } else {
            logfc_cut <- log2(de_cfg$linear_fc_cutoff %||% 1.5)
        }

        for (ctr in contrasts %||% character(0)) {
            ctr_label <- lipid_make_contrast_label(ctr)
            ctr_tbl   <- tryCatch(
                extract_contrast_table(de_res$summary_df, ctr_label),
                error = function(e) NULL
            )
            if (is.null(ctr_tbl)) next

            # Per-class structure map (replaces the single mixed bubble plot,
            # 2026-09-30): plot_lipid_structure_map() in 05b_class_stats.R
            p_bub <- tryCatch(
                plot_lipid_structure_map(
                    ctr_tbl, pre$row_data,
                    sig_cutoff   = sig_cutoff,
                    logfc_cutoff = logfc_cut,
                    title = paste0("Lipid structure map: ", ctr)
                ),
                error = function(e) {
                    warning("plot_lipid_structure_map failed for ", ctr_label,
                            ": ", e$message)
                    NULL
                }
            )
            if (!is.null(p_bub)) {
                f_bub <- file.path(out_qc,
                                   paste0("de_chain_bubble_", ctr_label, ".png"))
                n_pan <- attr(p_bub, "n_panels") %||% 4
                tryCatch(
                    ggsave_png_svg(f_bub, p_bub, width = 13,
                                    height = 3.2 * ceiling(n_pan / 4) + 1, dpi = 200),
                    error = function(e) NULL
                )
                files <- c(files, f_bub)
                plots[[paste0("de_chain_bubble_", ctr_label)]] <- p_bub
            }
        }
    }

    # ---- Lipid class correlation heatmap (moved here from qc_enhanced) ----
    f_class_cor <- file.path(out_qc, "lipid_class_correlation.png")
    p_class_cor <- tryCatch({
        pc <- plot_lipid_class_correlation(pre, config)
        if (!is.null(pc)) {
            png_svg(f_class_cor, width = 800, height = 700, res = 150)
            print(pc)
            dev_off_svg()
        }
        pc
    }, error = function(e) {
        warning("Lipid class correlation failed: ", e$message)
        NULL
    })
    if (!is.null(p_class_cor) && file.exists(f_class_cor)) {
        files <- c(files, f_class_cor)
        plots$class_correlation <- p_class_cor
    }

    # (old single-list class ORA removed 2026-09-30 -- it crashed on NA pass flags;
    #  replaced by lipid_class_ora_by_contrast() in the v2 block below)
    class_ora <- NULL

    # ---- Lipid Class Analysis v2 (05b_class_stats.R, 2026-09-30) -----------
    # Normalised intensities, biological samples, per-contrast limma stats,
    # chain-level saturation / length from the shorthand parser.
    v2 <- tryCatch({
        ctx    <- lipid_class_context(pre, config)
        chains <- lipid_chain_table(pre$row_data)
        # one colour per group for the whole report (by name; 2026-11-14)
        colors <- config$modes$lipidomics$effects$colors %||%
            as.list(resolve_group_colors(sort(unique(ctx$condition))))
        save_plot <- function(p, fname, w, h, svg = TRUE, dpi = 200) {
            if (is.null(p)) return(NULL)
            f <- file.path(out_qc, fname)
            ok <- tryCatch({
                if (svg) ggsave_png_svg(f, p, width = w, height = h, dpi = dpi)
                else ggplot2::ggsave(f, p, width = w, height = h, dpi = dpi, bg = "white")
                TRUE
            }, error = function(e) { warning("class plot ", fname, ": ", e$message); FALSE })
            if (ok) f else NULL
        }
        # ---- per-contrast versions (2026-11-14, Ifat): only the two groups of
        # each defined contrast, with that contrast's statistics. Only when there
        # are > 2 groups (otherwise the all-groups plot IS the contrast).
        ctr_tab <- ctx$contrasts
        do_ctr  <- !is.null(ctr_tab) && nrow(ctr_tab) > 0 && length(unique(ctx$condition)) > 2
        per_ctr <- function(long, stats, make_plot, fbase, w, h, svg = TRUE, dpi = 200) {
            out <- list()
            if (!do_ctr || is.null(long)) return(out)
            for (i in seq_len(nrow(ctr_tab))) {
                g2 <- c(ctr_tab$num[i], ctr_tab$den[i])
                l2 <- long[long$group %in% g2, , drop = FALSE]
                if (!nrow(l2)) next
                l2 <- l2[order(match(l2$group, g2)), , drop = FALSE]   # numerator first
                s2 <- if (!is.null(stats)) stats[stats$contrast == ctr_tab$label[i], , drop = FALSE] else NULL
                p  <- tryCatch(make_plot(l2, s2, ctr_tab$label[i]), error = function(e) NULL)
                f  <- save_plot(p, sprintf("%s__c%02d.png", fbase, i), w, h, svg = svg, dpi = dpi)
                if (!is.null(f)) { out[[ctr_tab$label[i]]] <- basename(f); res$files <<- c(res$files, f) }
            }
            out
        }
        save_stats <- function(st, fname) if (!is.null(st) && nrow(st) > 0) save_tsv(st, out_ds, fname) else NULL
        res <- list(chains = chains, n_lipids = attr(chains, "n_lipids"),
                    n_resolved = attr(chains, "n_resolved"), contrasts = ctx$contrasts, files = character(0))

        # 1. class abundance per family
        ab <- class_abundance_analysis(ctx, pre$row_data)
        n_fam <- nrow(ab$totals)
        ab$plot <- plot_group_bars_stats(ab$long, ab$stats, "Lipid class abundance per family",
                                         "Summed normalised intensity (mean \u00b1 SE)",
                                         x_is_category = FALSE, cat_levels = rownames(ab$totals),
                                         colors = colors, facet_ncol = 5)
        res$files <- c(res$files,
            save_plot(ab$plot, "lipid_class_abundance.png", 14, 2.6 * ceiling(n_fam / 5) + 1),
            save_stats(ab$stats, "lipid_class_abundance_stats.tsv"))
        ab$ctr_png <- per_ctr(ab$long, ab$stats, function(l, s, ct)
            plot_group_bars_stats(l, s, paste0("Lipid class abundance per family - ", ct),
                                  "Summed normalised intensity (mean \u00b1 SE)",
                                  x_is_category = FALSE, cat_levels = rownames(ab$totals),
                                  colors = colors, facet_ncol = 6),
            "lipid_class_abundance", 14, 2.4 * ceiling(n_fam / 6) + 1)
        res$abundance <- ab

        # 2. chain saturation (per chain)
        sat <- chain_saturation_analysis(ctx, chains)
        if (!is.null(sat)) {
            n_pan <- length(unique(sat$long$panel))
            sat$plot <- plot_group_bars_stats(sat$long, sat$stats, "Chain saturation (per fatty chain)",
                                              "Summed normalised intensity (mean \u00b1 SE)",
                                              cat_levels = .chain_sat_levels, colors = colors)
            res$files <- c(res$files, save_plot(sat$plot, "chain_saturation.png", 9, 3.2 * n_pan + 1),
                           save_stats(sat$stats, "chain_saturation_stats.tsv"))
            sat$ctr_png <- per_ctr(sat$long, sat$stats, function(l, s, ct)
                plot_group_bars_stats(l, s, paste0("Chain saturation (per fatty chain) - ", ct),
                                      "Summed normalised intensity (mean \u00b1 SE)",
                                      cat_levels = .chain_sat_levels, colors = colors),
                "chain_saturation", 8, 3.2 * n_pan + 1)
        }
        res$saturation <- sat

        # 3. chain length (per chain, standard categories + exact carbon number)
        len <- chain_length_analysis(ctx, chains)
        if (!is.null(len)) {
            len$plot <- plot_group_bars_stats(len$long, len$stats, "Fatty-chain length categories",
                                              "Summed normalised intensity (mean \u00b1 SE)",
                                              cat_levels = .chain_length_levels, colors = colors)
            len$plot_c <- plot_group_bars_stats(len$long_c, len$stats_c, "Fatty-chain length (carbon number)",
                                                "Summed normalised intensity (mean \u00b1 SE, log scale)",
                                                cat_levels = rownames(len$totals_c), colors = colors,
                                                log_y = TRUE)
            res$files <- c(res$files,
                save_plot(len$plot, "chain_length_distribution.png", 9, 5.5),
                save_plot(len$plot_c, "chain_length_carbons.png", 12, 5.5),
                save_stats(rbind(if (!is.null(len$stats)) cbind(level = "category", len$stats),
                                 if (!is.null(len$stats_c)) cbind(level = "carbons", len$stats_c)),
                           "chain_length_stats.tsv"))
            len$ctr_png <- per_ctr(len$long, len$stats, function(l, s, ct)
                plot_group_bars_stats(l, s, paste0("Fatty-chain length categories - ", ct),
                                      "Summed normalised intensity (mean \u00b1 SE)",
                                      cat_levels = .chain_length_levels, colors = colors),
                "chain_length_distribution", 8, 5.5)
            len$ctr_png_c <- per_ctr(len$long_c, len$stats_c, function(l, s, ct)
                plot_group_bars_stats(l, s, paste0("Fatty-chain length (carbon number) - ", ct),
                                      "Summed normalised intensity (mean \u00b1 SE, log scale)",
                                      cat_levels = rownames(len$totals_c), colors = colors, log_y = TRUE),
                "chain_length_carbons", 11, 5.5)
        }
        res$length <- len

        # 4. per-class chain profiles
        pc <- per_class_chain_analysis(ctx, chains)
        for (cl in names(pc)) {
            pc[[cl]]$plot <- plot_group_bars_stats(pc[[cl]]$long, pc[[cl]]$stats,
                                                   paste0("Chain profile - ", cl),
                                                   "Summed normalised intensity (mean \u00b1 SE)",
                                                   cat_levels = rownames(pc[[cl]]$totals), colors = colors,
                                                   x_lab = "Fatty-acyl chain", log_y = TRUE)
            safe_cl <- gsub("[^A-Za-z0-9]+", "_", cl)
            res$files <- c(res$files, save_plot(pc[[cl]]$plot, paste0("chain_profile_", safe_cl, ".png"),
                                                min(30, max(7, 0.45 * nrow(pc[[cl]]$totals) * length(ctx$groups) + 3)), 5.5))
            # per contrast: PNG only, lower dpi (classes x contrasts can be many plots)
            pc[[cl]]$ctr_png <- per_ctr(pc[[cl]]$long, pc[[cl]]$stats, function(l, s, ct)
                plot_group_bars_stats(l, s, paste0("Chain profile - ", cl, " - ", ct),
                                      "Summed normalised intensity (mean \u00b1 SE)",
                                      cat_levels = rownames(pc[[cl]]$totals), colors = colors,
                                      x_lab = "Fatty-acyl chain", log_y = TRUE),
                paste0("chain_profile_", safe_cl), min(24, max(6, 0.45 * nrow(pc[[cl]]$totals) * 2 + 3)), 5.5,
                svg = FALSE, dpi = 130)
        }
        pc_stats <- do.call(rbind, lapply(names(pc), function(cl) if (!is.null(pc[[cl]]$stats)) cbind(lipid_class = cl, pc[[cl]]$stats)))
        res$files <- c(res$files, save_stats(pc_stats, "chain_profile_stats.tsv"))
        res$per_class <- pc

        # 5. class ORA per contrast / direction
        ora <- lipid_class_ora_by_contrast(de_res, pre$row_data, ctx$contrasts)
        res$ora <- ora
        if (!is.null(ora)) {
            res$files <- c(res$files, save_tsv(ora, out_ds, "lipid_class_ora.tsv"))
            res$ora_plots <- list()
            for (ct in unique(ora$contrast)) {
                p <- plot_class_ora_contrast(ora[ora$contrast == ct, ], paste0("Lipid class over-representation - ", ct))
                res$ora_plots[[ct]] <- p
                res$files <- c(res$files, save_plot(p, paste0("lipid_class_ora_", gsub("[^A-Za-z0-9]+", "_", ct), ".png"), 10, 6))
            }
        }
        res
    }, error = function(e) { warning("Lipid class analysis v2 failed: ", conditionMessage(e)); NULL })
    if (!is.null(v2)) files <- c(files, unlist(v2$files))

    # ---- Class x sample matrix (log2 totals of normalised intensities) ----
    # Used by the report's "Lipid Families" DE heatmap tab.
    class_matrix <- tryCatch(lipid_class_matrix(pre, log2 = TRUE),
                             error = function(e) NULL)

    list(
        v2             = v2,
        # summary (10_pipeline_summary.R) reads class_res$ora with a padj column
        ora            = if (!is.null(v2$ora)) transform(v2$ora, padj = fdr) else NULL,
        class_matrix   = class_matrix,
        class_comp     = class_comp,
        chain_sat      = chain_sat,
        chain_len      = chain_len,
        chain_profiles = chain_profiles,
        class_ora      = class_ora,
        plots          = plots,
        files          = unique(files)
    )
}
