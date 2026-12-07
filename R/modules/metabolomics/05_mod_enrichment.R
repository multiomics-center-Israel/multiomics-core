# R/modules/metabolomics/05_mod_enrichment.R
#
# Metabolomics enrichment module: runs QEA, ssGSEA, ORA, and GSEA,
# generates plots, and saves result tables.
#
# Reuses domain: run_metabolomics_qea, run_metabolomics_ssgsea,
#   run_metabolomics_ora, run_metabolomics_gsea,
#   plot_enrichment_barplot, plot_ssgsea_boxplots,
#   plot_gsea_nes_barplot, plot_ora_dotplot


#' Metabolomics enrichment module
#'
#' Runs up to four enrichment methods (each independently optional):
#'   QEA (globaltest), ssGSEA (GSVA), ORA (Fisher), GSEA (fgsea).
#'
#' QEA and ssGSEA are, like ORA/GSEA/RF/PLS-DA, re-run per contrast when
#' `contrast_table` has more than one row (samples restricted to that
#' contrast's two groups) — a single all-groups test would otherwise either
#' conflate every pairwise comparison into one omnibus result (QEA) or
#' silently return no table at all once more than two conditions are present
#' (ssGSEA's Wilcoxon test only supports two groups). With 0 or 1 contrast,
#' behavior is byte-identical to before this parameter existed.
#'
#' @param pre            List from preprocess_metabolomics().
#' @param de_res         DE results (needed by ORA and GSEA; NULL if unavailable).
#' @param config         Full config.
#' @param out_dir        Output directory for this mode.
#' @param contrast_table Optional data.frame with Contrast_name/Numerator/
#'                        Denominator columns (same shape as inputs$contrasts),
#'                        used to drive per-contrast QEA/ssGSEA.
#' @param signals        Optional result of build_mummichog_signal_set()
#'                        (2026-11-18): when given, mummichog runs on this
#'                        all-signals set (Level 1-5 exports) and its own DE,
#'                        instead of the validated main data file.
#' @return list(qea, ssgsea, ora, gsea, plots, files).
mod_metabolomics_enrichment <- function(pre, de_res = NULL, config, out_dir,
                                        contrast_table = NULL, signals = NULL) {
    assert_pre_contract(pre, stage = "metabolomics")

    enr_cfg <- config$modes$metabolomics$enrichment %||% list()

    if (!isTRUE(enr_cfg$run_enrichment)) {
        message("metabolomics enrichment: disabled — skipping")
        return(NULL)
    }

    dirs    <- create_legacy_output_dirs(out_dir)
    out_enr <- dirs$enrichment
    out_ds  <- dirs$datasets

    plots <- list()
    files <- character(0)

    # ---- QEA — per contrast when > 1 contrast is configured ----
    n_ctr_enr <- if (is.null(contrast_table)) 0L else nrow(contrast_table)
    qea_res   <- list()

    qea_pairs <- if (n_ctr_enr >= 1) {
        lapply(seq_len(n_ctr_enr), function(i) list(
            ctr = as.character(contrast_table$Contrast_name[i]),
            num = as.character(contrast_table$Numerator[i]),
            den = as.character(contrast_table$Denominator[i])
        ))
    } else {
        list(list(ctr = "__all__", num = NULL, den = NULL))
    }

    for (p in qea_pairs) {
        ctr            <- p$ctr
        condition_pair <- if (is.null(p$num)) NULL else c(p$num, p$den)

        res <- tryCatch(
            run_metabolomics_qea(pre, config,
                                 contrast       = if (identical(ctr, "__all__")) NULL else ctr,
                                 condition_pair = condition_pair),
            error = function(e) {
                warning("metabolomics QEA (", ctr, ") failed: ", e$message)
                NULL
            }
        )
        if (is.null(res) || is.null(res$table)) {
            message("  QEA (", ctr, "): no results")
            next
        }
        qea_res[[ctr]] <- res

        f_qea <- save_tsv(res$table, out_ds, paste0("enrichment_qea_", ctr, ".tsv"))
        files <- c(files, f_qea)

        ctr_title <- if (identical(ctr, "__all__")) "" else paste0(" — ", ctr)

        f_qea_plot <- file.path(out_enr, paste0("enrichment_qea_barplot_", ctr, ".png"))
        p_qea <- tryCatch({
            pq <- plot_enrichment_barplot(res$table, top_n = 20,
                                           title = paste0("Pathway Enrichment (QEA)", ctr_title))
            if (!is.null(pq)) {
                ggsave_png_svg(f_qea_plot, pq, width = 12, height = 8, dpi = 300)
            }
            pq
        }, error = function(e) {
            warning("QEA barplot failed: ", e$message)
            NULL
        })
        if (!is.null(p_qea)) {
            files <- c(files, f_qea_plot)
            plots[[paste0("qea_barplot_", ctr)]] <- p_qea
        }

        f_qea_loll <- file.path(out_enr, paste0("enrichment_qea_lollipop_", ctr, ".png"))
        p_qea_loll <- tryCatch({
            pl <- plot_qea_lollipop(res$table, top_n = 20)
            if (!is.null(pl)) {
                ggsave_png_svg(f_qea_loll, pl, width = 12, height = 8, dpi = 300)
            }
            pl
        }, error = function(e) NULL)
        if (!is.null(p_qea_loll)) {
            files <- c(files, f_qea_loll)
            plots[[paste0("qea_lollipop_", ctr)]] <- p_qea_loll
        }
    }
    if (length(qea_res) == 0) qea_res <- NULL

    # ---- ssGSEA — scores computed once, significance tested per contrast ----
    # GSVA/ssGSEA scores are computed per sample independently of any group
    # comparison, so the expensive scoring step runs exactly once; only the
    # Wilcoxon significance test (which needs exactly two groups) is redone
    # per contrast pair against the same score matrix.
    ssgsea_base <- tryCatch(
        run_metabolomics_ssgsea(pre, config),
        error = function(e) {
            warning("metabolomics ssGSEA failed: ", e$message)
            NULL
        }
    )

    ssgsea_res <- list()

    if (!is.null(ssgsea_base) && !is.null(ssgsea_base$scores)) {
        ssgsea_pairs <- if (n_ctr_enr >= 1) {
            lapply(seq_len(n_ctr_enr), function(i) list(
                ctr = as.character(contrast_table$Contrast_name[i]),
                num = as.character(contrast_table$Numerator[i]),
                den = as.character(contrast_table$Denominator[i])
            ))
        } else {
            list(list(ctr = "__all__", num = NULL, den = NULL))
        }

        for (p in ssgsea_pairs) {
            ctr            <- p$ctr
            condition_pair <- if (is.null(p$num)) NULL else c(p$num, p$den)

            res <- tryCatch(
                run_metabolomics_ssgsea(pre, config,
                                        condition_pair = condition_pair,
                                        precomputed    = list(scores = ssgsea_base$scores)),
                error = function(e) {
                    warning("metabolomics ssGSEA (", ctr, ") failed: ", e$message)
                    NULL
                }
            )
            if (is.null(res) || is.null(res$table)) {
                message("  ssGSEA (", ctr, "): no results")
                next
            }
            ssgsea_res[[ctr]] <- res

            f_ssgsea <- save_tsv(res$table, out_ds, paste0("enrichment_ssgsea_", ctr, ".tsv"))
            files <- c(files, f_ssgsea)

            ctr_title <- if (identical(ctr, "__all__")) "" else paste0(" — ", ctr)

            f_ssgsea_plot <- file.path(out_enr, paste0("enrichment_ssgsea_barplot_", ctr, ".png"))
            p_ssgsea <- tryCatch({
                ps <- plot_enrichment_barplot(res$table, top_n = 20,
                                               title = paste0("ssGSEA Pathway Enrichment", ctr_title))
                if (!is.null(ps)) {
                    ggsave_png_svg(f_ssgsea_plot, ps, width = 12, height = 8, dpi = 300)
                }
                ps
            }, error = function(e) {
                warning("ssGSEA barplot failed: ", e$message)
                NULL
            })
            if (!is.null(p_ssgsea)) {
                files <- c(files, f_ssgsea_plot)
                plots[[paste0("ssgsea_barplot_", ctr)]] <- p_ssgsea
            }

            # ssGSEA boxplots, restricted to this contrast's two groups
            if (!is.null(res$scores) && any(res$table$significant, na.rm = TRUE)) {
                sample_col <- config$modes$metabolomics$effects$samples %||% "sample_id"
                cond_col <- enr_cfg$condition_column %||%
                            config$modes$metabolomics$de$condition_column %||%
                            config$modes$metabolomics$effects$color %||% "sample_type"
                conditions_all <- factor(pre$meta[[cond_col]][
                    match(colnames(res$scores), pre$meta[[sample_col]])
                ])
                keep_cols <- if (is.null(condition_pair)) {
                    rep(TRUE, length(conditions_all))
                } else {
                    as.character(conditions_all) %in% condition_pair
                }
                conditions <- droplevels(conditions_all[keep_cols])
                scores_box <- res$scores[, keep_cols, drop = FALSE]

                f_box <- file.path(out_enr, paste0("enrichment_ssgsea_boxplots_", ctr, ".png"))
                p_box <- tryCatch({
                    n_sig <- sum(res$table$significant, na.rm = TRUE)
                    plot_h <- max(6, ceiling(min(n_sig, 12) / 3) * 3.5)
                    pb <- plot_ssgsea_boxplots(scores_box, conditions, res$table)
                    if (!is.null(pb)) {
                        ggsave_png_svg(f_box, pb, width = 12, height = plot_h,
                                         dpi = 300)
                    }
                    pb
                }, error = function(e) {
                    warning("ssGSEA boxplots failed: ", e$message)
                    NULL
                })
                if (!is.null(p_box)) {
                    files <- c(files, f_box)
                    plots[[paste0("ssgsea_boxplots_", ctr)]] <- p_box
                }
            }

            f_ssgsea_loll <- file.path(out_enr, paste0("enrichment_ssgsea_lollipop_", ctr, ".png"))
            p_ssgsea_loll <- tryCatch({
                pl <- plot_ssgsea_lollipop(res$table, top_n = 20)
                if (!is.null(pl)) {
                    ggsave_png_svg(f_ssgsea_loll, pl, width = 12, height = 8, dpi = 300)
                }
                pl
            }, error = function(e) NULL)
            if (!is.null(p_ssgsea_loll)) {
                files <- c(files, f_ssgsea_loll)
                plots[[paste0("ssgsea_lollipop_", ctr)]] <- p_ssgsea_loll
            }
        }
    }
    if (length(ssgsea_res) == 0) ssgsea_res <- NULL

    # ---- ORA — per contrast ----
    de_contrasts <- if (!is.null(de_res$de_tables)) names(de_res$de_tables) else character(0)
    message("metabolomics enrichment: ", length(de_contrasts), " contrast(s) found: ",
            paste(de_contrasts, collapse = ", "))
    ora_res  <- list()

    for (ctr in de_contrasts) {
        # Pass only this contrast's table so the domain function cannot fall
        # back to a different contrast.
        de_res_ctr <- de_res
        de_res_ctr$de_tables <- de_res$de_tables[ctr]

        res <- tryCatch(
            run_metabolomics_ora(pre, de_res_ctr, config, contrast = ctr),
            error = function(e) {
                warning("metabolomics ORA (", ctr, ") failed: ", e$message)
                NULL
            }
        )
        if (is.null(res) || is.null(res$table)) {
            message("  ORA (", ctr, "): no results (no significant features or mapping failed)")
            next
        }
        ora_res[[ctr]] <- res

        f_ora <- save_tsv(res$table, out_ds,
                          paste0("enrichment_ora_", ctr, ".tsv"))
        files <- c(files, f_ora)

        p_dot <- tryCatch({
            po <- plot_ora_dotplot(res$table, top_n = 20,
                                    title = paste0("ORA — ", ctr))
            if (!is.null(po))
                ggsave_png_svg(file.path(out_enr,
                    paste0("enrichment_ora_dotplot_", ctr, ".png")),
                    po, width = 12, height = 8, dpi = 300)
            po
        }, error = function(e) NULL)
        if (!is.null(p_dot)) {
            files  <- c(files, file.path(out_enr,
                paste0("enrichment_ora_dotplot_", ctr, ".png")))
            plots[[paste0("ora_dotplot_", ctr)]] <- p_dot
        }

        p_bar <- tryCatch({
            pb <- plot_enrichment_barplot(res$table, top_n = 20,
                                           title = paste0("ORA — ", ctr))
            if (!is.null(pb))
                ggsave_png_svg(file.path(out_enr,
                    paste0("enrichment_ora_barplot_", ctr, ".png")),
                    pb, width = 12, height = 8, dpi = 300)
            pb
        }, error = function(e) NULL)
        if (!is.null(p_bar)) {
            files  <- c(files, file.path(out_enr,
                paste0("enrichment_ora_barplot_", ctr, ".png")))
            plots[[paste0("ora_barplot_", ctr)]] <- p_bar
        }
    }
    if (length(ora_res) == 0) ora_res <- NULL

    # ---- GSEA — per contrast ----
    gsea_res <- list()

    for (ctr in de_contrasts) {
        de_res_ctr <- de_res
        de_res_ctr$de_tables <- de_res$de_tables[ctr]

        res <- tryCatch(
            run_metabolomics_gsea(pre, de_res_ctr, config, contrast = ctr),
            error = function(e) {
                warning("metabolomics GSEA (", ctr, ") failed: ", e$message)
                NULL
            }
        )
        if (is.null(res) || is.null(res$table)) {
            message("  GSEA (", ctr, "): no results (too few mapped features or fgsea failed)")
            next
        }
        gsea_res[[ctr]] <- res

        f_gsea <- save_tsv(res$table, out_ds,
                           paste0("enrichment_gsea_", ctr, ".tsv"))
        files <- c(files, f_gsea)

        p_nes <- tryCatch({
            pg <- plot_gsea_nes_barplot(res$table, top_n = 20,
                                         title = paste0("GSEA NES — ", ctr))
            if (!is.null(pg))
                ggsave_png_svg(file.path(out_enr,
                    paste0("enrichment_gsea_nes_", ctr, ".png")),
                    pg, width = 12, height = 8, dpi = 300)
            pg
        }, error = function(e) NULL)
        if (!is.null(p_nes)) {
            files  <- c(files, file.path(out_enr,
                paste0("enrichment_gsea_nes_", ctr, ".png")))
            plots[[paste0("gsea_nes_", ctr)]] <- p_nes
        }

        p_bar <- tryCatch({
            pb <- plot_enrichment_barplot(res$table, top_n = 20,
                                           title = paste0("GSEA — ", ctr))
            if (!is.null(pb))
                ggsave_png_svg(file.path(out_enr,
                    paste0("enrichment_gsea_barplot_", ctr, ".png")),
                    pb, width = 12, height = 8, dpi = 300)
            pb
        }, error = function(e) NULL)
        if (!is.null(p_bar)) {
            files  <- c(files, file.path(out_enr,
                paste0("enrichment_gsea_barplot_", ctr, ".png")))
            plots[[paste0("gsea_barplot_", ctr)]] <- p_bar
        }
    }
    if (length(gsea_res) == 0) gsea_res <- NULL

    # ---- Mummichog — per contrast ----
    mummichog_res <- NULL
    mummi_cfg <- enr_cfg$mummichog %||% list()
    if (isTRUE(mummi_cfg$enabled)) {
        mummi_by_contrast <- list()

        # 2026-11-18: all-signals input (Level 1-5 files) when configured
        use_signals <- !is.null(signals) && !is.null(signals$de_res) && !is.null(signals$pre)
        pre_m   <- if (use_signals) signals$pre    else pre
        de_m    <- if (use_signals) signals$de_res else de_res
        m_ctrs  <- if (use_signals && !is.null(de_m$de_tables))
                       names(de_m$de_tables) else de_contrasts
        if (use_signals)
            message("mummichog: using all-signals set (", nrow(pre_m$expr_work),
                    " signals from ", length(signals$files), " file(s)) instead of the main data file")

        for (ctr in if (length(m_ctrs) > 0) m_ctrs else "__all__") {
            # Build a single-contrast de_res so run_mummichog_all uses only
            # the features significant in this comparison.
            if (ctr == "__all__") {
                de_res_ctr <- de_m
                ctr_label  <- "all"
            } else {
                de_res_ctr <- de_m
                de_res_ctr$de_tables <- de_m$de_tables[ctr]
                ctr_label  <- ctr
            }

            out_mummi_ctr <- file.path(out_dir, "mummichog_enrichment",
                                       gsub("[^A-Za-z0-9_.-]", "_", ctr_label))

            ctr_out <- tryCatch({
                mummi_out <- run_mummichog_all(pre_m, de_res_ctr, config, out_dir)
                if (!is.null(mummi_out) && length(mummi_out$results) > 0) {
                    dir.create(out_mummi_ctr, recursive = TRUE, showWarnings = FALSE)

                    for (run_label in names(mummi_out$results)) {
                        run_res <- mummi_out$results[[run_label]]
                        if (is.null(run_res)) next

                        if (!is.list(run_res) || "table" %in% names(run_res)) {
                            run_res <- list(mummichog = run_res$table %||% run_res,
                                            gsea = NULL, integrated = NULL)
                        }

                        for (slot_name in c("mummichog", "gsea", "integrated")) {
                            tbl <- run_res[[slot_name]]
                            if (is.null(tbl) || !is.data.frame(tbl) || nrow(tbl) == 0) next

                            tsv_name <- paste0("mummichog_", ctr_label, "_",
                                               run_label, "_", slot_name, ".tsv")
                            files <- c(files, save_tsv(tbl, out_mummi_ctr, tsv_name))

                            # plot keys include contrast so template can look them up
                            plot_key_bar  <- paste0("mummichog_", ctr_label, "_",
                                                    run_label, "_", slot_name, "_barplot")
                            plot_key_loll <- paste0("mummichog_", ctr_label, "_",
                                                    run_label, "_", slot_name, "_lollipop")
                            title_str <- paste0("Mummichog (", toupper(slot_name),
                                                ") — ", run_label, " [", ctr_label, "]")

                            p_bar <- tryCatch({
                                pb <- plot_mummichog_barplot(tbl, top_n = 20, title = title_str)
                                if (!is.null(pb)) {
                                    ggsave_png_svg(file.path(out_mummi_ctr,
                                        paste0(plot_key_bar, ".png")),
                                        pb, width = 12, height = 8, dpi = 300)
                                    files <- c(files, file.path(out_mummi_ctr,
                                        paste0(plot_key_bar, ".png")))
                                }
                                pb
                            }, error = function(e) NULL)
                            if (!is.null(p_bar)) plots[[plot_key_bar]] <- p_bar

                            p_loll <- tryCatch({
                                pl <- plot_mummichog_lollipop(tbl, top_n = 20, title = title_str)
                                if (!is.null(pl)) {
                                    ggsave_png_svg(file.path(out_mummi_ctr,
                                        paste0(plot_key_loll, ".png")),
                                        pl, width = 12, height = 8, dpi = 300)
                                    files <- c(files, file.path(out_mummi_ctr,
                                        paste0(plot_key_loll, ".png")))
                                }
                                pl
                            }, error = function(e) NULL)
                            if (!is.null(p_loll)) plots[[plot_key_loll]] <- p_loll
                        }

                        # 2026-11-18: per-contrast copy of the signal ->
                        # compound matching table (incl. Level column); the
                        # engine's own CSV is overwritten by each contrast.
                        cm <- run_res$compound_matches
                        if (is.data.frame(cm) && nrow(cm) > 0)
                            files <- c(files, save_tsv(cm, out_mummi_ctr,
                                paste0("mummichog_", ctr_label, "_", run_label,
                                       "_compound_matches.tsv")))
                    }
                }
                mummi_out
            }, error = function(e) {
                warning("mummichog (", ctr_label, ") failed: ", e$message)
                NULL
            })

            if (!is.null(ctr_out)) mummi_by_contrast[[ctr_label]] <- ctr_out
        }

        mummichog_res <- if (length(mummi_by_contrast) > 0) mummi_by_contrast else NULL
        if (!is.null(mummichog_res) && use_signals)
            attr(mummichog_res, "signals_info") <- list(
                files      = signals$files,
                n_signals  = signals$n_signals,
                n_filtered = signals$n_filtered,
                n_by_level = signals$n_by_level)
    }

    list(
        qea       = qea_res,
        ssgsea    = ssgsea_res,
        ora       = ora_res,
        gsea      = gsea_res,
        mummichog = mummichog_res,
        plots     = plots,
        files     = unique(files)
    )
}
