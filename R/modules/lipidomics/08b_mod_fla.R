# R/modules/lipidomics/08b_mod_fla.R
#
# Functional Lipid Analysis module (LipidOne FLA, Alabed et al. 2026;
# R/domain/lipidomics/09d_fla_indices.R), 2026-10-01.
# Per configured contrast: index statistics (Functional Summary, Radar,
# Dominance, Volcano, Biomarker ranking, Correlation circos, protein network);
# across all groups: Bubble heatmap, PCA, PLS-DA, clustered heatmap.
#
# Config (modes.lipidomics.fla, all optional):
#   enabled: true | scale: linear | lipidone | p_cutoff: 0.05 | lfc_cutoff: 1
#   r_cutoff: 0.85 | top_links: 10 | bubble_top: 10 | reference_group: <group>
#   string_network: true | string_score: 400
#
# Plain ASCII.

mod_lipidomics_fla <- function(pre, config, out_dir) {
    assert_pre_contract(pre, stage = "lipidomics")
    lcfg <- config$modes$lipidomics
    fcfg <- lcfg$fla %||% list()
    if (identical(fcfg$enabled, FALSE)) {
        message("lipidomics FLA: disabled in config -- skipping")
        return(NULL)
    }
    dirs <- create_legacy_output_dirs(out_dir)
    out_qc <- dirs$diagnostic_plots; out_ds <- dirs$datasets
    p_cut  <- fcfg$p_cutoff %||% 0.05
    lfc_cut <- fcfg$lfc_cutoff %||% 1
    files <- character(0)
    sv <- function(p, name, w, h) {
        f <- file.path(out_qc, name)
        ok <- tryCatch({ ggsave_png_svg(f, p, width = w, height = h, dpi = 300); TRUE },
                       error = function(e) { warning("FLA plot ", name, " failed: ", conditionMessage(e)); FALSE })
        if (ok) files <<- c(files, f)
        if (ok) f else NULL
    }

    tb <- tryCatch(fla_index_table(pre, config), error = function(e) {
        warning("FLA index computation failed: ", conditionMessage(e)); NULL })
    if (is.null(tb) || ncol(tb$ix) == 0) return(NULL)
    ix <- tb$ix
    lib <- fla_index_library()
    ix_out <- cbind(sample = rownames(ix), group = tb$condition, ix)
    files <- c(files, save_tsv(ix_out, out_ds, "fla_indices_per_sample.tsv"))
    colors <- unlist(lcfg$effects$colors %||% NULL)
    org <- tryCatch(resolve_kegg_org(lcfg$pathway$organism %||% config$global$organism %||% "hsa"),
                    error = function(e) "hsa")

    # ---- per contrast ----
    by_ctr <- list()
    for (i in seq_len(nrow(tb$contrasts %||% data.frame()))) {
        num <- tb$contrasts$num[i]; den <- tb$contrasts$den[i]; ct <- tb$contrasts$label[i]
        sfx <- paste0("_", lipid_make_contrast_label(ct))
        st <- fla_contrast_stats(ix, tb$condition, num, den)
        if (is.null(st) || !nrow(st)) next
        r <- list(contrast = ct, num = num, den = den, stats = st)
        files <- c(files, save_tsv(st, out_ds, paste0("fla_index_stats", sfx, ".tsv")))
        r$category <- fla_category_summary(st, p_cut)
        files <- c(files, save_tsv(r$category, out_ds, paste0("fla_category_summary", sfx, ".tsv")))
        r$plots <- list(
            summary   = tryCatch(plot_fla_summary(st, num, den), error = function(e) NULL),
            radar     = tryCatch(plot_fla_radar(st, num, den), error = function(e) NULL),
            dominance = tryCatch(plot_fla_dominance(r$category, num, den), error = function(e) NULL),
            volcano   = tryCatch(plot_fla_volcano(st, num, den, lfc_cut, p_cut), error = function(e) NULL))
        if (!is.null(r$plots$summary))   sv(r$plots$summary,   paste0("fla_summary", sfx, ".png"), max(10, 0.38 * nrow(st)), 7)
        if (!is.null(r$plots$radar))     sv(r$plots$radar,     paste0("fla_radar", sfx, ".png"), 10, 10)
        if (!is.null(r$plots$dominance)) sv(r$plots$dominance, paste0("fla_dominance", sfx, ".png"), 8, 5.5)
        if (!is.null(r$plots$volcano))   sv(r$plots$volcano,   paste0("fla_volcano", sfx, ".png"), 13, 5.5)
        # biomarker ranking (p, AUC, Cohen's d)
        bm <- st[order(st$p_value, -st$AUC), c("index", "fun", "p_value", "fdr", "AUC", "higher_in", "cohens_d", "log2FC")]
        r$biomarker <- utils::head(bm, 20)
        # ---- the same "all groups" views, restricted to the two groups ----
        keep <- tb$condition %in% c(num, den)
        ix2 <- ix[keep, , drop = FALSE]; cond2 <- tb$condition[keep]
        ov2 <- tryCatch(fla_group_overview(ix2, cond2, ref = den), error = function(e) NULL)
        if (!is.null(ov2) && nrow(ov2)) {
            # bubble size: the contrast's Welch p (as in the Summary), reference = second group
            ov2$anova_p <- st$p_value[match(ov2$index, st$index)]
            ov2 <- ov2[!is.na(ov2$anova_p), , drop = FALSE]
            r$plots$bubble <- tryCatch(plot_fla_bubble(ov2, fcfg$bubble_top %||% 10, "-log10(Welch p)"),
                                       error = function(e) NULL)
            if (!is.null(r$plots$bubble)) sv(r$plots$bubble, paste0("fla_bubble_heatmap", sfx, ".png"), 9, 9)
        }
        lk2 <- tryCatch(fla_correlation_links(ix2, fcfg$r_cutoff %||% 0.85, fcfg$top_links %||% 10),
                        error = function(e) NULL)
        r$links <- lk2
        if (!is.null(lk2) && nrow(lk2)) {
            files <- c(files, save_tsv(lk2, out_ds, paste0("fla_correlation_links", sfx, ".tsv")))
            fc <- tryCatch(plot_fla_circos_png(lk2, file.path(out_qc, paste0("fla_circos", sfx, ".png")),
                                               sprintf("|r| >= %.2f, top %d pairs within each function, %s + %s samples",
                                                       fcfg$r_cutoff %||% 0.85, nrow(lk2), num, den)),
                           error = function(e) NULL)
            if (!is.null(fc)) { r$circos_png <- fc; files <- c(files, fc) }
        }
        pca2 <- tryCatch(plot_fla_pca(ix2, cond2, colors), error = function(e) NULL)
        if (!is.null(pca2)) { r$plots$pca_scores <- pca2$scores; r$plots$pca_loadings <- pca2$loadings }
        pls2 <- tryCatch(plot_fla_plsda(ix2, cond2), error = function(e) NULL)
        if (!is.null(pls2)) { r$plots$plsda_scores <- pls2$scores; r$plots$plsda_vip <- pls2$vip }
        hm2 <- tryCatch(plot_fla_heatmap_png(ix2, cond2, file.path(out_qc, paste0("fla_heatmap", sfx, ".png")), colors),
                        error = function(e) NULL)
        if (!is.null(hm2)) { r$heatmap_png <- hm2; files <- c(files, hm2) }

        # protein network of the significant indices (STRING, organism genes via KEGG)
        sig <- st[!is.na(st$p_value) & st$p_value < p_cut, , drop = FALSE]
        if (nrow(sig) && !identical(fcfg$string_network, FALSE)) {
            pr <- do.call(rbind, lapply(seq_len(nrow(sig)), function(j)
                data.frame(human = trimws(strsplit(sig$proteins[j], ",")[[1]]), index = sig$index[j],
                           p_value = sig$p_value[j], log2FC = sig$log2FC[j], stringsAsFactors = FALSE)))
            om <- tryCatch(fla_proteins_for_org(pr$human, org), error = function(e) NULL)
            if (!is.null(om) && nrow(om)) {
                pr <- merge(pr, om, by = "human")
                pr <- pr[order(pr$p_value), , drop = FALSE]
                ep <- data.frame(gene_symbol = pr$symbol, index = pr$index, p_value = pr$p_value,
                                 z_score = sign(pr$log2FC) * stats::qnorm(1 - pr$p_value / 2),
                                 activation_state = ifelse(pr$log2FC > 0, "activated", "deactivated"),
                                 stringsAsFactors = FALSE)
                r$proteins <- ep
                files <- c(files, save_tsv(ep, out_ds, paste0("fla_index_proteins", sfx, ".tsv")))
                taxid <- tryCatch(kegg_org_taxid(org), error = function(e) NA)
                if (is.na(taxid)) taxid <- 9606L
                net <- tryCatch(run_enzyme_string_network(unique(ep$gene_symbol), organism = taxid,
                                                          score_threshold = fcfg$string_score %||% 400),
                                error = function(e) NULL)
                if (!is.null(net)) {
                    r$string <- net
                    pn <- tryCatch(plot_enzyme_network(net, ep) +
                                       ggplot2::labs(title = sprintf("Proteins linked to significant indices (%s vs %s)", num, den)),
                                   error = function(e) NULL)
                    if (!is.null(pn)) { r$plots$network <- pn; sv(pn, paste0("fla_protein_network", sfx, ".png"), 10, 9) }
                }
            }
        }
        by_ctr[[ct]] <- r
    }

    # ---- all groups ----
    ov <- tryCatch(fla_group_overview(ix, tb$condition, fcfg$reference_group), error = function(e) NULL)
    res <- list(by_contrast = by_ctr, indices = ix, condition = tb$condition, scale = tb$scale,
                n_lipids = tb$n_lipids, organism = org, overview = ov, plots = list())
    if (!is.null(ov) && nrow(ov)) {
        files <- c(files, save_tsv(ov, out_ds, "fla_group_overview.tsv"))
        res$plots$bubble <- tryCatch(plot_fla_bubble(ov, fcfg$bubble_top %||% 10), error = function(e) NULL)
        if (!is.null(res$plots$bubble))
            sv(res$plots$bubble, "fla_bubble_heatmap.png", max(9, 6 + 0.9 * length(unique(ov$group))), 9)
        # one version per reference group (selectable in the report)
        res$plots$bubble_by_ref <- list()
        for (g in unique(tb$condition)) {
            ovg <- tryCatch(fla_group_overview(ix, tb$condition, ref = g), error = function(e) NULL)
            pg <- if (!is.null(ovg)) tryCatch(plot_fla_bubble(ovg, fcfg$bubble_top %||% 10), error = function(e) NULL)
            if (!is.null(pg)) res$plots$bubble_by_ref[[g]] <- pg
        }
    }
    # correlation circos: all samples, within function (as LipidOne)
    lk <- tryCatch(fla_correlation_links(ix, fcfg$r_cutoff %||% 0.85, fcfg$top_links %||% 10),
                   error = function(e) NULL)
    res$links <- lk
    if (!is.null(lk) && nrow(lk)) {
        files <- c(files, save_tsv(lk, out_ds, "fla_correlation_links.tsv"))
        fc <- tryCatch(plot_fla_circos_png(lk, file.path(out_qc, "fla_circos.png"),
                                           sprintf("|r| >= %.2f, top %d pairs within each function, all samples",
                                                   fcfg$r_cutoff %||% 0.85, nrow(lk))),
                       error = function(e) { warning("FLA circos failed: ", conditionMessage(e)); NULL })
        if (!is.null(fc)) { res$circos_png <- fc; files <- c(files, fc) }
    }
    pca <- tryCatch(plot_fla_pca(ix, tb$condition, colors), error = function(e) NULL)
    if (!is.null(pca)) {
        res$plots$pca_scores <- pca$scores; res$plots$pca_loadings <- pca$loadings
        sv(pca$scores, "fla_pca_scores.png", 7, 6); sv(pca$loadings, "fla_pca_loadings.png", 8, 7)
    }
    pls <- tryCatch(plot_fla_plsda(ix, tb$condition), error = function(e) NULL)
    if (!is.null(pls)) {
        res$plots$plsda_scores <- pls$scores; res$plots$plsda_vip <- pls$vip
        sv(pls$scores, "fla_plsda_scores.png", 7, 6); sv(pls$vip, "fla_plsda_vip.png", 8, 6.5)
    }
    hm <- tryCatch(plot_fla_heatmap_png(ix, tb$condition, file.path(out_qc, "fla_heatmap.png"), colors),
                   error = function(e) { warning("FLA heatmap failed: ", conditionMessage(e)); NULL })
    if (!is.null(hm)) { res$heatmap_png <- hm; files <- c(files, hm) }
    res$files <- unique(files)
    message("lipidomics FLA: ", ncol(ix), " indices (scale: ", tb$scale, "), ", length(by_ctr), " contrast(s)")
    res
}
