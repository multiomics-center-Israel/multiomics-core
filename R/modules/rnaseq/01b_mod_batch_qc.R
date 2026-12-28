#' RNA-seq QC plots of the batch-corrected matrices
#'
#' The "after" side of the before/after comparison. The "before" side is the
#' established QC output of [mod_rnaseq_qc_pre()] and [mod_rnaseq_qc_post()],
#' which this module does not touch. It draws, for the batch-corrected copies
#' ([compute_rna_batch_correction()]):
#'
#'   * every sample-structure plot of the QC matrix, by the same code as the
#'     originals ([draw_rna_sample_structure_plots()]), under the same names
#'     plus `_batch_corr_<method>`, with titles that say batch-corrected.
#'     Where a plot shows a variance-ranked subset of the genes, the subset
#'     is the one chosen in the uncorrected matrix, so each before/after pair
#'     shows the same genes. The one exception is a chosen gene that the
#'     plotting method cannot draw from the corrected matrix (e.g. it has no
#'     variance left): it is left out, not replaced, and the run warns with
#'     the number of such genes;
#'   * the top-DE heatmap of the analysis matrix
#'     ([draw_rna_top_de_heatmap()]), same suffix;
#'   * `PCA_batch_before_after.png`: PC1 vs PC2 before and after, coloured by
#'     the group the correction kept, by the primary colour column when that
#'     is another one, and by each batch column. This panel is
#'     the before/after PCA comparison: both sides are fitted on the same
#'     genes. The standalone PCA files above are each fitted on the genes
#'     usable in their own matrix, so the report does not pair them.
#'
#' Nothing is drawn unless `batch_corrected$ran` records that a correction ran
#' -- the runtime evidence, not the config that requested it. Plots of this
#' module left by an earlier run are removed first either way, so they never
#' outlive their correction.
#'
#' @param pre List returned by `preprocess_rna()` (the uncorrected matrices).
#' @param batch_corrected Output of [compute_rna_batch_correction()].
#' @param de_res DE results list from `mod_rnaseq_de()`.
#' @param config Full config list.
#' @param out_dir RNA output directory.
#' @return Paths of the written plots, or `character(0)` when no correction ran.
mod_rnaseq_batch_qc <- function(pre, batch_corrected, de_res, config, out_dir) {
    out_qc <- create_legacy_output_dirs(out_dir, create = TRUE)$diagnostic_plots
    stale <- c(
        list.files(out_qc, pattern = "_batch_corr_(limma|combat)\\.(png|html)$",
                   full.names = TRUE),
        file.path(out_qc, "PCA_batch_before_after.png")
    )
    stale <- stale[file.exists(stale)]
    if (length(stale) > 0) file.remove(stale)

    if (!isTRUE(batch_corrected$ran)) {
        message("[mod_rnaseq_batch_qc] No batch correction ran -- no batch-corrected QC plots.")
        return(character(0))
    }

    assert_pre_contract(pre, stage = "rna")
    cfg <- with_rna_sample_col(config$modes$rna)
    validate_effects_config(cfg$effects)
    meta <- pre$meta
    rec <- batch_corrected$record
    suffix <- paste0("_batch_corr_", rec$method)
    title_tag <- rna_batch_title_tag(rec$method)

    # The uncorrected QC matrix is the reference: the variance-ranked gene
    # subsets (top-variable-gene PCAs, expression heatmaps) are chosen there,
    # as for the uncorrected plots, so each pair shows the same genes.
    qc_before <- rna_qc_expr(pre, cfg$qc)
    files <- draw_rna_sample_structure_plots(
        batch_corrected$qc_expr, meta, cfg, out_qc,
        stage = "rna", suffix = suffix, title_tag = title_tag,
        reference = qc_before
    )$files

    # Top-DE heatmap, when the DE summary can be built (as in mod_rnaseq_qc_post).
    sumdf <- rna_batch_qc_summary_df(de_res, cfg)
    if (!is.null(sumdf)) {
        files <- c(files, draw_rna_top_de_heatmap(
            batch_corrected$expr_work, meta, sumdf, cfg,
            out_file = file.path(out_qc, sprintf("heatmap_top_DE%s.png", suffix)),
            title_tag = title_tag
        ))
    }

    files <- c(files, draw_rna_batch_pca_panel(
        before     = qc_before,
        after      = batch_corrected$qc_expr,
        meta       = meta,
        cfg        = cfg,
        group_col  = rec$group_col,
        batch_cols = strsplit(rec$batch_cols, ";", fixed = TRUE)[[1]],
        method     = rec$method,
        out_file   = file.path(out_qc, "PCA_batch_before_after.png")
    ))

    # Only what is on disk: the target tracks these paths as files, and a
    # plot whose device or widget could not be saved is not one of them.
    files <- unique(files)
    files[file.exists(files)]
}

#' Sample-structure QC objects of the batch-corrected values
#'
#' The batch-corrected counterparts of the objects [mod_rnaseq_qc_pre()]
#' returns for the Shiny payload, in the same shape (`norm_log_counts_pca`,
#' `pca_scores`, `plots$pca_3d`, `plots$dist_heatmap`), built by the same calls
#' ([qc_pca_scatter()] with the primary colour, [qc_pca_3d()],
#' [build_rna_dist_heatmap()]) on the corrected QC matrix
#' (`batch_corrected$qc_expr`, the QC matrix of [rna_qc_expr()] corrected with
#' the analysis matrix). The 3D PCA and the distance heatmap are built only
#' when their uncorrected side was, so the same sample-count limits apply.
#'
#' [select_rna_canonical()] makes this the payload's `pca_*` and `samples_hm`
#' when the corrected values are canonical; [mod_rnaseq_batch_qc_payload()]
#' pairs it with the uncorrected side either way. No file is written. Nothing
#' here is random.
#'
#' @param pre List returned by `preprocess_rna()` (for the metadata).
#' @param batch_corrected Output of [compute_rna_batch_correction()].
#' @param config Full config list.
#' @param qc_pre_obj Output of [mod_rnaseq_qc_pre()] (the uncorrected side).
#' @return The list, or `NULL` when no correction ran.
mod_rnaseq_qc_corrected <- function(pre, batch_corrected, config, qc_pre_obj) {
    if (!isTRUE(batch_corrected$ran)) return(NULL)

    cfg <- with_rna_sample_col(config$modes$rna)
    meta <- pre$meta
    qc_expr <- batch_corrected$qc_expr
    title_tag <- rna_batch_title_tag(batch_corrected$record$method)

    # The primary colour, as mod_rnaseq_qc_pre() uses for the canonical PCA.
    primary_cfg <- cfg
    primary_cfg$effects$color <- rna_qc_color_values(cfg)[1]
    pca <- qc_pca_scatter(qc_expr, meta, primary_cfg, pcs = c(1, 2))

    list(
        norm_log_counts_pca = attr(pca, "pca_result"),
        pca_scores = assert_pca_scores(attr(pca, "scores"), context = "rnaseq QC (batch-corrected)"),
        plots = list(
            pca_3d = if (!is.null(qc_pre_obj$plots$pca_3d)) {
                qc_pca_3d(qc_expr, meta, primary_cfg,
                          title = sprintf("3D PCA — %s", title_tag))
            },
            dist_heatmap = if (!is.null(qc_pre_obj$plots$dist_heatmap)) {
                build_rna_dist_heatmap(qc_expr, meta, cfg, title_tag = title_tag)
            }
        )
    )
}

#' Before/after batch-correction QC figures for the Shiny payload
#'
#' The objects behind the report's "Batch Correction" section, for
#' `payload$batch_qc` ([new_batch_qc_payload()]):
#'
#'   * `pca`: the plots of `PCA_batch_before_after.png`, from
#'     [build_rna_batch_pca_panels()] with the labels of
#'     [rna_batch_pca_panel_columns()];
#'   * `samples_hm`: the sample distance heatmaps of [mod_rnaseq_qc_pre()]
#'     (uncorrected) and [mod_rnaseq_qc_corrected()] (corrected);
#'   * `top_de_hm`: the top-DE heatmap. The uncorrected side is the one
#'     [mod_rnaseq_qc_post()] built; the corrected side comes from
#'     [build_rna_top_de_heatmap()] on the corrected analysis matrix;
#'   * the side the payload's canonical keys do not hold, as in proteomics.
#'     When the corrected values are canonical (`batch_corrected$canonical`),
#'     the payload's `expr_norm`, `pca_*` and `samples_hm` are corrected:
#'     `qc_keys_corrected` is `TRUE`, `uncorrected` holds the uncorrected
#'     `pca_object`, `pca_3d` and `expr_norm` (`pre$expr_work`), and the
#'     entries of `corrected` are `NULL`. Otherwise `qc_keys_corrected` is
#'     `FALSE` and `corrected` holds the corrected ones ([mod_rnaseq_qc_corrected()]
#'     and the corrected analysis matrix). No matrix is stored twice.
#'
#' The corrected figures are built by the same functions, from the same
#' inputs, as the PNGs written by [mod_rnaseq_batch_qc()]; that target writes
#' files only, so its objects cannot be read back. Nothing here is random.
#'
#' Nothing is built unless `batch_corrected$ran` records that a correction
#' ran -- the runtime evidence, not the config that requested it.
#'
#' @param pre List returned by `preprocess_rna()` (the uncorrected matrices).
#' @param batch_corrected Output of [compute_rna_batch_correction()].
#' @param de_res DE results list from `mod_rnaseq_de()`.
#' @param config Full config list.
#' @param qc_pre_obj Output of [mod_rnaseq_qc_pre()].
#' @param qc_post_obj Output of [mod_rnaseq_qc_post()].
#' @param qc_corrected_obj Output of [mod_rnaseq_qc_corrected()].
#' @return The `batch_qc` list, or `NULL` when no correction ran.
mod_rnaseq_batch_qc_payload <- function(pre, batch_corrected, de_res, config,
                                        qc_pre_obj, qc_post_obj, qc_corrected_obj) {
    if (!isTRUE(batch_corrected$ran)) return(NULL)

    assert_pre_contract(pre, stage = "rna")
    cfg <- with_rna_sample_col(config$modes$rna)
    meta <- pre$meta
    rec <- batch_corrected$record
    batch_cols <- strsplit(rec$batch_cols, ";", fixed = TRUE)[[1]]
    title_tag <- rna_batch_title_tag(rec$method)

    pca_panels <- build_rna_batch_pca_panels(
        before     = rna_qc_expr(pre, cfg$qc),
        after      = batch_corrected$qc_expr,
        meta       = meta,
        cfg        = cfg,
        group_col  = rec$group_col,
        batch_cols = batch_cols,
        method     = rec$method
    )

    top_before <- qc_post_obj$plots$top_de_heatmap
    sumdf <- rna_batch_qc_summary_df(de_res, cfg)
    top_after <- if (!is.null(top_before) && !is.null(sumdf)) {
        build_rna_top_de_heatmap(batch_corrected$expr_work, meta, sumdf, cfg,
                                 title_tag = title_tag)
    }

    side <- function(qc_obj, expr_norm) {
        list(pca_object = qc_obj$norm_log_counts_pca, pca_3d = qc_obj$plots$pca_3d,
             expr_norm = expr_norm)
    }
    canonical <- isTRUE(batch_corrected$canonical)

    new_batch_qc_payload(
        method            = rec$method,
        batch_cols        = batch_cols,
        group_col         = rec$group_col,
        # Whether the payload's expr_norm, pca_* and samples_hm are the corrected
        # side: the same decision select_rna_canonical() applies to them.
        qc_keys_corrected = canonical,
        de                = rna_de_batch_treatment(de_res),
        pca_panels        = pca_panels,
        pca_columns       = rna_batch_pca_panel_columns(cfg, rec$group_col, batch_cols),
        samples_hm        = list(uncorrected = qc_pre_obj$plots$dist_heatmap,
                                 corrected   = qc_corrected_obj$plots$dist_heatmap),
        top_de_hm         = list(uncorrected = top_before, corrected = top_after),
        corrected         = if (!canonical) side(qc_corrected_obj, batch_corrected$expr_work),
        uncorrected       = if (canonical) side(qc_pre_obj, pre$expr_work)
    )
}

#' Title tag of the batch-corrected RNA QC plots
#'
#' @param method Correction method that ran.
#' @return A single string, e.g. `"batch-corrected (limma)"`.
#' @examples
#' rna_batch_title_tag("combat")  # "batch-corrected (combat)"
rna_batch_title_tag <- function(method) {
    sprintf("batch-corrected (%s)", method)
}

#' DE summary table for the batch-corrected top-DE heatmap
#'
#' @param de_res DE results list from `mod_rnaseq_de()`.
#' @param cfg The `config$modes$rna` list.
#' @return `de_res$summary_df`, else the table built from `de_res$tables`, or
#'   `NULL` when it cannot be built.
rna_batch_qc_summary_df <- function(de_res, cfg) {
    de_res$summary_df %||%
        tryCatch(build_rnaseq_summary_df(de_res$tables, cfg$de), error = function(e) NULL)
}

#' Colour columns of the before/after PCA panel
#'
#' The group that the correction kept comes first and is the only one
#' labelled as kept. The report's primary colour column (`effects$color`) is
#' shown as well when it is a different column, under its own name.
#'
#' @param cfg The `config$modes$rna` list.
#' @param group_col The group column recorded by the correction.
#' @param batch_cols Batch column(s) that were corrected for.
#' @return A data.frame with `column` and `label` (the text used in the panel
#'   titles), one row per panel row.
#' @examples
#' rna_batch_pca_panel_columns(list(effects = list(color = "Tissue")),
#'                             "Condition", "Batch")
rna_batch_pca_panel_columns <- function(cfg, group_col, batch_cols) {
    columns <- unique(c(group_col, rna_qc_color_values(cfg)[1], batch_cols))
    data.frame(
        column = columns,
        label  = ifelse(columns == group_col,
                        paste0(columns, " (group kept by the correction)"),
                        ifelse(columns %in% batch_cols,
                               paste0(columns, " (batch)"), columns)),
        stringsAsFactors = FALSE
    )
}

#' Genes that both PCA matrices keep
#'
#' `compute_pca_scores()` drops, per matrix, features with fewer than two
#' finite values or zero variance. Run separately on the uncorrected and the
#' corrected matrix, that rule could keep different genes on each side, and
#' the comparison would no longer differ only in the correction. This applies
#' the same rule to both and keeps the genes that pass in both.
#'
#' @param before,after Numeric matrices, genes x samples, with row names.
#' @return Character vector of gene IDs, in the row order of `before`.
#' @examples
#' m <- matrix(c(1, 2, 3, 5, 5, 5), nrow = 2, byrow = TRUE,
#'             dimnames = list(c("g1", "g2"), c("S1", "S2", "S3")))
#' rna_shared_pca_features(m, m)  # "g1" -- g2 has zero variance
rna_shared_pca_features <- function(before, after) {
    ids <- intersect(rownames(before), rownames(after))
    ids[rna_pca_usable_rows(before[ids, , drop = FALSE]) &
        rna_pca_usable_rows(after[ids, , drop = FALSE])]
}

#' Before/after PCA panel, by kept group and by batch
#'
#' One row per colour column ([rna_batch_pca_panel_columns()]), uncorrected on
#' the left and batch-corrected on the right. It is a visual check of the two
#' questions a correction raises -- does the batch structure fade, does the
#' separation of the kept group remain -- not a test of either.
#'
#' Both sides use the same genes and samples
#' ([rna_shared_pca_features()]), so they differ only in the correction. The
#' two PCAs are still fitted independently: the same genes do not make the
#' axes the same, and positions are not comparable between left and right.
#'
#' Every plot carries, as its subtitle, the number of genes the PCA was
#' fitted on ([rna_batch_pca_gene_label()]): the shared genes, not a fixed
#' top-N, so its variance percentages differ from those of the top-N PCAs in
#' the main PCA section.
#'
#' @param before,after The QC matrix before and after correction.
#' @param meta Sample metadata.
#' @param cfg The `config$modes$rna` list.
#' @param group_col The group column the correction kept (from its record).
#' @param batch_cols Batch column(s) that were corrected for.
#' @param method Correction method that ran, for the panel titles.
#' @param out_file PNG path.
#' @return `out_file`.
draw_rna_batch_pca_panel <- function(before, after, meta, cfg, group_col, batch_cols,
                                     method, out_file) {
    panels <- build_rna_batch_pca_panels(before, after, meta, cfg, group_col,
                                         batch_cols, method)
    combined <- patchwork::wrap_plots(panels, ncol = 2)
    ggplot2::ggsave(out_file, plot = combined, width = 12, height = 5 * length(panels) / 2)
    out_file
}

#' Plots of the before/after PCA panel
#'
#' The plots [draw_rna_batch_pca_panel()] lays out, two per colour column
#' (uncorrected, then batch-corrected), each fitted on the genes shared by
#' both matrices ([rna_shared_pca_features()]).
#'
#' @inheritParams draw_rna_batch_pca_panel
#' @return A list of ggplot objects, uncorrected and corrected alternating.
build_rna_batch_pca_panels <- function(before, after, meta, cfg, group_col, batch_cols,
                                       method) {
    if (!setequal(colnames(before), colnames(after))) {
        stop("[batch_correction] Before/after PCA: the uncorrected and the corrected QC ",
             "matrix hold different samples.", call. = FALSE)
    }
    ids <- rna_shared_pca_features(before, after)
    before <- before[ids, , drop = FALSE]
    after  <- after[ids, colnames(before), drop = FALSE]
    gene_label <- rna_batch_pca_gene_label(length(ids))

    panel_cols <- rna_batch_pca_panel_columns(cfg, group_col, batch_cols)
    # A numeric label (e.g. pair 1, 2, 3) would get a colour gradient; the
    # kept group and the batches are categories.
    for (col in c(group_col, batch_cols)) meta[[col]] <- factor(as.character(meta[[col]]))

    panels <- list()
    for (i in seq_len(nrow(panel_cols))) {
        col <- panel_cols$column[i]
        panel_cfg <- cfg
        panel_cfg$effects$color <- col
        # Colour and shape may not be the same column.
        if (col %in% as.character(unlist(panel_cfg$effects$shape))) {
            panel_cfg$effects$shape <- NULL
        }
        panels <- c(panels, list(
            qc_pca_scatter(before, meta, panel_cfg, pcs = c(1, 2)) +
                ggplot2::ggtitle(sprintf("Uncorrected — by %s", panel_cols$label[i]),
                                 subtitle = gene_label),
            qc_pca_scatter(after, meta, panel_cfg, pcs = c(1, 2)) +
                ggplot2::ggtitle(sprintf("Batch-corrected (%s) — by %s", method,
                                         panel_cols$label[i]),
                                 subtitle = gene_label)
        ))
    }
    panels
}

#' Subtitle naming the genes a before/after PCA was fitted on
#'
#' @param n_genes Number of genes the PCA used.
#' @return A single string, e.g. `"PCA on 1,234 genes"`.
#' @examples
#' rna_batch_pca_gene_label(1234)  # "PCA on 1,234 genes"
#' rna_batch_pca_gene_label(1)     # "PCA on 1 gene"
rna_batch_pca_gene_label <- function(n_genes) {
    sprintf("PCA on %s %s", format(n_genes, big.mark = ",", scientific = FALSE),
            if (n_genes == 1) "gene" else "genes")
}
