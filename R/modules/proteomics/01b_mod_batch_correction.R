#' Module wrapper: Proteomics batch correction
#'
#' Thin orchestration layer over `correct_batch_proteomics()`
#' (R/domain/proteomics/04b_batch_correction.R). Returns the (possibly
#' corrected) `pre` object so downstream DE / QC / clustering consume the
#' corrected matrices. No file I/O here.
#'
#' @param pre Output of `preprocess_proteomics()`.
#' @param config Full pipeline config.
#' @param verbose Logical; emit a status message when active.
#' @return The `pre` list, unchanged when batch correction is disabled.
mod_proteomics_batch_correction <- function(pre, config, verbose = FALSE) {
  assert_pre_contract(pre, stage = "proteomics")

  bc <- config$modes$proteomics$batch_correction %||% list()
  method <- bc$method %||% "none"
  enabled <- bc$enabled %||% (!identical(method, "none"))

  if (!isTRUE(enabled) || identical(method, "none")) {
    if (isTRUE(verbose)) {
      message("[mod_proteomics_batch_correction] Disabled. Passing pre through unchanged.")
    }
    return(pre)
  }

  if (isTRUE(verbose)) {
    message(sprintf("[mod_proteomics_batch_correction] Running '%s' correction.", method))
  }
  correct_batch_proteomics(pre, config)
}


#' Before/after batch-correction PCA diagnostic
#'
#' Draws one PNG with four PC1-vs-PC2 panels: uncorrected and batch-corrected,
#' each coloured by condition (`effects.color`) and by the batch column. It is a
#' visual check of the two questions a correction raises -- does the batch
#' structure fade, does the condition separation remain -- not a test of either.
#' PCA is fitted separately on each side, so axes are not comparable across
#' panels.
#'
#' The two sides differ only in the correction. `pre_raw` is the input that
#' `correct_batch_proteomics()` was fitted on, so both matrices hold the same
#' samples and the same imputation draw; the feature set is fixed by
#' [select_shared_pca_features()] so neither PCA drops a protein the other keeps.
#' The plots come from [build_proteomics_batch_pca_panels()].
#'
#' Nothing is drawn unless `pre$batch_corrected` records that a correction ran
#' -- the runtime evidence, not the config that requested it. The PNG is removed
#' first either way, so a panel from an earlier run never outlives its
#' correction.
#'
#' @param pre_raw `pre` before batch correction (the `prot_pre_raw` target).
#' @param pre `pre` after [mod_proteomics_batch_correction()].
#' @param config Full pipeline config.
#' @param out_dir Proteomics output directory.
#' @return Path of the written PNG, or `character(0)` when no correction ran.
mod_proteomics_batch_pca <- function(pre_raw, pre, config, out_dir) {
  out_qc <- create_legacy_output_dirs(out_dir)$diagnostic_plots
  f_out <- file.path(out_qc, "PCA_batch_before_after.png")
  if (file.exists(f_out)) file.remove(f_out)

  if (!isTRUE(pre$batch_corrected)) {
    message("[mod_proteomics_batch_pca] No batch correction ran -- no before/after PCA.")
    return(character(0))
  }

  panels <- build_proteomics_batch_pca_panels(pre_raw, pre, config$modes$proteomics)
  combined <- patchwork::wrap_plots(panels, ncol = 2)
  ggplot2::ggsave(f_out, plot = combined, width = 12, height = 10)
  f_out
}


#' Colour columns of the before/after PCA panel
#'
#' Condition (`effects.color`) first, then the batch column. The labels are the
#' column names: the correction leaves no record of a group it kept (proBatch
#' keeps none), so neither row is labelled as one.
#'
#' @param cfg The `config$modes$proteomics` list.
#' @param batch_col Batch column that was corrected for.
#' @return A data.frame with `column` and `label` (the text used in the panel
#'   titles), one row per panel row.
#' @examples
#' proteomics_batch_pca_panel_columns(list(effects = list(color = "Condition")), "Batch")
proteomics_batch_pca_panel_columns <- function(cfg, batch_col) {
  columns <- as.character(unlist(c(cfg$effects$color, batch_col)))
  data.frame(column = columns, label = columns, stringsAsFactors = FALSE)
}


#' Plots of the before/after PCA panel
#'
#' The plots [mod_proteomics_batch_pca()] lays out, two per colour column
#' ([proteomics_batch_pca_panel_columns()]): uncorrected, then batch-corrected.
#' Also read by [mod_proteomics_batch_qc_payload()], so the Shiny payload
#' carries the report's panels rather than a second drawing of them.
#'
#' Both sides hold the same samples and the same proteins
#' ([select_shared_pca_features()]), so they differ only in the correction.
#'
#' @param pre_raw `pre` before batch correction (the `prot_pre_raw` target).
#' @param pre `pre` after [mod_proteomics_batch_correction()].
#' @param cfg The `config$modes$proteomics` list.
#' @return A list of ggplot objects, uncorrected and corrected alternating.
build_proteomics_batch_pca_panels <- function(pre_raw, pre, cfg) {
  batch_col <- get_proteomics_batch_config(cfg)$batch_col

  # The correction returns the matrix it was given, so the samples should
  # already match; check rather than assume, since a mismatch would make the
  # two sides differ by more than the correction.
  samples <- colnames(pre_raw$expr_imp_single)
  if (!setequal(samples, colnames(pre$expr_imp_single))) {
    cli::cli_abort(c(
      "Before/after batch PCA: the uncorrected and corrected matrices hold different samples.",
      "i" = "Only in uncorrected: {.val {setdiff(samples, colnames(pre$expr_imp_single))}}.",
      "i" = "Only in corrected: {.val {setdiff(colnames(pre$expr_imp_single), samples)}}.",
      "i" = "Both are expected to come from the same preprocessing run (prot_pre_raw -> prot_pre)."
    ))
  }
  ids <- select_shared_pca_features(pre_raw$expr_imp_single, pre$expr_imp_single)
  before <- pre_raw$expr_imp_single[ids, samples, drop = FALSE]
  after  <- pre$expr_imp_single[ids, samples, drop = FALSE]

  # A numeric batch label (e.g. pair_no 1, 2, 3) would get a colour gradient;
  # batches are categories.
  meta <- pre$meta
  meta[[batch_col]] <- factor(meta[[batch_col]])

  panel_cols <- proteomics_batch_pca_panel_columns(cfg, batch_col)
  panels <- list()
  for (i in seq_len(nrow(panel_cols))) {
    panel_cfg <- cfg
    panel_cfg$effects$color <- panel_cols$column[i]
    panels <- c(panels, list(
      qc_pca_scatter(before, meta, panel_cfg, pcs = c(1, 2)) +
        ggplot2::ggtitle(sprintf("Uncorrected — by %s", panel_cols$label[i])),
      qc_pca_scatter(after, meta, panel_cfg, pcs = c(1, 2)) +
        ggplot2::ggtitle(sprintf("Batch-corrected — by %s", panel_cols$label[i]))
    ))
  }
  panels
}


#' Before/after batch-correction QC figures for the Shiny payload
#'
#' The proteomics `payload$batch_qc` ([new_batch_qc_payload()]). In proteomics
#' a correction replaces the QC matrix, so the payload's canonical `expr_norm`,
#' `pca_object`, `pca_3d` and `samples_hm` are already the corrected side
#' (`qc_keys_corrected = TRUE`). They are left as they are and not repeated
#' here; this builds the uncorrected side only:
#'
#'   * `figures$pca`: the plots of `PCA_batch_before_after.png`
#'     ([build_proteomics_batch_pca_panels()]);
#'   * `figures$samples_hm`: the sample distance heatmap. The corrected side is
#'     the one [mod_proteomics_qc_pre()] drew; the uncorrected side comes from
#'     the same builder ([build_proteomics_dist_heatmap()]) on the uncorrected
#'     matrix, and only when the corrected one exists;
#'   * `uncorrected`: the counterparts of the canonical `pca_object`, `pca_3d`
#'     and `expr_norm`, from the calls that built the canonical ones
#'     ([qc_pca_scatter()], [qc_pca_3d()]) on `pre_raw$expr_imp_single`, the
#'     matrix the correction was fitted on. `pca_3d` is built only when its
#'     corrected side was.
#'
#' `figures$top_de_hm` stays `NULL`: proteomics draws one top-DE heatmap per
#' contrast and size, not a single figure to pair. `group_col` is `NA`: the
#' correction records its method but not a group it kept.
#'
#' Nothing is built unless `pre$batch_corrected` records that a correction ran
#' -- the runtime evidence, not the config that requested it. Nothing here is
#' random, and no output file is written.
#'
#' @param pre_raw `pre` before batch correction (the `prot_pre_raw` target).
#' @param pre `pre` after [mod_proteomics_batch_correction()].
#' @param de_res DE results list from `mod_proteomics_de()`.
#' @param config Full pipeline config.
#' @param qc_pre_obj Output of [mod_proteomics_qc_pre()] (the corrected side).
#' @return The `batch_qc` list, or `NULL` when no correction ran.
mod_proteomics_batch_qc_payload <- function(pre_raw, pre, de_res, config, qc_pre_obj) {
  if (!isTRUE(pre$batch_corrected)) return(NULL)

  cfg <- config$modes$proteomics
  batch_col <- get_proteomics_batch_config(cfg)$batch_col
  expr_before <- pre_raw$expr_imp_single
  title_tag <- "uncorrected"

  # First: it stops when the two matrices do not hold the same samples, which
  # would make every pair below differ by more than the correction.
  pca_panels <- build_proteomics_batch_pca_panels(pre_raw, pre, cfg)

  dist_after <- qc_pre_obj$plots$dist_heatmap
  dist_before <- if (!is.null(dist_after)) {
    build_proteomics_dist_heatmap(expr_before, pre$meta, cfg, title_tag = title_tag)
  }

  pca_before <- attr(qc_pca_scatter(expr_before, pre$meta, cfg, pcs = c(1, 2)), "pca_result")
  pca_3d_before <- if (!is.null(qc_pre_obj$plots$pca_3d)) {
    qc_pca_3d(expr_before, pre$meta, cfg, title = sprintf("3D PCA — %s", title_tag))
  }

  new_batch_qc_payload(
    method            = pre$batch_method,
    batch_cols        = batch_col,
    group_col         = NA_character_,
    qc_keys_corrected = TRUE,  # the payload's expr_norm, pca_* and samples_hm come from prot_pre
    de                = proteomics_de_batch_treatment(de_res, cfg),
    pca_panels        = pca_panels,
    pca_columns       = proteomics_batch_pca_panel_columns(cfg, batch_col),
    samples_hm        = list(uncorrected = dist_before, corrected = dist_after),
    uncorrected       = list(pca_object = pca_before, pca_3d = pca_3d_before,
                             expr_norm = expr_before)
  )
}


#' Proteins that both PCA matrices keep
#'
#' `compute_pca_scores()` drops, per matrix, features with fewer than two
#' finite values or zero variance. Run separately on the uncorrected and the
#' corrected matrix, that rule could keep different proteins on each side, and
#' the comparison would no longer differ only in the correction. This applies
#' the same rule to both and keeps the proteins that pass in both.
#'
#' @param before,after Numeric matrices, proteins x samples, with row names.
#' @return Character vector of protein IDs, in the row order of `before`.
#' @examples
#' m <- matrix(c(1, 2, 3, 5, 5, 5), nrow = 2, byrow = TRUE,
#'             dimnames = list(c("P1", "P2"), c("S1", "S2", "S3")))
#' select_shared_pca_features(m, m)  # "P1" -- P2 has zero variance
select_shared_pca_features <- function(before, after) {
  usable <- function(m) {
    apply(m, 1, function(x) {
      v <- x[is.finite(x)]
      length(v) >= 2 && stats::var(v) > 0
    })
  }
  ids <- intersect(rownames(before), rownames(after))
  ids[usable(before[ids, , drop = FALSE]) & usable(after[ids, , drop = FALSE])]
}
