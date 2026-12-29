#' Batch correction for proteomics intensity matrices
#'
#' Applies a batch-correction transform to the log2 proteomics intensity matrix
#' produced by `preprocess_proteomics()`. The correction is driven by the
#' `modes.proteomics.batch_correction` config block and supports two backends:
#'
#'   * `"combat"`   — empirical-Bayes location/scale adjustment via `sva::ComBat`
#'                    (the shared [correct_batch_combat()] in `R/core/`).
#'                    `combat_mean_only: true` adjusts the batch means only.
#'   * `"probatch"` — per-feature, per-batch median centering via
#'                    `proBatch::center_feature_batch_medians_dm` (proBatch's
#'                    discrete-batch correction).
#'
#' Both backends estimate and apply the correction on the imputed complete
#' matrix (`pre$expr_imp_single`), and the corrected values replace only the QC
#' matrices `expr_imp_single` / `expr_work` (PCA, heatmaps, clustering and other
#' visualisation). `expr_filt` -- the measured filtered matrix -- is never
#' corrected: it is the DE input (`batch_correction.de_mode`, resolved by
#' `get_proteomics_batch_config()`), and the measured values in exports, CV and
#' the Shiny `expr_raw` payload. Only the explicit `legacy_corrected` DE mode
#' fits on corrected values, and it derives them in `mod_proteomics_de()`.
#'
#' proBatch median-centering has no model for the biological condition: with
#' an unbalanced group x batch design it removes part of the condition effect
#' from the QC matrix as well. ComBat protects the condition through its model
#' matrix (`preserve_condition`). Neither correction is used for DE inference
#' unless `legacy_corrected` is chosen.

#'
#' These functions are side-effect free: they take a matrix (or `pre` list) and
#' return a corrected matrix (or modified `pre`). File I/O, if any, lives in the
#' module wrapper / pipeline target.

#' Apply batch correction to a preprocessed proteomics object
#'
#' Dispatches on `config$modes$proteomics$batch_correction$method`. When the
#' method is `"none"` (or the block is absent / disabled) the input is returned
#' unchanged. Otherwise `expr_work` and `expr_imp_single` become the complete
#' corrected matrix; `expr_filt` and `expr_filt_pre_imp` keep the measured,
#' uncorrected values.

#'
#' @param pre Output of `preprocess_proteomics()` (a list with at least
#'   `expr_filt` (log2 proteins x samples matrix) and `meta`).
#' @param config Full pipeline config.
#' @param seed Integer seed for the (small) stochastic component of ComBat's
#'   empirical-Bayes estimation; passed through `withr::with_seed()`.
#' @return The `pre` list, with the corrected matrix in `expr_work`/
#'   `expr_imp_single` (complete), plus `batch_corrected`/`batch_method`
#'   metadata fields when a correction was applied. `expr_filt` and
#'   `expr_filt_pre_imp` are returned unchanged.

correct_batch_proteomics <- function(pre, config, seed = 42) {
  cfg <- config$modes$proteomics
  bc  <- get_proteomics_batch_config(cfg)

  if (!isTRUE(bc$enabled) || identical(bc$method, "none")) {
    message("Proteomics batch correction: disabled. Passing through unchanged.")
    return(pre)
  }

  # ComBat/probatch need a complete matrix. preprocess_proteomics() already
  # produces a single-imputation complete matrix (expr_imp_single); estimate and
  # apply the correction on that.
  expr <- pre$expr_imp_single %||% pre$expr_filt
  assert_numeric_matrix(expr, "expr_imp_single")

  # ComBat (and probatch median-centering) misbehave on non-finite input. NAs
  # should already be imputed here; -Inf can still arrive from log2 of zero or
  # negative upstream intensities, which assert_numeric_matrix() does not catch.
  if (!all(is.finite(expr))) {
    cli::cli_abort(c(
      "Proteomics batch correction requires a finite intensity matrix.",
      "i" = "Found {sum(is.na(expr))} NA and {sum(is.infinite(expr))} non-finite value(s) in the imputed matrix.",
      "i" = "Non-finite values usually come from log2 of zero/negative intensities upstream; filter or floor them before this step."
    ))
  }

  meta <- pre$meta

  sample_col <- cfg$effects$samples %||% cfg$id_columns$sample_col
  batch_var  <- resolve_batch_variable(meta, expr, bc$batch_col, sample_col)
  group_var  <- resolve_group_variable(meta, expr, bc$group_col %||% cfg$effects$color,
                                       sample_col, preserve = bc$preserve_condition)

  covariates <- resolve_batch_covariates(meta, expr, bc$covariates, sample_col)

  corrected <- switch(
    bc$method,
    combat   = correct_batch_combat(expr, batch_var, group_var, covariates,
                                    preserve_group = bc$preserve_condition,
                                    mean_only = bc$combat_mean_only, seed = seed),
    probatch = correct_proteomics_probatch(expr, batch_var,
                                           sample_ids = colnames(expr)),
    cli::cli_abort(c(
      "Unknown proteomics batch_correction method: {.val {bc$method}}.",
      "i" = "Supported methods: {.val none}, {.val combat}, {.val probatch}."
    ))
  )

  assert_numeric_matrix(corrected, "batch_corrected")
  message(sprintf("Proteomics batch correction: applied '%s' on batch column '%s'.",
                  bc$method, bc$batch_col))

  # Only the QC matrices change. expr_filt stays measured: limma models batch
  # itself (de_mode "covariate"), and fitting on corrected values would treat
  # the variation ComBat removed as if it had cost no degrees of freedom.
  pre$expr_work         <- corrected
  pre$expr_imp_single   <- corrected
  pre$batch_corrected   <- TRUE
  pre$batch_method      <- bc$method

  pre
}

#' Resolve proteomics batch-correction config with defaults
#'
#' `de_mode` decides how the DE model treats batch, separately from whether a
#' corrected matrix is produced for QC:
#'
#'   * `"covariate"` -- limma on the measured values with batch as an additive
#'     term (`~ 0 + condition + batch`). The default whenever a correction runs.
#'   * `"none"` -- batch is not in the DE model. The default when no correction
#'     runs, because `batch_col` may come from `qc$batch_col`, which only
#'     colours QC plots and must not change the model by itself.
#'   * `"legacy_corrected"` -- limma on the batch-corrected values, the
#'     behaviour before `de_mode` existed. Kept for reproducing old runs;
#'     validation warns that its p-values may be anti-conservative.
#'
#' Pure: no warnings here, so repeated calls stay quiet. Validation owns them.
#'
#' @param cfg The `config$modes$proteomics` sub-config.
#' @return A list with `enabled`, `method`, `corrects` (a correction will run),
#'   `batch_col`, `group_col`, `covariates`, `preserve_condition`,
#'   `combat_mean_only`, `de_mode`, `de_mode_explicit`.
#' @noRd
get_proteomics_batch_config <- function(cfg) {
  bc <- cfg$batch_correction %||% list()
  method <- bc$method %||% "none"
  combat_mean_only <- bc$combat_mean_only %||% FALSE
  if (!(is.logical(combat_mean_only) && length(combat_mean_only) == 1L &&
        !is.na(combat_mean_only))) {
    cli::cli_abort(c(
      "{.code batch_correction.combat_mean_only} must be {.val true} or {.val false}.",
      "i" = "Got {.val {combat_mean_only}}."
    ))
  }
  enabled <- bc$enabled %||% (!identical(method, "none"))
  corrects <- isTRUE(enabled) && !identical(method, "none")
  de_mode <- bc$de_mode %||% (if (corrects) "covariate" else "none")
  if (!(is.character(de_mode) && length(de_mode) == 1L &&
        de_mode %in% c("none", "covariate", "legacy_corrected"))) {
    cli::cli_abort(c(
      "Unknown {.code batch_correction.de_mode}: {.val {de_mode}}.",
      "i" = "Use {.val covariate} (batch in the limma design, on measured values), {.val none} (batch not modelled) or {.val legacy_corrected} (limma on batch-corrected values; not recommended)."
    ))
  }
  list(
    enabled            = enabled,
    corrects           = corrects,
    de_mode_explicit   = !is.null(bc$de_mode),
    method             = method,
    batch_col          = bc$batch_col %||% cfg$qc$batch_col,
    group_col          = bc$group_col,
    covariates         = bc$covariates,
    preserve_condition = bc$preserve_condition %||% TRUE,
    combat_mean_only   = combat_mean_only,
    de_mode            = de_mode
  )
}

#' How the proteomics DE treated batch, from what ran
#'
#' The proteomics counterpart of [rna_de_batch_treatment()], for the `de` field
#' of the Shiny `batch_qc` block.
#'
#' Pre-computed DE tables were fitted outside the pipeline, and nothing in this
#' run's config describes how: they are reported as not fitted, with no input
#' and no batch term, whatever `batch_correction` says. For a model the pipeline
#' fitted, the batch term is read from `de_res$batch_design`, which
#' `mod_proteomics_de()` returns only when limma modelled batch. The input is
#' read through `get_proteomics_batch_config()`, the resolver `mod_proteomics_de()`
#' chooses its input matrix with; that module stops rather than fit
#' `legacy_corrected` without a correction, so the mode names the matrix that
#' was fitted.
#'
#' @param de_res DE results list from `mod_proteomics_de()`, or `NULL`.
#' @param p_cfg The `config$modes$proteomics` sub-config.
#' @return A list with `fitted` (`FALSE` when the pipeline fitted no model),
#'   `input` (`"uncorrected"` or `"corrected"`; `NA` when not fitted) and
#'   `batch_covariate` (logical; `NA` when not fitted).
#' @examples
#' proteomics_de_batch_treatment(list(method = "precomputed"), list())
#' proteomics_de_batch_treatment(
#'     list(method = "limma", batch_design = list(notes = character(0))),
#'     list(batch_correction = list(method = "combat", batch_col = "Batch")))
proteomics_de_batch_treatment <- function(de_res, p_cfg) {
  method <- de_res$method
  if (is.null(method) || identical(method, "precomputed")) {
    return(list(fitted = FALSE, input = NA_character_, batch_covariate = NA))
  }
  de_mode <- get_proteomics_batch_config(p_cfg)$de_mode
  list(
    fitted          = TRUE,
    input           = if (identical(de_mode, "legacy_corrected")) "corrected" else "uncorrected",
    batch_covariate = !is.null(de_res$batch_design)
  )
}

#' Resolve a batch grouping vector aligned to matrix columns
#'
#' @param meta Sample metadata data.frame.
#' @param expr Intensity matrix (proteins x samples).
#' @param batch_col Name of the metadata column holding the batch label.
#' @param sample_col Name of the metadata column holding sample IDs.
#' @return A factor of batch labels, one per matrix column (sample).
#' @noRd
resolve_batch_variable <- function(meta, expr, batch_col, sample_col) {
  if (is.null(batch_col) || !nzchar(batch_col)) {
    cli::cli_abort(c(
      "Proteomics batch correction is enabled but no batch column is set.",
      "i" = "Set {.code modes.proteomics.batch_correction.batch_col} (or {.code modes.proteomics.qc.batch_col})."
    ))
  }
  if (!batch_col %in% colnames(meta)) {
    cli::cli_abort(c(
      "Batch column {.val {batch_col}} not found in proteomics metadata.",
      "i" = "Available columns: {.val {colnames(meta)}}."
    ))
  }
  vals <- align_meta_column(meta, expr, batch_col, sample_col)
  bv <- as.factor(as.character(vals))
  if (nlevels(bv) < 2) {
    cli::cli_abort(c(
      "Batch column {.val {batch_col}} has fewer than 2 levels; nothing to correct.",
      "i" = "Disable batch correction or pick a column with >= 2 batches."
    ))
  }
  bv
}

#' Resolve the biological group vector (for preserving condition), aligned to columns
#'
#' @param meta Sample metadata data.frame.
#' @param expr Intensity matrix (proteins x samples).
#' @param group_col Name of the metadata column holding the biological condition.
#' @param sample_col Name of the metadata column holding sample IDs.
#' @param preserve Logical; whether condition preservation was requested. When
#'   `TRUE`, a `group_col` that is set but absent from `meta` is treated as a
#'   config error rather than silently ignored.
#' @return A factor of group labels per column, or `NULL` when no group column
#'   is configured (nothing to preserve).
#' @noRd
resolve_group_variable <- function(meta, expr, group_col, sample_col, preserve = TRUE) {
  # No condition column configured anywhere -> genuinely nothing to preserve.
  if (is.null(group_col) || !nzchar(group_col)) {
    return(NULL)
  }
  # A column was configured but is absent. Silently dropping it would let ComBat
  # remove the biological condition along with the batch effect (worst when
  # condition and batch are correlated), so fail loudly on the likely typo when
  # preservation was requested.
  if (!group_col %in% colnames(meta)) {
    if (isTRUE(preserve)) {
      cli::cli_abort(c(
        "Condition column {.val {group_col}} for batch-correction preservation not found in metadata.",
        "i" = "Fix {.code modes.proteomics.batch_correction.group_col} (or {.code effects.color}), or set {.code preserve_condition: false} to correct without preserving condition.",
        "i" = "Available columns: {.val {colnames(meta)}}."
      ))
    }

    return(NULL)
  }
  as.factor(as.character(align_meta_column(meta, expr, group_col, sample_col)))
}

#' Resolve optional covariate columns into a model-matrix-ready data.frame
#'
#' @param meta Sample metadata data.frame.
#' @param expr Intensity matrix (proteins x samples).
#' @param covariates Character vector of metadata column names, or `NULL`.
#' @param sample_col Name of the metadata column holding sample IDs.
#' @return A data.frame (one row per sample, aligned to columns) or `NULL`.
#' @noRd
resolve_batch_covariates <- function(meta, expr, covariates, sample_col) {
  if (is.null(covariates) || length(covariates) == 0) return(NULL)
  covariates <- intersect(covariates, colnames(meta))
  if (length(covariates) == 0) return(NULL)
  df <- as.data.frame(lapply(covariates, function(cc) {
    align_meta_column(meta, expr, cc, sample_col)
  }), stringsAsFactors = FALSE)
  colnames(df) <- covariates
  df
}

#' Align a metadata column to matrix columns by sample ID
#'
#' Falls back to assuming row order matches column order when a sample-ID column
#' is unavailable or does not cover all matrix columns.
#'
#' @param meta Sample metadata data.frame.
#' @param expr Intensity matrix (proteins x samples).
#' @param col Metadata column to extract.
#' @param sample_col Name of the metadata column holding sample IDs.
#' @return A vector of length `ncol(expr)`.
#' @noRd
align_meta_column <- function(meta, expr, col, sample_col) {
  samples <- colnames(expr)
  if (!is.null(sample_col) && sample_col %in% colnames(meta) && !is.null(samples) &&
      all(samples %in% as.character(meta[[sample_col]]))) {
    idx <- match(samples, as.character(meta[[sample_col]]))
    return(meta[[col]][idx])
  }
  if (nrow(meta) != ncol(expr)) {
    cli::cli_abort(c(
      "Cannot align metadata column {.val {col}} to the intensity matrix.",
      "i" = "Metadata has {nrow(meta)} rows but matrix has {ncol(expr)} columns, and sample IDs do not match column names."
    ))
  }
  meta[[col]]
}

#' proBatch median-centering batch correction for a log2 proteomics matrix
#'
#' Uses `proBatch::center_feature_batch_medians_dm`, proBatch's discrete-batch
#' correction: for each feature, each batch is shifted so its per-batch median
#' matches the global per-feature median. Operates directly on the data matrix
#' (`_dm` interface), keeping this step matrix-in / matrix-out.
#'
#' The centering does not know the biological condition. When conditions are
#' unevenly spread over batches, a batch's median carries part of the condition
#' effect, and centering removes it. The result is suitable for QC views only.
#'
#' @param expr Numeric log2 matrix (proteins x samples).
#' @param batch_var Factor of batch labels (length `ncol(expr)`).
#' @param sample_ids Character vector of sample IDs (matrix column names).
#' @return Corrected numeric matrix with the same dim/dimnames as `expr`.
correct_proteomics_probatch <- function(expr, batch_var, sample_ids = colnames(expr)) {
  if (!requireNamespace("proBatch", quietly = TRUE)) {
    cli::cli_abort(c(
      "Package {.pkg proBatch} is required for {.val probatch} batch correction but is not installed.",
      "i" = "Install it with {.code BiocManager::install('proBatch')} (a dependency change must be approved by a human)."
    ))
  }

  expr <- as.matrix(expr)
  if (is.null(sample_ids)) sample_ids <- paste0("S", seq_len(ncol(expr)))
  colnames(expr) <- sample_ids

  sample_annotation <- data.frame(
    FullRunName = sample_ids,
    batch       = as.character(batch_var),
    stringsAsFactors = FALSE
  )

  corrected <- proBatch::center_feature_batch_medians_dm(
    data_matrix       = expr,
    sample_annotation = sample_annotation,
    sample_id_col     = "FullRunName",
    batch_col         = "batch"
  )

  # proBatch returns the matrix in feature x sample shape; realign columns
  # defensively in case ordering changed.
  corrected <- corrected[rownames(expr), sample_ids, drop = FALSE]
  corrected
}
