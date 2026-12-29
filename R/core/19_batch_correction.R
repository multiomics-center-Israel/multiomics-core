#' Batch correction of a log-scale expression matrix
#'
#' Shared by every omics mode. Each mode resolves its own config into the
#' vectors below (batch labels, group labels, covariates) and calls one of the
#' two backends:
#'
#'   * [correct_batch_combat()] -- `sva::ComBat`, empirical Bayes. Adjusts each
#'     batch's mean and, unless `mean_only = TRUE`, its spread.
#'   * [correct_batch_limma()]  -- `limma::removeBatchEffect`. Adjusts each
#'     batch's mean only; accepts a second batch factor.
#'
#' Both take the biological group (and any covariates) into account, so the
#' correction is estimated after the group effect rather than blind to it.
#' Whether batch and biology are actually separable depends on the design:
#' both backends stop when they are fully confounded
#' ([assert_batch_not_confounded()]), and a partly confounded design still needs
#' to be checked by eye on the before/after plots.
#'
#' The input must be a continuous, log-scale matrix with no missing or
#' non-finite values (never raw counts). The corrected matrix is for display
#' and clustering; callers keep it apart from the DE input.
#'
#' These functions are pure: matrix in, matrix out, no file I/O.

#' Drop factor levels that no sample carries
#'
#' A level left over from subsetting the samples becomes an all-zero column in
#' `model.matrix()`, which the rank check would read as confounding.
#'
#' @param x A factor, a data.frame (its factor columns are dropped), a
#'   character vector or `NULL`.
#' @return `x` without unused factor levels.
#' @noRd
drop_unused_levels <- function(x) {
  if (is.factor(x) || is.data.frame(x)) droplevels(x) else x
}

#' Build the model matrix that carries the biology to keep
#'
#' @param group_var Factor of group labels per sample, or `NULL`.
#' @param covariates Data.frame of extra columns to keep (one row per sample),
#'   or `NULL`.
#' @return A model matrix with an intercept, or `NULL` when there is nothing to
#'   keep.
#' @noRd
batch_keep_design <- function(group_var = NULL, covariates = NULL) {
  if (is.null(group_var) && is.null(covariates)) return(NULL)
  group_var <- drop_unused_levels(group_var)
  covariates <- drop_unused_levels(covariates)
  n <- if (!is.null(group_var)) length(group_var) else nrow(covariates)
  md <- data.frame(.row = seq_len(n))
  if (!is.null(group_var)) md[[".group"]] <- group_var
  if (!is.null(covariates)) md <- cbind(md, covariates)
  md$.row <- NULL
  stats::model.matrix(~., data = md)
}

#' Stop when batch cannot be separated from the biology to keep
#'
#' Builds the design of the kept biology (group and covariates) plus the batch
#' factor(s) and requires it to be of full rank. A rank-deficient design means
#' at least one batch effect is indistinguishable from a group or covariate
#' effect -- typically every batch holds a single group -- and no correction
#' can remove one without the other.
#'
#' Only full confounding is caught. A partly confounded design (batches that
#' hold uneven shares of the groups) passes and must be judged on the
#' before/after plots.
#'
#' @param batch_var Factor of batch labels per sample.
#' @param group_var Factor of group labels per sample, or `NULL`.
#' @param batch2 Optional second batch factor, or `NULL`.
#' @param covariates Optional data.frame of extra kept columns, or `NULL`.
#' @return `invisible(TRUE)` when the design is estimable; otherwise an error.
assert_batch_not_confounded <- function(batch_var, group_var = NULL,
                                        batch2 = NULL, covariates = NULL) {
  keep <- batch_keep_design(group_var, covariates)
  if (is.null(keep)) keep <- matrix(1, nrow = length(batch_var), ncol = 1)

  batch_cols <- function(b) {
    b <- droplevels(as.factor(b))
    if (nlevels(b) < 2) return(NULL)
    stats::model.matrix(~b)[, -1, drop = FALSE]
  }
  x <- cbind(keep, batch_cols(batch_var), batch_cols(batch2))

  if (qr(x)$rank < ncol(x)) {
    per_batch <- if (!is.null(group_var)) {
      tab <- table(droplevels(as.factor(batch_var)), droplevels(as.factor(group_var)))
      paste(vapply(rownames(tab), function(b) {
        sprintf("%s: %s", b, paste(colnames(tab)[tab[b, ] > 0], collapse = ", "))
      }, character(1)), collapse = "; ")
    }
    cli::cli_abort(c(
      "Batch and the biology to keep are confounded, so batch correction cannot separate them.",
      "i" = if (!is.null(per_batch)) "Groups in each batch: {per_batch}.",
      "i" = "Any correction would remove the group effect together with the batch effect.",
      "i" = "Turn batch correction off, or check that the batch and group columns are the intended ones."
    ))
  }
  invisible(TRUE)
}

#' Does the design already tell the blocks apart?
#'
#' A random block (\code{limma::duplicateCorrelation()}) only means something
#' when the design cannot separate the blocks on its own. When every block is
#' made of whole cells of the design -- one subject per condition, or a block
#' column that is the condition or batch itself -- the block indicators lie in
#' the column space of the design, and limma then sets the correlation to zero
#' with only a warning, so the fit silently becomes an unblocked one. This
#' applies limma's own test, with its tolerance, so a caller can refuse the
#' case before fitting. Blocks crossed with the design, and blocks nested in
#' it with several per cell, are not encoded: limma estimates a correlation
#' for both, and a correlation estimated as zero there is a result, not this
#' case.
#'
#' @param design Design matrix that will be passed to
#'   \code{limma::duplicateCorrelation()}, one row per sample.
#' @param block Block label per design row (factor or vector).
#' @return \code{TRUE} when the design already encodes the blocks;
#'   \code{FALSE} otherwise, including when there is a single block or the
#'   design has rank zero.
#' @examples
#' design <- stats::model.matrix(~ 0 + factor(rep(c("A", "B"), each = 2)))
#' block_encoded_in_design(design, c("S1", "S1", "S2", "S2"))  # TRUE
#' block_encoded_in_design(design, c("S1", "S2", "S1", "S2"))  # FALSE
block_encoded_in_design <- function(design, block) {
  block <- factor(block)
  if (nlevels(block) < 2) return(FALSE)
  qr_design <- qr(design)
  # A rank-zero design encodes nothing, and -seq_len(0) below would drop every
  # row and read as "encoded".
  if (qr_design$rank == 0L) return(FALSE)
  block_dummies <- stats::model.matrix(~ block)[, -1, drop = FALSE]
  # Rows past the design's rank hold what the design cannot explain; limma
  # uses the same 1e-8 tolerance.
  residual <- qr.qty(qr_design, block_dummies)[-seq_len(qr_design$rank), , drop = FALSE]
  length(residual) == 0 || max(abs(residual)) < 1e-8
}

#' Stop unless the matrix is complete and finite
#' @noRd
assert_batch_input_finite <- function(expr, method) {
  if (!all(is.finite(expr))) {
    cli::cli_abort(c(
      "{method} batch correction requires a matrix of finite values.",
      "i" = "Found {sum(is.na(expr))} NA and {sum(is.infinite(expr))} non-finite value(s) (e.g. from log2 of zero).",
      "i" = "Impute NAs and floor/remove non-finite values before batch correction."
    ))
  }
}

#' ComBat batch correction for a log-scale matrix
#'
#' Wraps `sva::ComBat` (parametric empirical Bayes). When `preserve_group` is
#' `TRUE` and a group vector or covariates are given, they enter ComBat's model
#' matrix, so the correction is estimated after their effect.
#'
#' @param expr Numeric log-scale matrix (features x samples), complete and
#'   finite.
#' @param batch_var Factor of batch labels (length `ncol(expr)`).
#' @param group_var Factor of biological group labels, or `NULL`.
#' @param covariates Optional data.frame of additional covariates, or `NULL`.
#' @param preserve_group Logical; put `group_var`/`covariates` in the ComBat
#'   model.
#' @param mean_only Logical, passed to ComBat as `mean.only`. `TRUE` adjusts
#'   only the batch means, not their spread; use it when batches are small
#'   (e.g. two samples per batch), where the per-batch spread is unreliable.
#'   A batch with a single sample requires `TRUE`: ComBat would otherwise
#'   switch to mean-only on its own, and the caller (and the report) would
#'   describe a correction that did not run, so this stops instead.
#' @param seed Integer seed passed through `withr::with_seed()`.
#' @return Corrected numeric matrix with the same dim/dimnames as `expr`.
#' @examples
#' \dontrun{
#' expr <- matrix(rnorm(40, 10), nrow = 5,
#'                dimnames = list(paste0("F", 1:5), paste0("S", 1:8)))
#' correct_batch_combat(expr, batch_var = factor(rep(c("B1", "B2"), each = 4)),
#'                      group_var = factor(rep(c("A", "B"), times = 4)))
#' }
correct_batch_combat <- function(expr, batch_var, group_var = NULL,
                                 covariates = NULL, preserve_group = TRUE,
                                 mean_only = FALSE, seed = 42) {
  if (!requireNamespace("sva", quietly = TRUE)) {
    cli::cli_abort(c(
      "Package {.pkg sva} is required for {.val combat} batch correction but is not installed.",
      "i" = "Install it with {.code BiocManager::install('sva')} (a dependency change must be approved by a human)."
    ))
  }
  assert_batch_input_finite(expr, "ComBat")
  batch_var <- droplevels(as.factor(batch_var))

  singletons <- names(which(table(batch_var) == 1))
  if (!isTRUE(mean_only) && length(singletons) > 0) {
    cli::cli_abort(c(
      "ComBat cannot adjust the spread of a batch with a single sample: {.val {singletons}}.",
      "i" = "Turn on mean-only correction (combat_mean_only), use the limma method, or merge that sample into another batch."
    ))
  }

  mod <- if (isTRUE(preserve_group)) batch_keep_design(group_var, covariates)
  if (!is.null(mod)) {
    assert_batch_not_confounded(batch_var, group_var = group_var,
                                covariates = covariates)
  }

  withr::with_seed(seed, {
    sva::ComBat(
      dat       = as.matrix(expr),
      batch     = batch_var,
      mod       = mod,
      par.prior = TRUE,
      mean.only = isTRUE(mean_only)
    )
  })
}

#' limma batch correction for a log-scale matrix
#'
#' Wraps `limma::removeBatchEffect`, which fits each feature on the kept
#' biology plus the batch factor(s) and subtracts the batch terms. The group
#' and covariates go in as `design`, so the batch shift is estimated after the
#' group effect rather than from raw batch means; without that, a batch that
#' holds more of one group would also lose part of that group's effect.
#' Deterministic: no seed.
#'
#' @param expr Numeric log-scale matrix (features x samples), complete and
#'   finite.
#' @param batch_var Factor of batch labels (length `ncol(expr)`).
#' @param batch2 Optional second batch factor, or `NULL`.
#' @param group_var Factor of biological group labels, or `NULL`.
#' @param covariates Optional data.frame of additional covariates, or `NULL`.
#' @return Corrected numeric matrix with the same dim/dimnames as `expr`.
#' @examples
#' \dontrun{
#' expr <- matrix(rnorm(40, 10), nrow = 5,
#'                dimnames = list(paste0("F", 1:5), paste0("S", 1:8)))
#' correct_batch_limma(expr, batch_var = factor(rep(c("B1", "B2"), each = 4)),
#'                     group_var = factor(rep(c("A", "B"), times = 4)))
#' }
correct_batch_limma <- function(expr, batch_var, batch2 = NULL,
                                group_var = NULL, covariates = NULL) {
  assert_batch_input_finite(expr, "limma")
  batch_var <- droplevels(as.factor(batch_var))
  if (!is.null(batch2)) batch2 <- droplevels(as.factor(batch2))
  assert_batch_not_confounded(batch_var, group_var = group_var,
                              batch2 = batch2, covariates = covariates)

  design <- batch_keep_design(group_var, covariates)
  if (is.null(design)) design <- matrix(1, nrow = ncol(expr), ncol = 1)

  limma::removeBatchEffect(
    as.matrix(expr),
    batch  = batch_var,
    batch2 = batch2,
    design = design
  )
}
