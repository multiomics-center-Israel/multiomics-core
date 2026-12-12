# tests/testthat/test-metab-qc-sample-filter.R
#
# QC samples in the metabolomics sample filter and QC diagnostics:
#   - metab_qc_flag_mask() is the one reader of qc.qc_flag_column /
#     qc.qc_flag_value (its config contract is in test-metab-qc-samples.R);
#   - build_qc_subsets() applies an explicit mask, and without one keeps the
#     lipidomics reading (is_QC, then treatment == "qc");
#   - mod_met_raw() keeps the QC samples in phase 1 of the sample filter when
#     sample_filter.exclude_after_norm is set, and removes them otherwise;
#   - mod_metabolomics_qc_pre() keys the without-QC PCA "_noQC" (what the
#     report's "Without QC samples" tab selects on) and, given a qc_view,
#     draws the with-QC plots from it while its PCA objects describe pre.
#
# The pipeline-level behaviour (drift correction, the metab_pre adapter) is in
# test-metab-de-matrix-contract.R, which runs the real target commands.
#
# The sample-filter and qc_view cases are adapted from Ifat Gavish-Abramovich's
# tests in PR #497. All data are synthetic and seeded.

# --- metab_qc_flag_mask ---------------------------------------------------------

test_that("metab_qc_flag_mask() matches the configured value in the configured column only", {
  meta <- data.frame(
    sample_id = paste0("s", 1:6),
    is_QC     = c(FALSE, FALSE, TRUE, NA, TRUE, FALSE),
    flag_txt  = c("true", "1", "TRUE", "no", NA, "qc"),
    treatment = c("A", "B", "QC", " qc ", "pool", NA),
    stringsAsFactors = FALSE
  )
  mask <- function(column, value) {
    metab_qc_flag_mask(meta, list(qc_flag_column = column, qc_flag_value = value))
  }
  # A logical column with the value TRUE; a missing flag is not QC.
  expect_identical(mask("is_QC", TRUE), c(FALSE, FALSE, TRUE, FALSE, TRUE, FALSE))
  # A text column: only an exact, case-insensitive, trimmed match counts. "1"
  # is not read as TRUE, and "qc" is not QC unless it is the configured value.
  expect_identical(mask("flag_txt", "true"), c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE))
  expect_identical(mask("treatment", "QC"), c(FALSE, FALSE, TRUE, TRUE, FALSE, FALSE))
  expect_identical(mask("treatment", "Pool"), c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE))
  # The is_QC column is not consulted unless it is the configured one.
  expect_identical(mask("treatment", "B"), c(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE))
  # Nothing is assumed: no config, or a column the metadata lacks, is an error.
  expect_error(metab_qc_flag_mask(meta, NULL), "are not set")
  expect_error(metab_qc_flag_mask(meta, list()), "are not set")
  expect_error(mask("absent", "QC"), "no such column")
})

# --- build_qc_subsets -----------------------------------------------------------

test_that("build_qc_subsets() splits off the samples of an explicit mask", {
  m <- matrix(as.numeric(1:12), nrow = 2,
              dimnames = list(c("f1", "f2"), paste0("s", 1:6)))
  meta <- data.frame(sample_id = paste0("s", 1:6),
                     group = c("A", "A", "B", "B", "Pool", "Pool"),
                     is_QC = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE),
                     stringsAsFactors = FALSE)
  qc_mask <- function(column, value) {
    metab_qc_flag_mask(meta, list(qc_flag_column = column, qc_flag_value = value))
  }

  subs <- build_qc_subsets(m, m, meta, "sample_id", is_qc = qc_mask("is_QC", TRUE))
  expect_length(subs, 2)
  expect_identical(subs[[1]]$expr_work, m)
  expect_identical(subs[[2]]$tag, "_noQC")
  expect_identical(colnames(subs[[2]]$expr_work), paste0("s", 1:4))
  expect_identical(colnames(subs[[2]]$expr_filt), paste0("s", 1:4))
  expect_identical(subs[[2]]$meta$sample_id, paste0("s", 1:4))

  # A configured value column is read the way the QC suite reads it.
  subs <- build_qc_subsets(m, m, meta, "sample_id", is_qc = qc_mask("group", "pool"))
  expect_identical(colnames(subs[[2]]$expr_work), paste0("s", 1:4))

  # A mask that flags nobody, or everybody: a single, all-samples subset. The
  # is_QC column does not bring the QC samples back.
  expect_length(build_qc_subsets(m, m, meta, "sample_id", is_qc = rep(FALSE, 6)), 1)
  expect_length(build_qc_subsets(m, m, meta, "sample_id", is_qc = rep(TRUE, 6)), 1)
})

test_that("build_qc_subsets() without a mask keeps the lipidomics reading", {
  m <- matrix(as.numeric(1:8), nrow = 2,
              dimnames = list(c("f1", "f2"), paste0("s", 1:4)))
  meta <- data.frame(sample_id = paste0("s", 1:4),
                     treatment = c("ctrl", "drug", "QC", "qc"),
                     stringsAsFactors = FALSE)
  subs <- build_qc_subsets(m, m, meta, "sample_id")
  expect_length(subs, 2)
  expect_identical(colnames(subs[[2]]$expr_work), c("s1", "s2"))

  # An is_QC column that flags nobody does not switch the treatment rule off.
  meta$is_QC <- FALSE
  expect_identical(colnames(build_qc_subsets(m, m, meta, "sample_id")[[2]]$expr_work),
                   c("s1", "s2"))
  # An is_QC column that flags a sample wins over treatment.
  meta$is_QC <- c(FALSE, FALSE, FALSE, TRUE)
  expect_identical(colnames(build_qc_subsets(m, m, meta, "sample_id")[[2]]$expr_work),
                   c("s1", "s2", "s3"))
  # Neither column: a single subset.
  expect_length(build_qc_subsets(m, m, meta["sample_id"], "sample_id"), 1)

  # With an explicit mask neither column is consulted.
  subs <- build_qc_subsets(m, m, meta, "sample_id",
                           is_qc = c(TRUE, FALSE, FALSE, FALSE))
  expect_identical(colnames(subs[[2]]$expr_work), c("s2", "s3", "s4"))
})

# --- one reading of flag columns ----------------------------------------------------

test_that("read_flag() reads logical, numeric and text flags the same way", {
  expect_identical(read_flag(c(TRUE, FALSE, NA)), c(TRUE, FALSE, NA))
  expect_identical(read_flag(c(1, 0, NA)), c(TRUE, FALSE, NA))
  expect_identical(read_flag(c("TRUE", "true", " True ", "T", "1")), rep(TRUE, 5))
  expect_identical(read_flag(c("FALSE", "false", "F", "0")), rep(FALSE, 4))
  expect_identical(read_flag(factor(c("1", "0"))), c(TRUE, FALSE))
  # Not flags: left unread rather than guessed.
  expect_identical(read_flag(c("yes", "no", "qc", "", NA, "2")), rep(NA, 6))
  expect_identical(isTRUE_vec(c("1", "0", "yes", NA)), c(TRUE, FALSE, FALSE, FALSE))
})

test_that("a QC flag written as text 1/0 means the same to every flag reader", {
  # The readers of the literal flag columns: the sample filter, the name-based
  # biological rule (lipidomics) and drift correction. The metabolomics QC mask
  # is not one of them: it matches a configured value, see
  # test-metab-qc-samples.R.
  ids  <- sprintf("s%02d", 1:16)
  qc   <- rep(c(TRUE, FALSE), 8)                 # first and last-but-one injected
  qc[16] <- TRUE; qc[15] <- FALSE
  base <- data.frame(sample_id = ids, group = ifelse(qc, "mix", "bio"),
                     injection_order = 1:16, stringsAsFactors = FALSE)
  variants <- list(logical = qc, numeric = as.numeric(qc),
                   text_10 = ifelse(qc, "1", "0"),
                   text_tf = ifelse(qc, "TRUE", "FALSE"))
  mat <- withr::with_seed(21, matrix(stats::rnorm(5 * 16, 20, 0.3), nrow = 5,
                                     dimnames = list(sprintf("f%d", 1:5), ids)))
  mat <- sweep(mat, 2, 0.05 * (1:16), FUN = "+")
  cfg <- list(effects = list(samples = "sample_id"),
              preprocessing = list(drift_correction = list(enabled = TRUE)))

  results <- lapply(variants, function(flag) {
    meta <- base
    meta$is_QC <- flag
    list(
      kept     = apply_sample_filter_metab(ids, meta, list(exclude_qc = TRUE), "sample_id"),
      tested   = is_biological_sample(meta, "group", "sample_id"),
      drift_ok = check_drift_preconditions(meta, "injection_order", "is_QC")$can_apply,
      drift    = suppressMessages(apply_drift_correction(mat, meta, cfg))
    )
  })

  ref <- results$logical
  expect_identical(ref$kept, ids[!qc])
  expect_identical(ref$tested, !qc)
  expect_true(ref$drift_ok)
  expect_true(ref$drift$applied)
  expect_false(isTRUE(all.equal(ref$drift$mat, mat)))
  for (nm in names(results)) expect_identical(results[[nm]], ref, info = nm)
})

# --- apply_sample_filter_metab ---------------------------------------------------

test_that("an exclusion rule never keeps a sample whose flag it cannot read", {
  ids   <- paste0("s", 1:5)
  rules <- list(exclude_qc = TRUE, exclude_blanks = TRUE)
  meta  <- data.frame(sample_id = ids,
                      is_QC    = c("0", "1", "0", "0", "0"),
                      is_blank = c(FALSE, FALSE, FALSE, TRUE, FALSE),
                      stringsAsFactors = FALSE)
  expect_identical(apply_sample_filter_metab(ids, meta, rules, "sample_id"),
                   c("s1", "s3", "s5"))

  # Missing, blank or non-flag values: the run stops and names the column.
  for (bad in list(NA, "", "yes", "qc")) {
    broken <- meta
    broken$is_QC[3] <- bad
    expect_error(apply_sample_filter_metab(ids, broken, rules, "sample_id"),
                 "metadata column 'is_QC' must hold TRUE or FALSE", info = format(bad))
  }
  broken <- meta
  broken$is_blank[5] <- NA
  expect_error(apply_sample_filter_metab(ids, broken, rules, "sample_id"),
               "metadata column 'is_blank' must hold TRUE or FALSE")

  # A column is read only by the rule that uses it.
  broken <- meta
  broken$is_QC <- "not a flag"
  expect_identical(apply_sample_filter_metab(ids, broken, list(exclude_blanks = TRUE),
                                             "sample_id"),
                   c("s1", "s2", "s3", "s5"))
  expect_identical(apply_sample_filter_metab(ids, broken, list(), "sample_id"), ids)
  # No flag column: the rule has nothing to act on, as before.
  expect_identical(apply_sample_filter_metab(ids, meta["sample_id"], rules, "sample_id"), ids)
})

# --- mod_met_raw: phase 1 of the sample filter -----------------------------------

.sf_inputs <- function() {
  ids <- c("S1", "S2", "S3", "S4", "Pool1", "Pool2", "Blank1")
  grp <- c("A", "A", "B", "B", "Pool", "Pool", "Blank")
  data_df <- data.frame(Name = paste0("cpd", 1:4), stringsAsFactors = FALSE)
  for (i in seq_along(ids)) data_df[[ids[i]]] <- 100 + i + (1:4)
  meta <- data.frame(sample_id = ids, grp = grp,
                     is_QC = grp == "Pool", is_blank = grp == "Blank",
                     stringsAsFactors = FALSE)
  list(data = data_df, metadata = meta, format = "processed_wide")
}

.sf_config <- function(exclude_after_norm = NULL, exclude_qc = TRUE) {
  list(modes = list(metabolomics = list(
    input   = list(format = "processed_wide"),
    effects = list(samples = "sample_id", color = "grp"),
    qc = list(qc_flag_column = "is_QC", qc_flag_value = TRUE),
    id_columns = list(name_col = "Name"),
    sample_filter = list(enabled = TRUE, exclude_after_norm = exclude_after_norm,
                         rules = list(exclude_qc = exclude_qc, exclude_blanks = TRUE,
                                      exclude_samples = list("S2")))
  )))
}

.sf_raw <- function(config) {
  suppressWarnings(suppressMessages(mod_met_raw(.sf_inputs(), config)))
}

test_that("exclude_after_norm keeps the QC samples in phase 1, nothing else", {
  raw <- .sf_raw(.sf_config(exclude_after_norm = TRUE))
  expect_setequal(colnames(raw$expr_raw), c("S1", "S3", "S4", "Pool1", "Pool2"))
  expect_identical(as.character(raw$meta$sample_id), colnames(raw$expr_raw))
  expect_identical(raw$meta$sample_id[raw$meta$is_QC], c("Pool1", "Pool2"))
})

test_that("without exclude_after_norm the QC samples go when the data is loaded", {
  for (flag in list(NULL, FALSE)) {
    raw <- .sf_raw(.sf_config(exclude_after_norm = flag))
    expect_setequal(colnames(raw$expr_raw), c("S1", "S3", "S4"))
  }
  # exclude_qc: false keeps them, with or without exclude_after_norm.
  for (flag in list(NULL, TRUE)) {
    raw <- .sf_raw(.sf_config(exclude_after_norm = flag, exclude_qc = FALSE))
    expect_setequal(colnames(raw$expr_raw), c("S1", "S3", "S4", "Pool1", "Pool2"))
  }
})

test_that("loading warns once when the configured QC value matches no sample", {
  # The QC warnings one load raises; other warnings are not this test's business.
  qc_warnings <- function(qc) {
    config <- .sf_config(exclude_qc = FALSE)
    config$modes$metabolomics$qc <- qc
    seen <- character(0)
    withCallingHandlers(
      suppressMessages(mod_met_raw(.sf_inputs(), config)),
      warning = function(w) {
        seen <<- c(seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    grep("no sample has the value", seen, value = TRUE)
  }
  unmatched <- qc_warnings(list(qc_flag_column = "grp", qc_flag_value = "reference"))
  expect_length(unmatched, 1L)
  expect_match(unmatched, "'reference' in metadata column 'grp'")
  # A value that matches, or an experiment declared QC-free, loads quietly.
  expect_length(qc_warnings(list(qc_flag_column = "grp", qc_flag_value = "pool")), 0L)
  expect_length(qc_warnings(list(qc_flag_column = NULL, qc_flag_value = NULL)), 0L)
  # A configured column the metadata lacks stops the run at load.
  expect_error(qc_warnings(list(qc_flag_column = "absent", qc_flag_value = "QC")),
               "no such column")
})

# --- mod_metabolomics_qc_pre: plot keys and the QC view ---------------------------

.qcv_fixture <- function(n_per_group = 4) {
  n_bio <- 2 * n_per_group
  ids  <- c(sprintf("S%d", seq_len(n_bio)), "Pool1", "Pool2")
  grp  <- c(rep(c("A", "B"), each = n_per_group), "Pool", "Pool")
  mat  <- withr::with_seed(3, matrix(stats::rnorm(20 * length(ids), 10, 1), nrow = 20))
  dimnames(mat) <- list(sprintf("m%d", 1:20), ids)
  meta <- data.frame(sample_id = ids, condition = grp, is_QC = grp == "Pool",
                     stringsAsFactors = FALSE)
  list(mat = mat, meta = meta, bio = !meta$is_QC)
}

.qcv_pre <- function(fx, keep) {
  list(expr_raw = 2^fx$mat[, keep], expr_filt = 2^fx$mat[, keep],
       expr_log = fx$mat[, keep], expr_work = fx$mat[, keep],
       meta = fx$meta[keep, ],
       row_data = data.frame(feature_id = rownames(fx$mat), stringsAsFactors = FALSE),
       info = list())
}

.qcv_config <- list(modes = list(metabolomics = list(
  effects = list(samples = "sample_id", color = "condition"),
  qc = list(qc_flag_column = "is_QC", qc_flag_value = TRUE),
  de = list(condition_column = "condition")
)))

test_that("the without-QC PCA is keyed _noQC and its file names are unchanged", {
  fx  <- .qcv_fixture()
  pre <- .qcv_pre(fx, rep(TRUE, 10))          # QC samples are part of pre
  out <- withr::local_tempdir()
  res <- suppressWarnings(suppressMessages(mod_metabolomics_qc_pre(pre, .qcv_config, out)))

  expect_true(all(c("pca_1_2_w_qc", "pca_1_3_w_qc",
                    "pca_1_2_noQC", "pca_1_3_noQC") %in% names(res$plots)))
  expect_false(any(c("pca_1_2", "pca_1_3") %in% names(res$plots)))
  expect_true(all(c("PCA_PC1.vs.PC2_w_qc.png", "PCA_PC1.vs.PC2.png",
                    "PCA_PC1.vs.PC3_w_qc.png", "PCA_PC1.vs.PC3.png") %in%
                    basename(res$files)))
  expect_equal(nrow(attr(res$plots$pca_1_2_w_qc, "scores")), 10)
  expect_equal(nrow(attr(res$plots$pca_1_2_noQC, "scores")), 8)
  # The objects handed downstream describe pre: here, all ten samples.
  expect_equal(nrow(res$objects$pca_scores), 10)
})

test_that("a qc_view supplies the with-QC plots; the PCA objects describe pre", {
  fx  <- .qcv_fixture()
  pre <- .qcv_pre(fx, fx$bio)                 # QC samples already removed
  out <- withr::local_tempdir()
  res <- suppressWarnings(suppressMessages(
    mod_metabolomics_qc_pre(pre, .qcv_config, out,
                            qc_view = list(expr_work = fx$mat, expr_filt = 2^fx$mat,
                                           meta = fx$meta))))

  expect_equal(nrow(attr(res$plots$pca_1_2_w_qc, "scores")), 10)
  expect_equal(nrow(attr(res$plots$pca_1_2_noQC, "scores")), 8)
  expect_equal(nrow(res$objects$pca_scores), 8)
  expect_identical(res$objects$pca_scores,
                   attr(res$plots$pca_1_2_noQC, "scores"))

  # A QC config that points elsewhere does not change this: with a view,
  # "without QC" is the analysed sample set, whatever the flag column says.
  cfg_conflict <- .qcv_config
  cfg_conflict$modes$metabolomics$qc <- list(qc_flag_column = "condition",
                                             qc_flag_value = "A")
  out_c <- withr::local_tempdir()
  res_c <- suppressWarnings(suppressMessages(
    mod_metabolomics_qc_pre(pre, cfg_conflict, out_c,
                            qc_view = list(expr_work = fx$mat, expr_filt = 2^fx$mat,
                                           meta = fx$meta))))
  expect_equal(res_c$objects$pca_scores, res$objects$pca_scores)

  # Without the view the same pre has no QC samples to show at all.
  out0 <- withr::local_tempdir()
  res0 <- suppressWarnings(suppressMessages(mod_metabolomics_qc_pre(pre, .qcv_config, out0)))
  expect_false(any(grepl("_noQC$", names(res0$plots))))
  expect_equal(nrow(res0$objects$pca_scores), 8)
})

#' Number of samples drawn in a 3D PCA plotly widget.
.n_points_3d <- function(p) {
  sum(vapply(plotly::plotly_build(p)$x$data, function(tr) length(tr$x), integer(1)))
}

test_that("with a qc_view, every PCA object handed to Shiny shows the samples of pre", {
  # The 3D PCA used to be drawn from the with-QC view, so the Shiny payload
  # paired a 3D PCA that had the pools with metadata that did not.
  skip_if_not_installed("plotly")
  fx  <- .qcv_fixture(n_per_group = 6)        # 12 biological samples + 2 pools
  pre <- .qcv_pre(fx, fx$bio)
  out <- withr::local_tempdir()
  res <- suppressWarnings(suppressMessages(
    mod_metabolomics_qc_pre(pre, .qcv_config, out,
                            qc_view = list(expr_work = fx$mat, expr_filt = 2^fx$mat,
                                           meta = fx$meta))))

  n_meta <- nrow(pre$meta)
  expect_identical(n_meta, 12L)
  expect_false(is.null(res$plots$pca_3d))
  expect_identical(.n_points_3d(res$plots$pca_3d), n_meta)
  expect_identical(nrow(res$objects$pca_scores), n_meta)
  expect_setequal(res$objects$pca_scores$sample, pre$meta$sample_id)
  # The with-QC 2D plot is where the pools are shown.
  expect_identical(nrow(attr(res$plots$pca_1_2_w_qc, "scores")), 14L)

  # Without a view the pools are part of pre, and all three agree on 14.
  pre_all <- .qcv_pre(fx, rep(TRUE, 14))
  out2 <- withr::local_tempdir()
  res2 <- suppressWarnings(suppressMessages(
    mod_metabolomics_qc_pre(pre_all, .qcv_config, out2)))
  expect_identical(.n_points_3d(res2$plots$pca_3d), 14L)
  expect_identical(nrow(res2$objects$pca_scores), 14L)
})

# --- plot titles name the stage they show -----------------------------------------

test_that("build_norm_label() names drift correction only when it ran", {
  applied <- list(sample_norm = "pqn", transform = "log2", scaling = "none")
  expect_identical(build_norm_label(applied), "PQN + log2")
  expect_identical(build_norm_label(c(applied, drift_applied = FALSE)), "PQN + log2")
  expect_identical(build_norm_label(c(applied, drift_applied = TRUE)),
                   "PQN + log2 + LOESS drift correction")
})
