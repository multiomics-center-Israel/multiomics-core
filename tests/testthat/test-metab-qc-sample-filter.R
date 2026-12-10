# tests/testthat/test-metab-qc-sample-filter.R
#
# QC samples in the metabolomics sample filter and QC diagnostics:
#   - metab_qc_flag_mask() is the one reader of qc.qc_flag_column /
#     qc.qc_flag_value for the QC views;
#   - build_qc_subsets() uses it, and still honours treatment == "qc";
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

test_that("metab_qc_flag_mask() reads the configured flag column and value", {
  meta <- data.frame(
    sample_id = paste0("s", 1:6),
    is_QC     = c(FALSE, FALSE, TRUE, NA, TRUE, FALSE),
    flag_txt  = c("true", "1", "TRUE", "no", NA, "qc"),
    treatment = c("A", "B", "QC", " qc ", "pool", NA),
    stringsAsFactors = FALSE
  )
  # Default: the logical is_QC column; a missing flag is not QC.
  expect_identical(metab_qc_flag_mask(meta),
                   c(FALSE, FALSE, TRUE, FALSE, TRUE, FALSE))
  expect_identical(metab_qc_flag_mask(meta, list()), metab_qc_flag_mask(meta))
  # Text column: "true"/"1" in any case, or the flag value ("qc" by default).
  expect_identical(metab_qc_flag_mask(meta, list(qc_flag_column = "flag_txt")),
                   c(TRUE, TRUE, TRUE, FALSE, FALSE, TRUE))
  # A value column: only an exact, case-insensitive, trimmed match counts.
  expect_identical(metab_qc_flag_mask(meta, list(qc_flag_column = "treatment")),
                   c(FALSE, FALSE, TRUE, TRUE, FALSE, FALSE))
  expect_identical(
    metab_qc_flag_mask(meta, list(qc_flag_column = "treatment", qc_flag_value = "Pool")),
    c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE))
  # Column not in the metadata: NULL, which callers report as "no flag column".
  expect_null(metab_qc_flag_mask(meta, list(qc_flag_column = "absent")))
  expect_null(metab_qc_flag_mask(meta[, c("sample_id", "treatment")]))
})

# --- build_qc_subsets -----------------------------------------------------------

test_that("build_qc_subsets() splits off the flagged QC samples", {
  m <- matrix(as.numeric(1:12), nrow = 2,
              dimnames = list(c("f1", "f2"), paste0("s", 1:6)))
  meta <- data.frame(sample_id = paste0("s", 1:6),
                     group = c("A", "A", "B", "B", "Pool", "Pool"),
                     is_QC = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE),
                     stringsAsFactors = FALSE)

  subs <- build_qc_subsets(m, m, meta, "sample_id")
  expect_length(subs, 2)
  expect_identical(subs[[1]]$expr_work, m)
  expect_identical(subs[[2]]$tag, "_noQC")
  expect_identical(colnames(subs[[2]]$expr_work), paste0("s", 1:4))
  expect_identical(colnames(subs[[2]]$expr_filt), paste0("s", 1:4))
  expect_identical(subs[[2]]$meta$sample_id, paste0("s", 1:4))

  # A configured value column is read the way the QC suite reads it.
  subs <- build_qc_subsets(m, m, meta[, c("sample_id", "group")], "sample_id",
                           qc_cfg = list(qc_flag_column = "group",
                                         qc_flag_value = "pool"))
  expect_identical(colnames(subs[[2]]$expr_work), paste0("s", 1:4))

  # No flag column and nothing configured: a single, all-samples subset.
  expect_length(build_qc_subsets(m, m, meta[, c("sample_id", "group")], "sample_id"), 1)
  # Every sample flagged: no "without QC" subset.
  meta$is_QC <- TRUE
  expect_length(build_qc_subsets(m, m, meta, "sample_id"), 1)
})

test_that("build_qc_subsets() still honours treatment == 'qc' without a flag", {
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
})

test_that("conflicting QC indicators: the flag column wins over treatment", {
  m <- matrix(as.numeric(1:8), nrow = 2,
              dimnames = list(c("f1", "f2"), paste0("s", 1:4)))
  # treatment calls s3 and s4 QC; is_QC flags s4 only.
  meta <- data.frame(sample_id = paste0("s", 1:4),
                     treatment = c("ctrl", "drug", "qc", "qc"),
                     is_QC     = c(FALSE, FALSE, FALSE, TRUE),
                     stringsAsFactors = FALSE)
  subs <- build_qc_subsets(m, m, meta, "sample_id")
  expect_identical(colnames(subs[[2]]$expr_work), c("s1", "s2", "s3"))
  # Pointing qc_flag_column at treatment makes that column the indicator.
  subs <- build_qc_subsets(m, m, meta, "sample_id",
                           qc_cfg = list(qc_flag_column = "treatment"))
  expect_identical(colnames(subs[[2]]$expr_work), c("s1", "s2"))
})

# --- apply_sample_filter_metab ---------------------------------------------------

test_that("the sample filter reads is_QC / is_blank flags without tripping on NA or text", {
  ids   <- paste0("s", 1:5)
  rules <- list(exclude_qc = TRUE, exclude_blanks = TRUE)
  meta  <- data.frame(sample_id = ids,
                      is_QC    = c(FALSE, TRUE, NA, FALSE, FALSE),
                      is_blank = c(FALSE, FALSE, FALSE, TRUE, NA))
  expect_identical(apply_sample_filter_metab(ids, meta, rules, "sample_id"),
                   c("s1", "s3", "s5"))
  # Text flags, as a spreadsheet export gives them.
  meta$is_QC    <- c("FALSE", "TRUE", "", "false", NA)
  meta$is_blank <- c("FALSE", "FALSE", "FALSE", "TRUE", "FALSE")
  expect_identical(apply_sample_filter_metab(ids, meta, rules, "sample_id"),
                   c("s1", "s3", "s5"))
  # Rules switched off: the flags are not read.
  expect_identical(apply_sample_filter_metab(ids, meta, list(), "sample_id"), ids)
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

# --- mod_metabolomics_qc_pre: plot keys and the QC view ---------------------------

.qcv_fixture <- function() {
  ids  <- c(sprintf("S%d", 1:8), "Pool1", "Pool2")
  grp  <- c(rep(c("A", "B"), each = 4), "Pool", "Pool")
  mat  <- withr::with_seed(3, matrix(stats::rnorm(20 * 10, 10, 1), nrow = 20))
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

# --- plot titles name the stage they show -----------------------------------------

test_that("build_norm_label() names drift correction only when it ran", {
  applied <- list(sample_norm = "pqn", transform = "log2", scaling = "none")
  expect_identical(build_norm_label(applied), "PQN + log2")
  expect_identical(build_norm_label(c(applied, drift_applied = FALSE)), "PQN + log2")
  expect_identical(build_norm_label(c(applied, drift_applied = TRUE)),
                   "PQN + log2 + LOESS drift correction")
})
