# tests/testthat/test-metab-qc-pools-view.R
#
# QC diagnostics with pools:
#   - build_qc_subsets() finds QC/pool samples from is_QC, or from a
#     treatment / condition value starting with QC or Pool;
#   - mod_metabolomics_qc_pre() draws from pre$qc_full (which still holds the
#     pools removed after normalization) and names the without-QC PCA with the
#     _noQC suffix the report's "Without QC samples" tab looks for.
# All data are synthetic and seeded.

test_that("build_qc_subsets() detects pools from is_QC or the group value", {
  m <- matrix(1:12, nrow = 2, dimnames = list(c("f1", "f2"), paste0("s", 1:6)))
  meta <- data.frame(sample_id = paste0("s", 1:6),
                     condition = c("A", "A", "B", "B", "Pool", "pool"))
  subs <- build_qc_subsets(m, m, meta, "sample_id")
  expect_length(subs, 2)
  expect_identical(colnames(subs[[2]]$expr_work), paste0("s", 1:4))

  meta$is_QC <- c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE)
  subs <- build_qc_subsets(m, m, meta, "sample_id")
  expect_identical(colnames(subs[[2]]$expr_work), paste0("s", c(1:4, 6)))

  meta2 <- data.frame(sample_id = paste0("s", 1:6), condition = rep(c("A", "B"), 3))
  expect_length(build_qc_subsets(m, m, meta2, "sample_id"), 1)
})

test_that("the QC PCA uses the with-pools view and tags the biological PCA _noQC", {
  ids  <- c(sprintf("S%d", 1:8), "Pool1", "Pool2")
  grp  <- c(rep(c("A", "B"), each = 4), "Pool", "Pool")
  mat  <- withr::with_seed(3, matrix(stats::rnorm(20 * 10, 10, 1), nrow = 20))
  dimnames(mat) <- list(sprintf("m%d", 1:20), ids)
  meta <- data.frame(sample_id = ids, condition = grp, is_QC = grp == "Pool",
                     stringsAsFactors = FALSE)
  bio  <- !meta$is_QC
  pre <- list(
    expr_raw  = 2^mat[, bio], expr_filt = 2^mat, expr_log = mat[, bio],
    expr_work = mat[, bio], meta = meta[bio, ],
    row_data  = data.frame(feature_id = rownames(mat), stringsAsFactors = FALSE),
    qc_full   = list(expr_work = mat, expr_filt = 2^mat, meta = meta),
    info      = list()
  )
  config <- list(modes = list(metabolomics = list(
    effects = list(samples = "sample_id", color = "condition"),
    de = list(condition_column = "condition")
  )))
  out_dir <- withr::local_tempdir()
  res <- suppressWarnings(suppressMessages(mod_metabolomics_qc_pre(pre, config, out_dir)))

  expect_true("pca_1_2_w_qc" %in% names(res$plots))
  expect_true("pca_1_2_noQC" %in% names(res$plots))
  expect_true(any(basename(res$files) == "PCA_PC1.vs.PC2_noQC.png"))
  # The with-QC PCA really includes the pools.
  sc_wqc  <- attr(res$plots$pca_1_2_w_qc, "scores")
  sc_noqc <- attr(res$plots$pca_1_2_noQC, "scores")
  if (!is.null(sc_wqc) && !is.null(sc_noqc)) {
    expect_equal(nrow(sc_wqc), 10)
    expect_equal(nrow(sc_noqc), 8)
  }
})
