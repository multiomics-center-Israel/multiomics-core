# tests/testthat/test-metab-feature-selection-per-contrast.R
#
# Per-contrast RF / PLS-DA:
#   - subset_pre_for_contrast() keeps only the two groups' samples, in every
#     sample matrix of pre and in pre$meta;
#   - with more than one contrast, mod_metabolomics_feature_selection() adds
#     one two-group fit per contrast (by_contrast) next to the unchanged
#     all-groups fit, with suffixed files;
#   - one contrast, or feature_selection_per_contrast: false, gives no
#     per-contrast fits.
# All data are synthetic and seeded.

.fs_fixture <- function() {
  groups <- rep(c("A", "B", "C"), each = 5)
  ids    <- sprintf("S%02d", seq_along(groups))
  mat <- withr::with_seed(7, matrix(stats::rnorm(25 * length(ids), 10, 1), nrow = 25))
  dimnames(mat) <- list(sprintf("m%d", 1:25), ids)
  mat[1:3, groups == "B"] <- mat[1:3, groups == "B"] + 3
  mat[4:6, groups == "C"] <- mat[4:6, groups == "C"] + 3
  meta <- data.frame(sample_id = ids, grp = groups, stringsAsFactors = FALSE)
  list(expr_raw = 2^mat, expr_filt = 2^mat, expr_unscaled = mat, expr_work = mat,
       meta = meta,
       row_data = data.frame(feature_id = rownames(mat), Name = rownames(mat),
                             stringsAsFactors = FALSE))
}

.fs_config <- function(per_contrast = NULL, plsda = FALSE) {
  m <- list(
    effects = list(samples = "sample_id", color = "grp"),
    de      = list(condition_column = "grp"),
    rf      = list(run_rf = TRUE, n_trees = 100, seed = 1, top_n = 5),
    plsda   = list(run_plsda = plsda, vip_top_n = 5)
  )
  if (!is.null(per_contrast)) m$feature_selection_per_contrast <- per_contrast
  list(modes = list(metabolomics = m))
}

.fs_contrasts <- data.frame(Factor = "grp", Numerator = c("B", "C"),
                            Denominator = c("A", "A"),
                            Contrast_name = c("B_vs_A", "C vs A"),
                            stringsAsFactors = FALSE)

.run_fs <- function(config, contrasts, out_dir) {
  suppressWarnings(suppressMessages(
    mod_metabolomics_feature_selection(.fs_fixture(), config, out_dir,
                                       contrast_table = contrasts)))
}


test_that("subset_pre_for_contrast() keeps the two groups in every sample matrix", {
  pre <- .fs_fixture()
  sub <- subset_pre_for_contrast(pre, .fs_config(), "B", "A")
  keep <- pre$meta$sample_id[pre$meta$grp %in% c("A", "B")]
  for (nm in c("expr_raw", "expr_filt", "expr_unscaled", "expr_work")) {
    expect_identical(colnames(sub[[nm]]), keep, info = nm)
    expect_identical(rownames(sub[[nm]]), rownames(pre[[nm]]), info = nm)
  }
  expect_setequal(sub$meta$grp, c("A", "B"))
  expect_identical(sub$row_data, pre$row_data)
  expect_error(subset_pre_for_contrast(pre, .fs_config(), "B", "A", group_col = "nope"),
               "lacks column")
})

test_that("several contrasts add one two-group fit per contrast", {
  skip_if_not(requireNamespace("ranger", quietly = TRUE) ||
                requireNamespace("randomForest", quietly = TRUE))
  out_dir <- withr::local_tempdir()
  res <- .run_fs(.fs_config(), .fs_contrasts, out_dir)

  # All-groups fit unchanged: original file names.
  expect_false(is.null(res$rf))
  expect_true(any(basename(res$files) == "rf_importance.tsv"))

  expect_identical(names(res$by_contrast), c("B_vs_A", "C vs A"))
  expect_true(any(basename(res$files) == "rf_importance_B_vs_A.tsv"))
  expect_true(any(basename(res$files) == "rf_importance_C_vs_A.tsv"))
  expect_true(all(file.exists(res$files)))

  # The B-vs-A fit ranks the features that separate B from A on top.
  imp <- res$by_contrast$B_vs_A$rf$importance_df
  expect_false(is.null(imp))
  top <- imp$feature_id[order(-imp$importance)][1:3]
  expect_true(length(intersect(top, c("m1", "m2", "m3"))) >= 2)
})

test_that("one contrast, or the config switch, gives no per-contrast fits", {
  skip_if_not(requireNamespace("ranger", quietly = TRUE) ||
                requireNamespace("randomForest", quietly = TRUE))
  res1 <- .run_fs(.fs_config(), .fs_contrasts[1, ], withr::local_tempdir())
  expect_length(res1$by_contrast, 0)

  res_off <- .run_fs(.fs_config(per_contrast = FALSE), .fs_contrasts,
                     withr::local_tempdir())
  expect_length(res_off$by_contrast, 0)
  expect_false(is.null(res_off$rf))
})
