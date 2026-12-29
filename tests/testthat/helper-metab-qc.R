# tests/testthat/helper-metab-qc.R
#
# Synthetic, seeded fixtures for the metabolomics QC module and its Shiny QC
# views (test-metab-qc-sample-filter.R, test-metab-shiny-qc-views.R).

# Biological samples S1.., two pooled QC samples Pool1/Pool2 flagged in is_QC.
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

# A pre object holding the columns `keep` of a fixture's matrix.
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
