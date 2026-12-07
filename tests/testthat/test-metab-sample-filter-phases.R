# tests/testthat/test-metab-sample-filter-phases.R
#
# Two-phase metabolomics sample filter (mod_met_raw):
#   - with exclude_after_norm: true, QC/pool samples are kept in phase 1 (for
#     normalization and the QC views) while blanks and exclude_samples are
#     removed at once;
#   - without it, exclude_qc removes the pools in phase 1;
#   - an is_QC flag is derived from the group column when the metadata has none.
# All data are synthetic.

.sf_inputs <- function() {
  ids <- c("S1", "S2", "S3", "S4", "Pool1", "Pool2", "Blank1")
  grp <- c("A", "A", "B", "B", "Pool", "Pool", "Blank")
  data_df <- data.frame(Name = paste0("cpd", 1:4), stringsAsFactors = FALSE)
  for (i in seq_along(ids)) data_df[[ids[i]]] <- 100 + i + (1:4)
  meta <- data.frame(sample_id = ids, grp = grp,
                     is_blank = grp == "Blank", stringsAsFactors = FALSE)
  list(data = data_df, metadata = meta, format = "processed_wide")
}

.sf_config <- function(exclude_after_norm) {
  list(modes = list(metabolomics = list(
    input   = list(format = "processed_wide"),
    effects = list(samples = "sample_id", color = "grp"),
    id_columns = list(name_col = "Name"),
    sample_filter = list(enabled = TRUE, exclude_after_norm = exclude_after_norm,
                         rules = list(exclude_qc = TRUE, exclude_blanks = TRUE,
                                      exclude_samples = list("S2")))
  )))
}

test_that("exclude_after_norm keeps pools in phase 1 but drops named samples now", {
  raw <- suppressWarnings(suppressMessages(mod_met_raw(.sf_inputs(), .sf_config(TRUE))))
  expect_setequal(colnames(raw$expr_raw), c("S1", "S3", "S4", "Pool1", "Pool2"))
  expect_true("is_QC" %in% colnames(raw$meta))
  expect_identical(raw$meta$sample_id[raw$meta$is_QC], c("Pool1", "Pool2"))
})

test_that("without exclude_after_norm the pools go in phase 1", {
  raw <- suppressWarnings(suppressMessages(mod_met_raw(.sf_inputs(), .sf_config(FALSE))))
  expect_setequal(colnames(raw$expr_raw), c("S1", "S3", "S4"))
})
