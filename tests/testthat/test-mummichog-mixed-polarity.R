# tests/testthat/test-mummichog-mixed-polarity.R
#
# ionization_mode: mixed. Each feature's polarity is read from a configured
# annotation column (06i), and the engine analyses both polarities of a
# contrast JOINTLY: one analysis, one report section, labelled by its contrast.
# That the joint run matches MetaboAnalystR, and that one EC can hold features
# of both polarities, is checked end to end in test-mummichog-ma-integration.R.
# All data are synthetic.


# ---- polarity parsing ------------------------------------------------------------

test_that("mmc_feature_polarity reads ion labels and plain words", {
  rd <- data.frame(ion = c("[M+H]+1", "[M-H]-1", "[M+2H]2+", "[M-2H]-2",
                           "[M]+", " [M+Cl]- ", "Positive", "neg"),
                   stringsAsFactors = FALSE)
  expect_identical(mmc_feature_polarity(rd, "ion"),
                   c("positive", "negative", "positive", "negative",
                     "positive", "negative", "positive", "negative"))
})

test_that("mmc_feature_polarity stops instead of assuming a polarity", {
  ok <- data.frame(ion = c("[M+H]+1", "[M-H]-1"), stringsAsFactors = FALSE)
  expect_error(mmc_feature_polarity(ok, NULL), "needs polarity_column")
  expect_error(mmc_feature_polarity(ok, "Polarity"), "not a column")
  for (bad in list(NA_character_, "", "[M+H]", "M+H", "unknown")) {
    rd <- data.frame(ion = c("[M+H]+1", bad), stringsAsFactors = FALSE)
    expect_error(mmc_feature_polarity(rd, "ion"), "no readable polarity")
  }
})

# ---- one section per contrast -----------------------------------------------------

test_that("a mixed run gives one section per contrast, never one per polarity", {
  dir <- withr::local_tempdir()
  # A contrast whose own name reads like a polarity label stays one contrast.
  f <- ma_evidence_fixture(dir, contrast = "HL_vs_LL")
  label <- "HL_vs_LL, positive ions"
  readr::write_tsv(data.frame(dir = "HL_vs_LL", contrast = label),
                   file.path(dir, "mummichog_pinned", "contrasts.tsv"))
  files <- list.files(file.path(dir, "mummichog_pinned"), recursive = TRUE,
                      full.names = TRUE)
  pw <- read_mummichog_pathways_by_contrast(files)
  expect_identical(names(pw), label)
  secs <- suppressWarnings(suppressMessages(build_mummichog_report_sections(
    pw, f$config, files = files, row_data = f$row_data,
    de_res = list(de_tables = stats::setNames(list(f$de), label)),
    model = f$model)))
  expect_identical(names(secs), label)
  s <- secs[[label]]
  expect_identical(s$de_contrast, label)
  expect_match(s$subtitle, "all features$")
  expect_null(s$polarity)
  # the run record says the analysis was a joint mixed one
  expect_identical(s$ma_info$params$ionization_mode, "mixed")
})
