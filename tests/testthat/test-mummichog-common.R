# tests/testthat/test-mummichog-common.R
#
# Unit tests for the helpers the whole mummichog stage shares (06c): regrouping
# the stage's flat file list by contrast and reading each contrast's pathway
# table, refusing result files of the removed python engine, feature-id
# resolution, and the config value checks. The R engine's result files come
# from the hand-written fixture in helper-mummichog-ma.R. All data synthetic.

# Every file under a run's mummichog_pinned/ directory, as the stage tracks them.
.pinned_files <- function(dir) {
  list.files(file.path(dir, "mummichog_pinned"), recursive = TRUE,
             full.names = TRUE)
}

test_that("read_mummichog_pathways_by_contrast recovers original labels from the map", {
  dir <- withr::local_tempdir()
  ma_evidence_fixture(dir, contrast = "HL_LL")
  ma_evidence_fixture(dir, contrast = "LL_HL", fet = c(0.3, 0.004))
  # A contrast the engine recorded as failed has no pathway table.
  failed <- file.path(dir, "mummichog_pinned", "NoData", "metaboanalyst")
  write_mummichog_ma_failure(failed, "no data", "synthetic failure")
  # map the sanitised dirs back to the real (space-containing) contrast labels
  readr::write_tsv(
    data.frame(dir      = c("HL_LL", "LL_HL", "NoData"),
               contrast = c("HL vs LL", "LL vs HL", "no data")),
    file.path(dir, "mummichog_pinned", "contrasts.tsv"))

  res <- read_mummichog_pathways_by_contrast(.pinned_files(dir))
  # keyed by ORIGINAL labels; the contrast with no pathway table is omitted
  expect_setequal(names(res), c("HL vs LL", "LL vs HL"))
  expect_s3_class(res[["HL vs LL"]], "data.frame")
  expect_identical(res[["LL vs HL"]]$FET, c(0.3, 0.004))
  expect_false(is.null(attr(res[["HL vs LL"]], "ma_info")))
})

test_that("read_mummichog_pathways_by_contrast falls back to dir names without a map", {
  dir <- withr::local_tempdir()
  ma_evidence_fixture(dir, contrast = "A_vs_B")
  ma_evidence_fixture(dir, contrast = "C_vs_D")
  files <- c(.pinned_files(dir), file.path(dir, "stray.txt"))  # not under a contrast dir

  res <- read_mummichog_pathways_by_contrast(files)
  expect_setequal(names(res), c("A_vs_B", "C_vs_D"))  # sanitised dir names
  expect_s3_class(res[["A_vs_B"]], "data.frame")

  expect_length(read_mummichog_pathways_by_contrast(character(0)), 0)
  expect_length(read_mummichog_pathways_by_contrast(NULL), 0)
})

test_that("python engine result files are refused with an explanation, not skipped", {
  dir <- withr::local_tempdir()
  ma_evidence_fixture(dir, contrast = "HL_vs_LL")
  tables <- file.path(dir, "mummichog_pinned", "LL_vs_HL", "v2", "1.run", "tables")
  dir.create(tables, recursive = TRUE)
  writeLines(c("pathway\toverlap_size\tpathway_size\tp-value", "P\t1\t2\t0.01"),
             file.path(tables, "mcg_pathwayanalysis_LL_vs_HL.tsv"))
  err <- tryCatch(read_mummichog_pathways_by_contrast(.pinned_files(dir)),
                  error = conditionMessage)
  expect_match(err, "removed python engine", fixed = TRUE)
  expect_match(err, "mcg_pathwayanalysis_LL_vs_HL.tsv", fixed = TRUE)
  expect_match(err, .MMC_PYTHON_ENGINE_TAG, fixed = TRUE)
  # A python table on its own is refused too: never an empty result.
  expect_error(read_mummichog_pathways_by_contrast(
    list.files(tables, full.names = TRUE)), "removed python engine")
})

test_that("only python engine files are recognised as python results", {
  py <- c("/r/mummichog_pinned/A_vs_B/v2/1.run/tables/ListOfEmpiricalCompounds.tsv",
          "C:\\r\\mummichog_pinned\\A\\v2\\x\\result.html",
          "/elsewhere/mcg_pathwayanalysis_A.tsv",
          "/elsewhere/mcg_modularanalysis_A.tsv")
  r <- c("/r/mummichog_pinned/A_vs_B/metaboanalyst/ma_pathway_results.tsv",
         "/r/mummichog_pinned/contrasts.tsv",
         "/r/mummichog_pinned/mummichog_summary_A_vs_B.tsv",
         "/r/mummichog_pinned/v2_contrast/metaboanalyst/ma_input.tsv")
  expect_true(all(.mmc_is_python_result(py)))
  expect_false(any(.mmc_is_python_result(r)))
})

test_that("pipe_metabolomics adds the mummichog targets only when enabled", {
  skip_if_not_installed("targets")
  withr::local_package("targets")
  on  <- pipe_metabolomics(chosen_norm = "pqn", mummichog_enabled = TRUE)
  off <- pipe_metabolomics(chosen_norm = "pqn", mummichog_enabled = FALSE)
  # enabling adds _pre and _de_res (the feature population mummichog reads),
  # _pinned_files (the format="file" per-contrast run), _report_pathways,
  # _report_files, _sections and _exports; disabled adds NULL stubs for
  # _report_pathways, _report_files, _sections and _exports (the Shiny payload
  # names the exports in both branches) -> net +3
  expect_equal(length(on) - length(off), 3L)

  # the stage lives in analysis_core, so it is also present in multiomics runs
  # (skip_outputs = TRUE)
  mo_on  <- pipe_metabolomics(chosen_norm = "pqn", skip_outputs = TRUE, mummichog_enabled = TRUE)
  mo_off <- pipe_metabolomics(chosen_norm = "pqn", skip_outputs = TRUE, mummichog_enabled = FALSE)
  expect_equal(length(mo_on) - length(mo_off), 3L)
})

test_that("feature ids resolve as feature_id, then Metabolite, then row names", {
  both <- data.frame(feature_id = c("a", "b"), Metabolite = c("m1", "m2"),
                     stringsAsFactors = FALSE)
  expect_identical(mmc_feature_ids(both), c("a", "b"))

  met <- data.frame(Metabolite = c("m1", "m2"), stringsAsFactors = FALSE)
  rownames(met) <- c("r1", "r2")
  expect_identical(mmc_feature_ids(met), c("m1", "m2"))

  bare <- data.frame(x = 1:2)
  rownames(bare) <- c("r1", "r2")
  expect_identical(mmc_feature_ids(bare), c("r1", "r2"))
})

test_that("the feature-id source names the column the ids came from", {
  both <- data.frame(feature_id = c("a", "b"), Metabolite = c("m1", "m2"),
                     stringsAsFactors = FALSE)
  expect_identical(mmc_feature_id_source(both), "feature_id")

  met <- data.frame(Metabolite = c("m1", "m2"), stringsAsFactors = FALSE)
  expect_identical(mmc_feature_id_source(met), "Metabolite")

  # row-name ids come from no column
  bare <- data.frame(x = 1:2)
  rownames(bare) <- c("r1", "r2")
  expect_identical(mmc_feature_id_source(bare), NA_character_)
})

test_that(".mmc_as_seed accepts whole numbers in range and returns an integer", {
  expect_identical(.mmc_as_seed(0), 0L)
  expect_identical(.mmc_as_seed(7), 7L)
  expect_identical(.mmc_as_seed(7L), 7L)
  expect_identical(.mmc_as_seed(.Machine$integer.max), .Machine$integer.max)
})

test_that(".mmc_as_seed refuses values as.integer() would quietly change", {
  bad <- list(1.5, NA, NA_integer_, NA_real_, Inf, -Inf, NaN, -1,
              .Machine$integer.max + 1, "7", TRUE, c(1, 2), numeric(0), NULL)
  for (x in bad) {
    expect_error(.mmc_as_seed(x, key = "gsea_seed"), "gsea_seed",
                 info = paste(deparse(x), collapse = ""))
  }
})

test_that(".mmc_as_flag coerces boolean spellings and refuses anything else", {
  expect_null(.mmc_as_flag(NULL, "force_primary_ion"))
  expect_true(.mmc_as_flag(TRUE, "force_primary_ion"))
  expect_false(.mmc_as_flag(FALSE, "force_primary_ion"))
  # YAML may pass a quoted value as a string
  expect_true(.mmc_as_flag("true", "force_primary_ion"))
  expect_true(.mmc_as_flag("Yes", "force_primary_ion"))
  expect_false(.mmc_as_flag("false", "force_primary_ion"))
  expect_false(.mmc_as_flag("no", "force_primary_ion"))
  expect_false(.mmc_as_flag(0, "force_primary_ion"))
  # never a silent FALSE on a typo
  expect_error(.mmc_as_flag("ture", "force_primary_ion"), "force_primary_ion")
  expect_error(.mmc_as_flag("maybe", "force_primary_ion"), "force_primary_ion")
  expect_error(.mmc_as_flag(NA, "force_primary_ion"), "force_primary_ion")
  expect_error(.mmc_as_flag(c(TRUE, FALSE), "force_primary_ion"), "force_primary_ion")
})
