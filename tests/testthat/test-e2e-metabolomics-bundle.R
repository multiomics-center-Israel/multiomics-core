# tests/testthat/test-e2e-metabolomics-bundle.R
#
# End-to-end check that a single-omics metabolomics run writes its omics bundle
# through {targets}: metab_bundle is built by tar_make() in an isolated temp
# project and store (run_omic_e2e(), helper-e2e.R), then validated and read
# back. Uses the shipped synthetic metabolomics data and fixture as they are:
# pqn + limma, enrichment and mummichog off, so no enrichment parts are expected.
#
# Heavy + opt-in: set RUN_E2E_OMICS=1. Kept in its own file so it can be run
# alone, e.g. on Windows.

test_that("a single-omics metabolomics run writes a valid bundle through tar_make()", {
  if (!e2e_should_run()) skip("Set RUN_E2E_OMICS=1 to run the heavy end-to-end omic tests.")
  skip_if_not_installed("limma")

  res  <- run_omic_e2e("e2e_metabolomics_config.yaml",
                       e2e_stage_shipped("example_metabolomics/metabolomics", "metabolomics"),
                       c("metab_bundle", "metab_de_res", "metab_pre"))
  path <- res$values[["metab_bundle"]]
  de   <- res$values[["metab_de_res"]]
  pre  <- res$values[["metab_pre"]]

  # Stored under <paths.out>/bundles/metabolomics/, beside the Results_ folder.
  norm <- function(p) normalizePath(p, winslash = "/", mustWork = TRUE)
  expect_true(dir.exists(path))
  expect_identical(norm(dirname(path)),
                   norm(file.path(res$proj, res$config$paths$out, "bundles", "metabolomics")))
  expect_false(grepl("/Results_", norm(path), fixed = TRUE))

  # Every checksum is verified on read.
  b <- read_omics_bundle(path)
  expect_identical(b$manifest$omics, "metabolomics")
  expect_identical(b$manifest$project, res$config$project$name)

  # The run's scientific objects, unchanged; plots, paths and the model out.
  expect_named(b$parts, c("pre", "de", "config"))
  expect_identical(b$parts$pre$expr_unscaled, pre$expr_unscaled)
  expect_false(any(c("de_model", "plots", "files") %in% names(b$parts$de)))
  for (f in c("de_tables", "summary_df", "method", "contrasts", "de_input")) {
    expect_identical(b$parts$de[[f]], de[[f]], info = f)
  }
  # The tested matrix and the contrast direction are recorded, not inferred.
  expect_identical(b$parts$de$de_input$matrix, "expr_unscaled")
  expect_true(all(b$parts$de$de_input$samples %in% colnames(pre$expr_unscaled)))
  expect_identical(b$parts$de$contrasts$label, names(de$de_tables))
  expect_identical(nrow(list_omics_bundles(file.path(res$proj, res$config$paths$out),
                                           omics = "metabolomics")), 1L)

  # An unchanged rerun of the same store executes nothing: the bundle and every
  # input it is built from, the output-folder target included, are skipped, so
  # no second bundle is written. metab_de_res writes its plots into the output
  # folder, which used to put it out of date on every rerun.
  e2e_expect_cached_rerun(res, "metab_bundle", "metabolomics",
                          upstream = c("metab_out_dir", "metab_pre", "metab_de_res",
                                       "metab_enrichment_res"))

  # An explicitly tracked output is still tracked: with the bundle folder moved
  # away the bundle target is out of date, and with it back it is not.
  outdated <- function() {
    e2e_in_sandbox(res, function(store) {
      targets::tar_outdated(names = tidyselect::all_of("metab_bundle"), store = store,
                            callr_function = NULL)
    })
  }
  moved <- paste0(path, "_moved")
  expect_true(file.rename(path, moved))
  expect_true("metab_bundle" %in% outdated())
  expect_true(file.rename(moved, path))
  expect_length(outdated(), 0L)
})
