# tests/testthat/test-e2e-proteomics-bundle.R
#
# End-to-end check that a single-omics proteomics run writes its omics bundle
# through {targets}: prot_bundle is built by tar_make() in an isolated temp
# project and store (run_omic_e2e(), helper-e2e.R), then validated and read
# back. Uses the shipped synthetic proteomics data and fixture as they are:
# pathway analysis is disabled there, so no enrichment parts are expected.
#
# Heavy + opt-in: set RUN_E2E_OMICS=1. Kept in its own file so it can be run
# alone, e.g. on Windows.

test_that("a single-omics proteomics run writes a valid bundle through tar_make()", {
  if (!e2e_should_run()) skip("Set RUN_E2E_OMICS=1 to run the heavy end-to-end omic tests.")
  skip_if_not_installed("limma")

  res  <- run_omic_e2e("e2e_proteomics_config.yaml",
                       e2e_stage_shipped("example_proteomics/proteomics", "proteomics"),
                       c("prot_bundle", "prot_de_res"))
  path <- res$values[["prot_bundle"]]
  de   <- res$values[["prot_de_res"]]

  # Stored under <paths.out>/bundles/proteomics/, beside the Results_ folder.
  norm <- function(p) normalizePath(p, winslash = "/", mustWork = TRUE)
  expect_true(dir.exists(path))
  expect_identical(norm(dirname(path)),
                   norm(file.path(res$proj, res$config$paths$out, "bundles", "proteomics")))
  expect_false(grepl("/Results_", norm(path), fixed = TRUE))

  # Every checksum is verified on read.
  b <- read_omics_bundle(path)
  expect_identical(b$manifest$omics, "proteomics")
  expect_identical(b$manifest$project, res$config$project$name)

  # The run's scientific objects, unchanged; model objects out; no enrichment
  # parts, since this fixture runs none.
  expect_named(b$parts, c("pre", "de", "config"))
  expect_false(any(c("de_model", "runs") %in% names(b$parts$de)))
  for (f in c("summary_df", "runs_de_tables", "imputations", "method", "contrasts")) {
    expect_identical(b$parts$de[[f]], de[[f]], info = f)
  }
  expect_false(".config_path" %in% names(b$parts$config))
  expect_identical(nrow(list_omics_bundles(file.path(res$proj, res$config$paths$out),
                                           omics = "proteomics")), 1L)

  # An unchanged rerun of the same store executes nothing: the bundle and every
  # input it is built from, the output-folder target included, are skipped, so
  # no second bundle is written.
  e2e_expect_cached_rerun(res, "prot_bundle", "proteomics",
                          upstream = c("prot_out_dir", "prot_pre", "prot_de_res",
                                       "prot_pathway_res", "prot_pathway_pooled_res"))
})
