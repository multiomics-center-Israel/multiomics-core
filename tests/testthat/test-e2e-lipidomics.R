# tests/testthat/test-e2e-lipidomics.R
#
# End-to-end regression test: run the lipidomics pipeline for real via
# tar_make() on the repo's shipped synthetic data, through _targets.R, and
# assert the DE result, the omics bundle (lipid_bundle, also across a cached
# rerun) and the written deliverables.
# Heavy + opt-in: set RUN_E2E_OMICS=1 (and RUN_E2E_OMICS_FULL=1 for the
# file-output checks). Scaffolding lives in helper-e2e.R.
#
# The default suite covers the same plan without {targets}, on a fixture with
# pooled QC samples: test-lipidomics-pipeline.R.

LIPID_STAGE  <- e2e_stage_shipped("example_lipidomics/lipidomics", "lipidomics")
LIPID_CONFIG <- "e2e_lipidomics_config.yaml"

test_that("lipidomics runs end-to-end through _targets.R and recovers the injected DE signal", {
  if (!e2e_should_run()) skip("Set RUN_E2E_OMICS=1 to run the heavy end-to-end omic tests.")
  skip_if_not_installed("limma")

  # The omics bundle is built in the same run, so its checks below cost no
  # extra pipeline run.
  res <- run_omic_e2e(LIPID_CONFIG, LIPID_STAGE,
                      c("lipid_de_res", "lipid_pre_bio", "lipid_bundle"))
  de  <- res$values[["lipid_de_res"]]
  pre <- res$values[["lipid_pre_bio"]]

  expect_error(assert_de_contract(de, stage = "lipidomics"), NA)
  expect_s3_class(de$summary_df, "data.frame")
  expect_length(de$de_tables, 1L)
  expect_identical(de$fold_change_from, "limma_model")
  expect_identical(ncol(de$de_model$design), 2L)

  # generate_example.R injects |log2FC| of 1.2-3.0 into the first 20 lipids of
  # the table and leaves them free of missing values.
  truth <- as.character(pre$row_data$feature_id[1:20])
  sig   <- e2e_significant_ids(de$summary_df)
  expect_gte(mean(truth %in% sig), 0.8)
  expect_lte(length(sig), 40L)

  # ---- the omics bundle ----
  # Under <paths.out>/bundles/lipidomics/, beside the Results_ folder, and
  # every checksum verified on read.
  path <- res$values[["lipid_bundle"]]
  root <- file.path(res$proj, res$config$paths$out)
  norm <- function(p) normalizePath(p, winslash = "/", mustWork = TRUE)
  expect_identical(norm(dirname(path)), norm(file.path(root, "bundles", "lipidomics")))
  b <- read_omics_bundle(path)
  expect_identical(b$manifest$omics, "lipidomics")
  expect_identical(b$manifest$project, res$config$project$name)

  # Preprocessing (biological samples) and native DE, as the run left them;
  # the limma fit, plots and paths stay out.
  expect_named(b$parts, c("pre", "de", "config"))
  expect_identical(b$parts$pre$expr_log, pre$expr_log)
  expect_identical(b$parts$pre$meta, pre$meta)
  expect_false(any(c("pool_matrix", "normalization_eval") %in% names(b$parts$pre)))
  expect_false(any(c("de_model", "plots", "files") %in% names(b$parts$de)))
  for (f in c("summary_df", "method", "fold_change_from", "contrasts", "de_input")) {
    expect_identical(b$parts$de[[f]], de[[f]], info = f)
  }
  for (ct in names(de$de_tables)) {
    run_tbl <- de$de_tables[[ct]]
    attr(run_tbl, "fit") <- NULL
    expect_null(attr(b$parts$de$de_tables[[ct]], "fit"))
    expect_identical(b$parts$de$de_tables[[ct]], run_tbl, info = ct)
  }
  # What was tested is recorded, not inferred.
  expect_identical(b$parts$de$contrasts$label, names(de$de_tables))
  expect_identical(b$parts$de$de_input$samples, colnames(pre$expr_log))

  # A cached rerun of the same store keeps the bundle it has: same path, and
  # no second bundle beside it.
  withr::with_dir(res$proj, {
    withr::local_envvar(c(MULTIOMICS_CONFIG = res$config_path))
    store <- file.path(res$proj, "_targets_store")
    suppressMessages(targets::tar_make(names = tidyselect::all_of("lipid_bundle"),
                                       store = store, callr_function = NULL,
                                       reporter = "silent"))
    expect_identical(targets::tar_read_raw("lipid_bundle", store = store), path)
  })
  expect_identical(nrow(list_omics_bundles(root, omics = "lipidomics")), 1L)
})

test_that("lipidomics DE is reproducible across runs", {
  if (!e2e_should_run()) skip("Set RUN_E2E_OMICS=1 to run the heavy end-to-end omic tests.")
  skip_if_not_installed("limma")

  r1 <- run_omic_e2e(LIPID_CONFIG, LIPID_STAGE, "lipid_de_res")
  r2 <- run_omic_e2e(LIPID_CONFIG, LIPID_STAGE, "lipid_de_res")
  expect_identical(r1$values[["lipid_de_res"]]$summary_df,
                   r2$values[["lipid_de_res"]]$summary_df)
})

test_that("lipidomics writes its report and final-results files (full run)", {
  if (!e2e_should_run_full()) skip("Set RUN_E2E_OMICS_FULL=1 to run the heavier file-output checks.")
  skip_if_not_installed("limma")
  skip_if_not_installed("openxlsx")
  skip_if_not_installed("rmarkdown")

  res   <- run_omic_e2e(LIPID_CONFIG, LIPID_STAGE,
                        c("lipid_standard_outputs", "lipid_final_results",
                          "lipid_class_res", "lipid_report"))
  files <- list.files(res$out_dir, recursive = TRUE, full.names = TRUE)

  xlsx <- files[grepl("\\.xlsx$", files)]
  expect_gte(length(xlsx), 2L)
  expect_true(all(file.size(xlsx) > 0))
  expect_true(any(basename(files) == "Final_results_lipidomics.tsv"))
  expect_true(any(basename(files) == "report_lipidomics.html"))
  expect_false(is.null(res$values[["lipid_class_res"]]$abundance))
})
