# tests/testthat/test-e2e-lipidomics.R
#
# End-to-end regression test: run the lipidomics pipeline for real via
# tar_make() on the repo's shipped synthetic data, through _targets.R, and
# assert the DE result and the written deliverables.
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

  res <- run_omic_e2e(LIPID_CONFIG, LIPID_STAGE, c("lipid_de_res", "lipid_pre_bio"))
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
  expect_false(is.null(res$values[["lipid_class_res"]]$class_comp))
})
