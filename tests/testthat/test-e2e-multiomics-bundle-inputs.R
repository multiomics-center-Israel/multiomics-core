# tests/testthat/test-e2e-multiomics-bundle-inputs.R
#
# End-to-end check of multi-omics bundle mode (MVP WP3): a proteomics and a
# metabolomics bundle are built from the shipped synthetic data by two
# single-omics runs, then a bundle-only multi-omics config selects them and
# tar_make() builds the inputs -- sample links, contrasts, the union MAE and
# the standardized DE tables. No integration engine runs.
#
# Heavy + opt-in: set RUN_E2E_OMICS=1. Kept in its own file so it can be run
# alone, e.g. on Windows. It also reports the longest bundle file path, for
# Windows' 260-character limit.

test_that("bundle mode builds the union MAE and standardized DE from real bundles", {
  if (!e2e_should_run()) skip("Set RUN_E2E_OMICS=1 to run the heavy end-to-end omic tests.")
  skip_if_not_installed("limma")
  skip_if_not_installed("MultiAssayExperiment")

  prot  <- run_omic_e2e("e2e_proteomics_config.yaml",
                        e2e_stage_shipped("example_proteomics/proteomics", "proteomics"),
                        c("prot_bundle", "prot_de_res"))
  metab <- run_omic_e2e("e2e_metabolomics_config.yaml",
                        e2e_stage_shipped("example_metabolomics/metabolomics", "metabolomics"),
                        c("metab_bundle", "metab_de_res"))
  paths <- c(proteomics = prot$values[["prot_bundle"]],
             metabolomics = metab$values[["metab_bundle"]])

  res <- run_omic_e2e(
    "e2e_multiomics_bundles_config.yaml",
    function(raw_dir, repo_root) invisible(NULL),
    c("multiomics_bundles", "multiomics_sample_links", "multiomics_contrasts",
      "multiomics_mae", "multiomics_de_std"),
    config_edit = function(cfg) {
      cfg$modes$multiomics$bundles <- as.list(paths)
      cfg
    })

  b <- res$values[["multiomics_bundles"]]
  expect_identical(b$provenance$bundle_id, basename(unname(paths)))
  expect_identical(b$organism$per_omics$source, c("recorded", "declared"))

  # The shipped datasets name their samples alike, so they link without a map.
  links <- res$values[["multiomics_sample_links"]]$links
  expect_setequal(links$sample_id[links$omics == "proteomics"],
                  links$sample_id[links$omics == "metabolomics"])

  ct <- res$values[["multiomics_contrasts"]]
  expect_identical(nrow(ct), 2L)
  expect_identical(ct$direction_source, c("recorded", "recorded"))
  expect_length(unique(ct$numerator), 1L)

  mae <- res$values[["multiomics_mae"]]
  ex <- MultiAssayExperiment::experiments(mae)
  expect_named(ex, c("proteomics", "metabolomics"))
  expect_identical(nrow(as.data.frame(MultiAssayExperiment::sampleMap(mae))),
                   ncol(ex$proteomics) + ncol(ex$metabolomics))

  de <- res$values[["multiomics_de_std"]]
  expect_length(de, 1L)
  sfx <- normalize_contrast_name(ct$label[ct$omics == "proteomics"])
  expect_identical(de[[1]]$proteomics$log2fc,
                   prot$values[["prot_de_res"]]$summary_df[[paste0("log2FC.imputs.", sfx)]][
                     !is.na(prot$values[["prot_de_res"]]$summary_df[[paste0("pvalue.imputs.", sfx)]])])

  longest <- max(nchar(unlist(lapply(unname(paths), omics_bundle_files))))
  message("Longest bundle file path in this run: ", longest, " characters.")
  expect_true(longest > 0)
})
