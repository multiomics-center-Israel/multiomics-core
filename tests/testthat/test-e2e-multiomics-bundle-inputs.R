# tests/testthat/test-e2e-multiomics-bundle-inputs.R
#
# End-to-end check of multi-omics bundle mode (MVP WP3): a proteomics, a
# metabolomics and a lipidomics bundle are built from the shipped synthetic
# data by three single-omics runs, then a bundle-only multi-omics config
# selects them and
# tar_make() builds the inputs -- sample links, contrasts, the union MAE and
# the standardized DE tables -- and runs the data-driven engines (WP4a), each
# recording its status. This is an integration test, not an orchestration
# one: at least one engine must actually integrate the real bundles; DIABLO
# and SNF, when installed, must each do so; every other installed engine must
# run or name a data reason for not running.
# The WP3 inputs (links, contrasts, MAE, DE) are checked first and on their
# own; an engine is validated only by an "ok" status, never by a skip.
# Each engine's status is printed (synthetic shipped data only).
# With pandoc available, the bundle-mode report is rendered from the same run.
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
  lipid <- run_omic_e2e("e2e_lipidomics_config.yaml",
                        e2e_stage_shipped("example_lipidomics/lipidomics", "lipidomics"),
                        c("lipid_bundle", "lipid_de_res", "lipid_pre_bio"))
  paths <- c(proteomics = prot$values[["prot_bundle"]],
             metabolomics = metab$values[["metab_bundle"]],
             lipidomics = lipid$values[["lipid_bundle"]])

  with_report <- rmarkdown::pandoc_available("1.12.3")
  res <- run_omic_e2e(
    "e2e_multiomics_bundles_config.yaml",
    function(raw_dir, repo_root) invisible(NULL),
    c("multiomics_bundles", "multiomics_sample_links", "multiomics_contrasts",
      "multiomics_mae", "multiomics_de_std",
      "multiomics_mofa", "multiomics_diablo", "multiomics_snf",
      if (with_report) c("multiomics_engine_records", "multiomics_report")),
    config_edit = function(cfg) {
      cfg$modes$multiomics$bundles <- as.list(paths)
      cfg
    })

  b <- res$values[["multiomics_bundles"]]
  expect_identical(b$provenance$bundle_id, basename(unname(paths)))
  # A lipidomics run records no organism; the config declares it.
  expect_identical(b$organism$per_omics$source, c("recorded", "declared", "declared"))

  # The shipped datasets name their samples alike, so they link without a map.
  links <- res$values[["multiomics_sample_links"]]$links
  expect_setequal(links$sample_id[links$omics == "proteomics"],
                  links$sample_id[links$omics == "metabolomics"])
  # Lipidomics: its biological samples, every one of them, as their own
  # canonical IDs; they include the samples the other omics measured.
  lipid_pre <- lipid$values[["lipid_pre_bio"]]
  li <- links[links$omics == "lipidomics", ]
  expect_identical(li$sample_id, colnames(lipid_pre$expr_work))
  expect_identical(li$canonical_id, li$sample_id)
  expect_true(all(links$canonical_id[links$omics == "metabolomics"] %in% li$canonical_id))

  ct <- res$values[["multiomics_contrasts"]]
  expect_identical(nrow(ct), 3L)
  expect_identical(ct$direction_source, c("recorded", "recorded", "recorded"))
  expect_length(unique(ct$numerator), 1L)

  mae <- res$values[["multiomics_mae"]]
  ex <- MultiAssayExperiment::experiments(mae)
  expect_named(ex, c("proteomics", "metabolomics", "lipidomics"))
  expect_identical(nrow(as.data.frame(MultiAssayExperiment::sampleMap(mae))),
                   ncol(ex$proteomics) + ncol(ex$metabolomics) + ncol(ex$lipidomics))
  # The lipidomics assay is the exported matrix, missing values as they are,
  # and each lipid keeps its own annotation.
  expect_identical(SummarizedExperiment::assay(ex$lipidomics, "expr"),
                   b$bundles$lipidomics$pre$expr_work)
  rd <- as.data.frame(SummarizedExperiment::rowData(ex$lipidomics))
  expect_identical(rownames(rd), as.character(lipid_pre$row_data$feature_id))
  for (cn in c("feature_id", "Name", "lipid_class")) {
    expect_identical(rd[[cn]], lipid_pre$row_data[[cn]], info = cn)
  }

  de <- res$values[["multiomics_de_std"]]
  expect_length(de, 1L)
  sfx <- normalize_contrast_name(ct$label[ct$omics == "proteomics"])
  expect_identical(de[[1]]$proteomics$log2fc,
                   prot$values[["prot_de_res"]]$summary_df[[paste0("log2FC.imputs.", sfx)]][
                     !is.na(prot$values[["prot_de_res"]]$summary_df[[paste0("pvalue.imputs.", sfx)]])])
  # Lipidomics DE exactly as its run stored it, untested lipids left out.
  ltab <- lipid$values[["lipid_de_res"]]$de_tables[[ct$label[ct$omics == "lipidomics"]]]
  tested <- !is.na(ltab$P.Value)
  got <- de[[1]]$lipidomics
  expect_identical(got$feature_id, ltab$feature_id[tested])
  expect_identical(got$log2fc, ltab$logFC[tested])
  expect_identical(got$pvalue, ltab$P.Value[tested])
  expect_identical(got$padj, ltab$adj.P.Val[tested])

  # Engines: one status record each; skipped ones say why; MOFA2, when it ran,
  # kept every canonical sample and wrote its model file.
  n_canonical <- nrow(MultiAssayExperiment::colData(mae))
  engine_of <- c(multiomics_mofa = "MOFA2", multiomics_diablo = "DIABLO", multiomics_snf = "SNF")
  n_ok <- 0L
  for (e in names(engine_of)) {
    files <- res$values[[e]]
    st <- utils::read.csv(files[basename(files) == "engine_status.csv"], stringsAsFactors = FALSE)
    has_reason <- !is.na(st$reason) && nzchar(st$reason)
    message(e, ": ", st$status, if (has_reason) paste0(" (", st$reason, ")"))
    expect_true(st$status %in% c("ok", "skipped"), info = e)
    if (st$status == "skipped") expect_true(has_reason, info = e)
    # Installed software is never the reason an engine did not run; and on
    # these bundles DIABLO and SNF, when installed, must actually integrate
    # (features with a missing value are dropped, not imputed), so a
    # regression in one cannot hide behind another engine succeeding.
    if (is.null(engine_software(engine_of[[e]])$problem)) {
      expect_false(st$status == "skipped" && grepl("not installed|backend is unavailable",
                                                   st$reason), info = e)
      if (engine_of[[e]] %in% c("DIABLO", "SNF")) {
        expect_identical(st$status, "ok", info = paste(e, st$reason))
        message(e, " views: ", st$views)
      }
    }
    n_ok <- n_ok + (st$status == "ok")
    if (st$status == "ok") expect_identical(st$n_samples_union, n_canonical, info = e)
    if (e == "multiomics_mofa" && st$status == "ok") {
      expect_identical(st$n_samples_used, n_canonical)
      expect_true("mofa_model.hdf5" %in% basename(files))
    }
  }

  expect_gt(n_ok, 0L)   # a run where every engine skipped is not WP4a working

  # Report: rendered from these bundles, naming each and every engine's status.
  if (with_report) {
    html <- res$values[["multiomics_report"]]
    expect_identical(basename(html), "report_multiomics.html")
    txt <- gsub("\\s+", " ", paste(readLines(html, warn = FALSE, encoding = "UTF-8"),
                                  collapse = " "))
    for (id in basename(unname(paths))) expect_match(txt, id, fixed = TRUE)
    rec <- res$values[["multiomics_engine_records"]]
    said <- c(ok = "completed", skipped = "skipped")[rec$status]
    expect_match(txt, paste(sprintf("%s: %s", rec$engine, said), collapse = "; "), fixed = TRUE)
  }

  longest <- max(nchar(unlist(lapply(unname(paths), omics_bundle_files))))
  message("Longest bundle file path in this run: ", longest, " characters.")
  expect_true(longest > 0)
})
