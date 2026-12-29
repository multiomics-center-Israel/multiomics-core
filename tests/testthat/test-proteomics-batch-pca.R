# tests/testthat/test-proteomics-batch-pca.R
#
# The before/after batch-correction PCA (issue #354):
# mod_proteomics_batch_pca() and select_shared_pca_features(), and the Shiny
# payload's batch_qc block built from the same panels
# (mod_proteomics_batch_qc_payload()), all in
# R/modules/proteomics/01b_mod_batch_correction.R, loaded by helper.R.
#
# All data here is synthetic. The "correction" is faked by subtracting the
# injected batch shift, so the tests need neither sva nor proBatch.

make_batch_pca_fixture <- function(n_feat = 30, n_per_batch = 4, shift = 5) {
    withr::with_seed(42, {
        samples <- paste0("S", seq_len(2 * n_per_batch))
        batch   <- rep(c(1L, 2L), each = n_per_batch)   # numeric, like pair_no
        group   <- rep(rep(c("Ctrl", "Treat"), each = n_per_batch / 2), times = 2)
        raw <- matrix(rnorm(n_feat * length(samples), mean = 20, sd = 1),
                      nrow = n_feat,
                      dimnames = list(paste0("PROT", seq_len(n_feat)), samples))
    })
    raw[, batch == 2L] <- raw[, batch == 2L] + shift
    corrected <- raw
    corrected[, batch == 2L] <- corrected[, batch == 2L] - shift

    meta <- data.frame(SampleID = samples, Condition = group, pair_no = batch,
                       stringsAsFactors = FALSE)
    pre_raw <- list(expr_imp_single = raw, meta = meta)
    pre     <- list(expr_imp_single = corrected, meta = meta,
                    batch_corrected = TRUE, batch_method = "combat")
    config  <- list(modes = list(proteomics = list(
        effects = list(color = "Condition", samples = "SampleID"),
        batch_correction = list(method = "combat", batch_col = "pair_no")
    )))
    list(pre_raw = pre_raw, pre = pre, config = config)
}

test_that("select_shared_pca_features keeps proteins usable on both sides", {
    before <- matrix(c(1, 2, 3,
                       5, 5, 5,     # zero variance before
                       1, 2, 3,
                       1, NA, NA),  # one finite value
                     nrow = 4, byrow = TRUE,
                     dimnames = list(c("P1", "P2", "P3", "P4"), c("S1", "S2", "S3")))
    after <- before
    after["P2", ] <- c(1, 2, 3)     # usable after, not before
    after["P3", ] <- c(7, 7, 7)     # usable before, not after

    expect_identical(select_shared_pca_features(before, after), "P1")
})

test_that("select_shared_pca_features drops proteins missing from one side", {
    m <- matrix(c(1, 2, 3, 4, 6, 9), nrow = 2, byrow = TRUE,
                dimnames = list(c("P1", "P2"), c("S1", "S2", "S3")))
    expect_identical(select_shared_pca_features(m, m["P2", , drop = FALSE]), "P2")
})

test_that("no correction ran: nothing is written and a stale panel is removed", {
    fx <- make_batch_pca_fixture()
    out_dir <- withr::local_tempdir()
    stale <- file.path(out_dir, "Diagnostic_plots", "PCA_batch_before_after.png")
    dir.create(dirname(stale), recursive = TRUE)
    file.create(stale)

    # Configured, but the runtime record says it did not run.
    fx$pre$batch_corrected <- NULL
    res <- mod_proteomics_batch_pca(fx$pre_raw, fx$pre, fx$config, out_dir)

    expect_identical(res, character(0))
    expect_false(file.exists(stale))
})

test_that("different samples before and after correction is an error, not a silent mismatch", {
    fx <- make_batch_pca_fixture()
    out_dir <- withr::local_tempdir()
    fx$pre$expr_imp_single <- fx$pre$expr_imp_single[, -1, drop = FALSE]

    expect_error(mod_proteomics_batch_pca(fx$pre_raw, fx$pre, fx$config, out_dir),
                 "different samples")
    expect_false(file.exists(file.path(out_dir, "Diagnostic_plots",
                                       "PCA_batch_before_after.png")))
})

test_that("a correction that ran writes the four-panel PNG", {
    skip_if_not_installed("patchwork")
    fx <- make_batch_pca_fixture()
    out_dir <- withr::local_tempdir()

    res <- mod_proteomics_batch_pca(fx$pre_raw, fx$pre, fx$config, out_dir)

    expect_identical(res, file.path(out_dir, "Diagnostic_plots",
                                    "PCA_batch_before_after.png"))
    expect_true(file.exists(res))
    expect_gt(file.size(res), 0)
})

# --- Shiny payload: batch_qc --------------------------------------------------

test_that("the panel builder returns the report's four plots, uncorrected first", {
    fx <- make_batch_pca_fixture()
    cfg <- fx$config$modes$proteomics
    panels <- build_proteomics_batch_pca_panels(fx$pre_raw, fx$pre, cfg)

    expect_identical(
        vapply(panels, function(p) p$labels$title, character(1)),
        c("Uncorrected — by Condition", "Batch-corrected — by Condition",
          "Uncorrected — by pair_no", "Batch-corrected — by pair_no"))
    expect_identical(proteomics_batch_pca_panel_columns(cfg, "pair_no"),
                     data.frame(column = c("Condition", "pair_no"),
                                label = c("Condition", "pair_no"),
                                stringsAsFactors = FALSE))
})

test_that("proteomics_de_batch_treatment reads what was fitted", {
    with_bc <- function(...) list(batch_correction = list(method = "combat",
                                                          batch_col = "pair_no", ...))
    batch_design <- list(notes = character(0))

    expect_identical(
        proteomics_de_batch_treatment(list(method = "limma", batch_design = batch_design),
                                      with_bc()),
        list(fitted = TRUE, input = "uncorrected", batch_covariate = TRUE))
    expect_identical(
        proteomics_de_batch_treatment(list(method = "limma"), with_bc(de_mode = "none")),
        list(fitted = TRUE, input = "uncorrected", batch_covariate = FALSE))
    expect_identical(
        proteomics_de_batch_treatment(list(method = "limma"),
                                      with_bc(de_mode = "legacy_corrected")),
        list(fitted = TRUE, input = "corrected", batch_covariate = FALSE))

    # Fitted outside the pipeline: the config of this run says nothing about
    # it, whatever de_mode it resolves to.
    not_fitted <- list(fitted = FALSE, input = NA_character_, batch_covariate = NA)
    expect_identical(
        proteomics_de_batch_treatment(list(method = "precomputed"),
                                      with_bc(de_mode = "legacy_corrected")),
        not_fitted)
    expect_identical(proteomics_de_batch_treatment(NULL, with_bc()), not_fitted)
})

test_that("mod_proteomics_batch_qc_payload is NULL when no correction ran", {
    fx <- make_batch_pca_fixture()
    # Configured, but the runtime record says it did not run.
    fx$pre$batch_corrected <- NULL
    expect_null(mod_proteomics_batch_qc_payload(fx$pre_raw, fx$pre, NULL, fx$config, NULL))
})

test_that("mod_proteomics_batch_qc_payload adds the uncorrected side and repeats nothing", {
    skip_if_not_installed("pheatmap")
    skip_if_not_installed("plotly")
    fx <- make_batch_pca_fixture()
    cfg <- fx$config$modes$proteomics
    corrected <- fx$pre$expr_imp_single
    # The two QC objects the payload reads, as mod_proteomics_qc_pre() builds them.
    qc_pre <- list(plots = list(
        dist_heatmap = build_proteomics_dist_heatmap(corrected, fx$pre$meta, cfg),
        pca_3d       = qc_pca_3d(corrected, fx$pre$meta, cfg)
    ))
    de_res <- list(method = "limma", batch_design = list(notes = character(0)))

    bq <- mod_proteomics_batch_qc_payload(fx$pre_raw, fx$pre, de_res, fx$config, qc_pre)

    expect_true(validate_batch_qc_payload(bq))
    expect_identical(bq$method, "combat")
    expect_identical(bq$batch_cols, "pair_no")
    expect_identical(bq$group_col, NA_character_)
    expect_true(bq$qc_keys_corrected)
    expect_identical(bq$de, list(fitted = TRUE, input = "uncorrected", batch_covariate = TRUE))

    expect_identical(vapply(bq$figures$pca, `[[`, character(1), "column"),
                     c("Condition", "pair_no"))
    expect_null(bq$figures$top_de_hm)
    # The corrected side is the object QC already drew, not a second drawing.
    expect_identical(bq$figures$samples_hm$corrected, qc_pre$plots$dist_heatmap)
    expect_true(inherits(bq$figures$samples_hm$uncorrected, "pheatmap"))

    # The canonical keys hold the corrected values; they are not copied here.
    expect_true(all(vapply(bq$corrected, is.null, logical(1))))
    expect_identical(bq$uncorrected$expr_norm, fx$pre_raw$expr_imp_single)
    expect_equal(
        bq$uncorrected$pca_object$sdev,
        attr(qc_pca_scatter(fx$pre_raw$expr_imp_single, fx$pre$meta, cfg), "pca_result")$sdev)
    expect_true(inherits(bq$uncorrected$pca_3d, "plotly"))
})

test_that("an uncorrected figure is built only when QC drew its corrected side", {
    fx <- make_batch_pca_fixture()
    bq <- mod_proteomics_batch_qc_payload(fx$pre_raw, fx$pre, list(method = "precomputed"),
                                          fx$config, list(plots = list()))

    expect_true(validate_batch_qc_payload(bq))
    expect_null(bq$figures$samples_hm)
    expect_null(bq$uncorrected$pca_3d)
    expect_true(inherits(bq$uncorrected$pca_object, "prcomp"))
    expect_identical(bq$de, list(fitted = FALSE, input = NA_character_, batch_covariate = NA))
})

test_that("the proteomics exports wait for the batch-QC objects", {
    skip_if_not_installed("targets")
    withr::local_package("targets")
    targets_list <- pipe_proteomics()
    names(targets_list) <- vapply(targets_list, function(t) t$settings$name, character(1))
    # $command$deps is internal; fall back to the symbols of the command.
    deps_of <- function(tgt) {
        deps <- tgt$command$deps
        if (length(deps) > 0) return(deps)
        unlist(lapply(as.list(tgt$command$expr), all.vars))
    }
    expect_true("prot_batch_qc_obj" %in% deps_of(targets_list$prot_exports))
    expect_true(all(c("prot_pre_raw", "prot_pre", "prot_de_res", "prot_qc_pre_obj") %in%
                    deps_of(targets_list$prot_batch_qc_obj)))
    # An R object, not a file: the payload reads it, nothing tracks it on disk.
    expect_false(identical(targets_list$prot_batch_qc_obj$settings$format, "file"))
})
