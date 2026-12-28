# tests/testthat/test-metab-shiny-qc-views.R
#
# The `qc_views` extension of the metabolomics Shiny payload
# (R/modules/metabolomics/01b_mod_qc_views.R):
#   - two populations, without and with pooled QC, each its own PCA fit, taken
#     from the QC module's report objects;
#   - pooled QC is metab_qc_flag_mask() only: a pooled sample without "QC" in
#     its name is QC, a biological sample named "QC_bio" is not;
#   - QC kept in pre, removed after normalization (qc_view), removed before
#     normalization, absent; and the two directions in which sample_filter
#     and the QC definition can disagree;
#   - alignment of sample_meta, PCA rows, scores and distance matrices;
#   - figure fields that are NULL independently of the view's status;
#   - the canonical keys are unchanged, and the contract survives an RDS
#     round trip of the real payload builder.
# All data are synthetic and seeded.

# ---- fixtures -------------------------------------------------------------------

# Biological samples (one of them named "QC_bio") and pooled QC samples "Ref*"
# marked by kind == "pooled". is_QC mirrors kind; it is what sample_filter reads.
.qv_fixture <- function(n_per_group = 6, n_pool = 3) {
  n_bio <- 2 * n_per_group
  bio_ids <- c(sprintf("S%d", seq_len(n_bio - 1)), "QC_bio")
  ids  <- c(bio_ids, sprintf("Ref%d", seq_len(n_pool)))
  kind <- c(rep("bio", n_bio), rep("pooled", n_pool))
  cond <- c(rep(c("A", "B"), each = n_per_group), rep("Pool", n_pool))
  mat  <- withr::with_seed(11, matrix(stats::rnorm(30 * length(ids), 10, 1), nrow = 30))
  dimnames(mat) <- list(sprintf("m%d", 1:30), ids)
  mat[1:10, kind == "pooled"] <- mat[1:10, kind == "pooled"] + 1.5
  mat["m30", "S1"] <- NA   # one feature not observed everywhere
  meta <- data.frame(sample_id = ids, condition = cond, kind = kind,
                     is_QC = kind == "pooled", stringsAsFactors = FALSE)
  list(mat = mat, meta = meta, bio = kind == "bio", ids = ids)
}

.qv_config <- function(qc = list(qc_flag_column = "kind", qc_flag_value = "pooled"),
                       max_hm = NULL) {
  cfg <- list(effects = list(samples = "sample_id", color = "condition"),
              qc = qc, de = list(condition_column = "condition"))
  if (!is.null(max_hm)) cfg$qc$thresholds <- list(max_samples_for_heatmaps = max_hm)
  list(modes = list(metabolomics = cfg))
}

.qv_view_input <- function(fx) {
  list(expr_work = fx$mat, expr_filt = 2^fx$mat, meta = fx$meta)
}

# Runs the QC module; returns list(res, warnings) without hiding which warnings
# were raised.
.qv_run <- function(pre, config = .qv_config(), qc_view = NULL,
                    loaded = c("Ref1", "Ref2", "Ref3")) {
  warns <- character(0)
  out <- withr::local_tempdir(.local_envir = parent.frame())
  res <- withCallingHandlers(
    suppressMessages(mod_metabolomics_qc_pre(pre, config, out, qc_view = qc_view,
                                             qc_samples_loaded = loaded)),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(res = res, qv = res$objects$qc_views, warnings = warns)
}

# The full contract of one qc_views block (as documented in
# docs/SHINY_PAYLOAD_HANDOFF.md, section 5.3).
.expect_qc_views_contract <- function(qv, pre_ids) {
  expect_named(qv, c("qc_flag_column", "qc_flag_value", "without_qc", "with_qc"))
  for (nm in c("without_qc", "with_qc")) {
    v <- qv[[nm]]
    expect_identical(names(v), .METAB_QC_VIEW_FIELDS, info = nm)
    expect_true(v$status %in% c("available", "no_qc_samples", "unavailable"), info = nm)
    if (nm == "without_qc") expect_false(identical(v$status, "no_qc_samples"))
    if (!identical(v$status, "available")) {
      expect_true(is.character(v$reason) && length(v$reason) == 1L, info = nm)
      for (f in setdiff(.METAB_QC_VIEW_FIELDS, c("status", "reason"))) {
        expect_null(v[[f]], info = paste(nm, f))
      }
      next
    }
    expect_null(v$reason, info = nm)
    ids <- rownames(v$sample_meta)
    expect_true(is.data.frame(v$sample_meta))
    expect_identical(as.character(v$sample_meta$sample_id), ids, info = nm)
    expect_type(v$sample_meta$is_pooled_qc, "logical")
    expect_identical(v$sample_meta$in_pre, ids %in% pre_ids, info = nm)
    expect_s3_class(v$pca_object, "prcomp")
    expect_false(is.null(v$pca_object$rotation))
    expect_identical(rownames(v$pca_object$x), ids, info = nm)
    expect_identical(as.character(v$pca_scores$sample), ids, info = nm)
    if (!is.null(v$sample_dist)) {
      expect_true(is.matrix(v$sample_dist) && is.numeric(v$sample_dist))
      expect_identical(rownames(v$sample_dist), ids, info = nm)
      expect_identical(colnames(v$sample_dist), ids, info = nm)
      expect_equal(v$sample_dist, t(v$sample_dist))
      expect_true(all(diag(v$sample_dist) == 0))
      expect_true(is.numeric(v$sample_dist_n_features) &&
                    length(v$sample_dist_n_features) == 1L)
    } else {
      expect_null(v$sample_dist_n_features)
    }
    if (nm == "without_qc") expect_false(any(v$sample_meta$is_pooled_qc))
    if (nm == "with_qc")    expect_true(any(v$sample_meta$is_pooled_qc))
  }
}

# Number of samples drawn in a 3-D PCA widget, and its absolute coordinates.
.qv_3d_abs <- function(p) {
  tr <- plotly::plotly_build(p)$x$data
  list(x = sort(abs(unlist(lapply(tr, `[[`, "x")))),
       n = sum(vapply(tr, function(t) length(t$x), integer(1))))
}

# ---- populations by configuration -------------------------------------------------

test_that("QC kept in pre: both views available, each from the report's own fit", {
  fx  <- .qv_fixture()
  pre <- .qcv_pre(fx, rep(TRUE, length(fx$ids)))
  r   <- .qv_run(pre)
  qv  <- r$qv
  .expect_qc_views_contract(qv, fx$ids)

  expect_identical(qv$with_qc$status, "available")
  expect_identical(qv$without_qc$status, "available")
  expect_setequal(rownames(qv$with_qc$sample_meta), fx$ids)
  expect_setequal(rownames(qv$without_qc$sample_meta), fx$ids[fx$bio])
  # Reused, not refitted: the very objects the report drew.
  expect_identical(qv$with_qc$pca_object, attr(r$res$plots$pca_1_2_w_qc, "pca_result"))
  expect_identical(qv$without_qc$pca_object, attr(r$res$plots$pca_1_2_noQC, "pca_result"))
  expect_identical(qv$with_qc$samples_hm, r$res$plots$dist_heatmap)
  expect_identical(qv$without_qc$samples_hm, r$res$plots$dist_heatmap_noQC)
  # The report's 3-D PCA shows pre (all samples) and is the with-QC one here.
  expect_identical(qv$with_qc$pca_3d, r$res$plots$pca_3d)
  expect_identical(.qv_3d_abs(qv$without_qc$pca_3d)$n, sum(fx$bio))
  expect_true(all(qv$with_qc$sample_meta$in_pre))
})

test_that("QC removed after normalization: with-QC comes from qc_view, without-QC is pre", {
  fx  <- .qv_fixture()
  pre <- .qcv_pre(fx, fx$bio)
  r   <- .qv_run(pre, qc_view = .qv_view_input(fx))
  qv  <- r$qv
  .expect_qc_views_contract(qv, fx$ids[fx$bio])

  expect_identical(qv$with_qc$status, "available")
  expect_identical(qv$without_qc$status, "available")
  expect_setequal(rownames(qv$with_qc$sample_meta), fx$ids)
  expect_identical(qv$with_qc$sample_meta$in_pre,
                   !qv$with_qc$sample_meta$is_pooled_qc)
  # The report's 3-D PCA shows pre, i.e. the without-QC view here.
  expect_identical(qv$without_qc$pca_3d, r$res$plots$pca_3d)
  expect_identical(.qv_3d_abs(qv$with_qc$pca_3d)$n, length(fx$ids))
  expect_length(r$warnings[grepl("unavailable", r$warnings)], 0L)
})

test_that("QC removed before normalization: with-QC is unavailable, not absent", {
  fx  <- .qv_fixture()
  pre <- .qcv_pre(fx, fx$bio)
  r   <- .qv_run(pre, loaded = c("Ref1", "Ref2", "Ref3"))
  .expect_qc_views_contract(r$qv, fx$ids[fx$bio])
  expect_identical(r$qv$with_qc$status, "unavailable")
  expect_match(r$qv$with_qc$reason, "removed before normalization")
  expect_identical(r$qv$without_qc$status, "available")
  expect_setequal(rownames(r$qv$without_qc$sample_meta), fx$ids[fx$bio])

  # Unknown loaded samples never read as "no QC samples".
  r0 <- .qv_run(pre, loaded = NULL)
  expect_identical(r0$qv$with_qc$status, "unavailable")
})

test_that("an experiment without QC samples keeps one usable without-QC view", {
  fx  <- .qv_fixture()
  pre <- .qcv_pre(fx, fx$bio)
  for (cfg in list(.qv_config(qc = list(qc_flag_column = NULL, qc_flag_value = NULL)),
                   .qv_config())) {
    r <- .qv_run(pre, config = cfg, loaded = character(0))
    .expect_qc_views_contract(r$qv, fx$ids[fx$bio])
    expect_identical(r$qv$with_qc$status, "no_qc_samples")
    expect_identical(r$qv$without_qc$status, "available")
    # With no QC samples the module draws one population; the view reuses it.
    expect_identical(r$qv$without_qc$pca_object,
                     attr(r$res$plots$pca_1_2_w_qc, "pca_result"))
    expect_identical(r$qv$without_qc$samples_hm, r$res$plots$dist_heatmap)
    expect_identical(r$qv$without_qc$pca_3d, r$res$plots$pca_3d)
  }
})

test_that("pooled QC follows the QC definition, not sample names", {
  fx  <- .qv_fixture()
  pre <- .qcv_pre(fx, rep(TRUE, length(fx$ids)))
  qv  <- .qv_run(pre)$qv
  sm  <- qv$with_qc$sample_meta
  # Ref1..3 carry no "QC" in their names and are pooled QC; QC_bio is not.
  expect_true(all(sm[c("Ref1", "Ref2", "Ref3"), "is_pooled_qc"]))
  expect_false(sm["QC_bio", "is_pooled_qc"])
  expect_true("QC_bio" %in% rownames(qv$without_qc$sample_meta))
  expect_false(any(grepl("^Ref", rownames(qv$without_qc$sample_meta))))
})

# ---- disagreement between sample_filter and the QC definition -----------------------

test_that("a QC sample left among the analysed samples makes without-QC unavailable", {
  fx   <- .qv_fixture()
  keep <- fx$bio | fx$ids == "Ref1"            # is_QC missed Ref1
  r    <- .qv_run(.qcv_pre(fx, keep), qc_view = .qv_view_input(fx))
  .expect_qc_views_contract(r$qv, fx$ids[keep])
  expect_identical(r$qv$without_qc$status, "unavailable")
  expect_match(r$qv$without_qc$reason, "disagree")
  expect_true(any(grepl("remain among the analysed samples", r$warnings)))
  # The with-QC population is every normalized sample and stays usable.
  expect_identical(r$qv$with_qc$status, "available")
})

test_that("a biological sample removed with the QC samples makes without-QC unavailable", {
  fx   <- .qv_fixture()
  keep <- fx$bio & fx$ids != "S1"              # is_QC also flagged S1
  r    <- .qv_run(.qcv_pre(fx, keep), qc_view = .qv_view_input(fx))
  .expect_qc_views_contract(r$qv, fx$ids[keep])
  expect_identical(r$qv$without_qc$status, "unavailable")
  expect_true(any(grepl("not pooled QC were removed", r$warnings)))
  # The report's own "without QC" figures are drawn as before.
  expect_false(is.null(r$res$plots$pca_1_2_noQC))
})

# ---- fits, alignment and distances -------------------------------------------------

test_that("each view is its own PCA fit, with its own explained variance", {
  fx  <- .qv_fixture()
  pre <- .qcv_pre(fx, rep(TRUE, length(fx$ids)))
  qv  <- .qv_run(pre)$qv
  bio <- fx$ids[fx$bio]
  direct <- compute_pca_scores(fx$mat[, bio], pcs = 1:2)$pca_obj
  expect_equal(qv$without_qc$pca_object$sdev, direct$sdev)
  expect_equal(abs(unname(qv$without_qc$pca_object$x[bio, 1:3])),
               abs(unname(direct$x[bio, 1:3])))
  # Not the all-sample fit with QC points dropped.
  expect_false(isTRUE(all.equal(qv$without_qc$pca_object$sdev,
                                qv$with_qc$pca_object$sdev)))
  ve <- function(p) p$sdev^2 / sum(p$sdev^2)
  expect_equal(ve(qv$without_qc$pca_object), ve(direct))
  expect_equal(sum(ve(qv$with_qc$pca_object)), 1)
  # The 3-D PCA drawn for the view agrees with its fit up to sign.
  p3 <- .qv_3d_abs(qv$without_qc$pca_3d)
  expect_equal(p3$x, sort(abs(unname(qv$without_qc$pca_object$x[, 1]))))
})

test_that("metadata, PCA rows and distances line up when the metadata is shuffled", {
  fx  <- .qv_fixture()
  pre <- .qcv_pre(fx, rep(TRUE, length(fx$ids)))
  pre$meta <- pre$meta[withr::with_seed(5, sample(nrow(pre$meta))), ]
  qv  <- .qv_run(pre)$qv
  .expect_qc_views_contract(qv, fx$ids)
  for (v in qv[c("without_qc", "with_qc")]) {
    ids <- rownames(v$sample_meta)
    expect_identical(v$sample_meta$condition, fx$meta$condition[match(ids, fx$ids)])
    expect_equal(v$sample_dist,
                 as.matrix(stats::dist(t(fx$mat[stats::complete.cases(fx$mat), ids]))),
                 ignore_attr = TRUE)
  }
})

test_that("the distance matrix is the one the heatmap clusters", {
  fx  <- .qv_fixture()
  pre <- .qcv_pre(fx, rep(TRUE, length(fx$ids)))
  qv  <- .qv_run(pre)$qv
  for (v in qv[c("without_qc", "with_qc")]) {
    # Feature m30 is missing in S1, so it is left out of both.
    expect_identical(v$sample_dist_n_features, 29L)
    hc <- stats::hclust(stats::as.dist(v$sample_dist))
    expect_equal(sort(hc$height), sort(v$samples_hm$tree_row$height))
  }
})

# ---- figure fields are independent of the view's status ------------------------------

test_that("3-D PCA, heatmaps and distances can each be NULL in an available view", {
  fx  <- .qv_fixture(n_per_group = 3, n_pool = 2)   # 6 biological, 8 in all
  pre <- .qcv_pre(fx, rep(TRUE, length(fx$ids)))
  qv  <- .qv_run(pre, config = .qv_config(max_hm = 5), loaded = c("Ref1", "Ref2"))$qv
  .expect_qc_views_contract(qv, fx$ids)
  for (v in qv[c("without_qc", "with_qc")]) {
    expect_identical(v$status, "available")
    expect_null(v$pca_3d)        # below 10 samples
    expect_null(v$samples_hm)    # the report's heatmap limit
    expect_false(is.null(v$sample_dist))   # the numbers are not drawing-limited
  }

  # Above the distance-matrix cap, only the matrix is left out.
  old <- .METAB_QC_VIEW_MAX_DIST_SAMPLES
  assign(".METAB_QC_VIEW_MAX_DIST_SAMPLES", 7L, envir = globalenv())
  withr::defer(assign(".METAB_QC_VIEW_MAX_DIST_SAMPLES", old, envir = globalenv()))
  qv2 <- .qv_run(pre, loaded = c("Ref1", "Ref2"))$qv
  .expect_qc_views_contract(qv2, fx$ids)
  expect_false(is.null(qv2$without_qc$sample_dist))   # 6 samples
  expect_null(qv2$with_qc$sample_dist)                # 8 samples
  expect_false(is.null(qv2$with_qc$pca_object))
})

test_that("no complete feature: distances are NULL with a warning, PCA is kept", {
  fx <- .qv_fixture()
  # Each feature misses one biological sample, so no feature is complete in
  # either view, while every feature is still observed in most samples.
  n_bio <- sum(fx$bio)
  for (i in seq_len(nrow(fx$mat))) fx$mat[i, ((i - 1L) %% n_bio) + 1L] <- NA
  pre <- .qcv_pre(fx, rep(TRUE, length(fx$ids)))
  run <- .qv_run(pre, config = .qv_config(max_hm = 5))   # report heatmaps skipped
  .expect_qc_views_contract(run$qv, fx$ids)
  for (nm in c("without_qc", "with_qc")) {
    v <- run$qv[[nm]]
    expect_identical(v$status, "available", info = nm)
    expect_null(v$sample_dist)
    expect_null(v$sample_dist_n_features)
    expect_s3_class(v$pca_object, "prcomp")
    expect_identical(nrow(v$pca_scores), nrow(v$sample_meta))
    expect_false(is.null(v$pca_3d))   # 12 and 15 samples
  }
  expect_length(grep("no sample distances", run$warnings, fixed = TRUE), 2L)
})

test_that("a metadata column named like a view flag is replaced, with a warning", {
  fx  <- .qv_fixture()
  fx$meta$in_pre <- "user value"
  r <- .qv_run(.qcv_pre(fx, rep(TRUE, length(fx$ids))))
  expect_true(any(grepl("column 'in_pre'", r$warnings)))
  expect_type(r$qv$with_qc$sample_meta$in_pre, "logical")
})

# ---- the loaded QC samples come from mod_met_raw() -----------------------------------

.qv_raw_config <- function(fmt, map = FALSE, exclude_qc = TRUE) {
  ids <- list(name_col = "Name")
  if (map) ids <- c(ids, list(map_from = "run_id", map_to = "sample_id"))
  list(modes = list(metabolomics = list(
    input = list(format = fmt),
    effects = list(samples = "sample_id", color = "kind"),
    qc = list(qc_flag_column = "is_QC", qc_flag_value = TRUE),
    id_columns = ids,
    sample_filter = list(enabled = TRUE, rules = list(exclude_qc = exclude_qc)))))
}

test_that("mod_met_raw() records the loaded QC samples before the sample filter", {
  ids  <- c("S1", "S2", "Ref1", "Ref2")
  meta <- data.frame(sample_id = ids, kind = c("bio", "bio", "pooled", "pooled"),
                     is_QC = c(FALSE, FALSE, TRUE, TRUE), stringsAsFactors = FALSE)
  data_df <- data.frame(Name = paste0("cpd", 1:3), stringsAsFactors = FALSE)
  for (i in seq_along(ids)) data_df[[ids[i]]] <- 100 + i + (1:3)
  raw <- suppressWarnings(suppressMessages(mod_met_raw(
    list(data = data_df, metadata = meta, format = "processed_wide"),
    .qv_raw_config("processed_wide"))))
  expect_setequal(colnames(raw$expr_raw), c("S1", "S2"))     # filtered out
  expect_identical(raw$qc_samples_loaded, c("Ref1", "Ref2")) # but recorded

  # Sample map: the data columns carry run IDs, mapped to the metadata IDs.
  runs <- paste0("run", seq_along(ids))
  data_map <- data_df
  names(data_map)[match(ids, names(data_map))] <- runs
  raw_m <- suppressWarnings(suppressMessages(mod_met_raw(
    list(data = data_map, metadata = meta, format = "processed_wide",
         sample_map = data.frame(run_id = runs, sample_id = ids)),
    .qv_raw_config("processed_wide", map = TRUE))))
  expect_identical(raw_m$qc_samples_loaded, c("Ref1", "Ref2"))
})

test_that("metadata-only samples and minimal metadata are read as loaded, not as listed", {
  cd <- function(samples) {
    df <- data.frame(Name = paste0("cpd", 1:3), stringsAsFactors = FALSE)
    for (i in seq_along(samples)) {
      df[[sprintf("Area: %s.raw (F%d)", samples[i], i)]] <- 100 + i + (1:3)
    }
    df
  }
  # The metadata lists a pooled sample, Ref9, that was never measured.
  meta <- data.frame(sample_id = c("S1", "S2", "Ref1", "Ref9"),
                     kind = c("bio", "bio", "pooled", "pooled"),
                     is_QC = c(FALSE, FALSE, TRUE, TRUE), stringsAsFactors = FALSE)
  raw <- suppressWarnings(suppressMessages(mod_met_raw(
    list(data = cd(c("S1", "S2", "Ref1")), metadata = meta, format = "cd_raw"),
    .qv_raw_config("cd_raw"))))
  expect_identical(raw$qc_samples_loaded, "Ref1")

  # No metadata file: build_minimal_meta() makes is_QC from the sample names,
  # and only a config that names that column reads it.
  raw0 <- suppressWarnings(suppressMessages(mod_met_raw(
    list(data = cd(c("S1", "S2", "QC01")), metadata = NULL, format = "cd_raw"),
    .qv_raw_config("cd_raw", exclude_qc = FALSE))))
  expect_identical(raw0$qc_samples_loaded, "QC01")
})

# ---- the payload: canonical keys unchanged, contract survives RDS ---------------------

.qv_payload_args <- function(fx, keep, res) {
  pre <- .qcv_pre(fx, keep)
  list(pre = pre, de_res = NULL,
       inputs = list(contrasts = NULL, metadata = fx$meta),
       config = .qv_config(), pca_res = res, include_legacy = TRUE)
}

test_that("adding qc_views leaves every canonical and earlier key as it was", {
  fx   <- .qv_fixture()
  keep <- rep(TRUE, length(fx$ids))
  res  <- .qv_run(.qcv_pre(fx, keep))$res
  build <- function(r) suppressWarnings(suppressMessages(
    do.call(build_shiny_payload_metabolomics, .qv_payload_args(fx, keep, r))))
  with_views <- build(res)
  res_old <- res
  res_old$objects$qc_views <- NULL
  without_views <- build(res_old)

  expect_true("qc_views" %in% names(with_views))
  expect_null(without_views$qc_views)
  same <- setdiff(names(with_views), c("qc_views", "payload_created_at"))
  expect_identical(names(without_views), names(with_views))
  for (k in same) expect_identical(with_views[[k]], without_views[[k]], info = k)

  # The canonical PCA is the samples of pre, QC included here, as before.
  expect_identical(with_views$pca_object, res$objects$norm_log_counts_pca)
  expect_identical(with_views$samples_hm, res$plots$dist_heatmap_noQC)
  expect_identical(with_views$samples_hm_w_qc, res$plots$dist_heatmap)
})

test_that("the saved payload carries the full qc_views contract through readRDS", {
  fx  <- .qv_fixture()
  pre_keep <- fx$bio
  res <- .qv_run(.qcv_pre(fx, pre_keep), qc_view = .qv_view_input(fx))$res
  out <- file.path(withr::local_tempdir(), "shiny_payload_metabolomics_test.rds")
  args <- .qv_payload_args(fx, pre_keep, res)
  suppressWarnings(suppressMessages(do.call(save_shiny_payload_metabolomics,
                                            c(args, list(out_file = out)))))
  p <- readRDS(out)

  expect_identical(p$payload_source, "metabolomics")
  qv <- p$qc_views
  .expect_qc_views_contract(qv, rownames(p$sample_meta))
  expect_identical(qv$qc_flag_column, "kind")
  expect_identical(qv$qc_flag_value, "pooled")
  expect_identical(qv$with_qc$status, "available")
  expect_identical(qv$without_qc$status, "available")

  # Without-QC is the payload's own sample set here; with-QC adds the pools.
  expect_setequal(rownames(qv$without_qc$sample_meta), rownames(p$sample_meta))
  expect_setequal(rownames(qv$with_qc$sample_meta), fx$ids)
  expect_identical(rownames(qv$with_qc$sample_meta)[qv$with_qc$sample_meta$is_pooled_qc],
                   c("Ref1", "Ref2", "Ref3"))
  # The round trip keeps the fits and the matrices exactly.
  expect_identical(qv$with_qc$pca_object, res$objects$qc_views$with_qc$pca_object)
  expect_identical(qv$without_qc$sample_dist, res$objects$qc_views$without_qc$sample_dist)
  expect_identical(dim(qv$with_qc$pca_object$rotation),
                   dim(res$objects$qc_views$with_qc$pca_object$rotation))
  # The canonical PCA (pre, without QC here) is the without-QC fit.
  expect_identical(p$pca_object, qv$without_qc$pca_object)
})
