# tests/testthat/test-metab-qc-samples.R
#
# Which metabolomics samples are QC is decided by qc.qc_flag_column and
# qc.qc_flag_value alone (metab_qc_flag_mask()). These tests pin:
#   - the config contract: values, two explicit nulls, or an error, and that a
#     missing key and an explicit null stay distinct after reading YAML;
#   - that nothing is detected from sample or group names;
#   - that differential abundance, QEA/ssGSEA, clustering and the "without QC"
#     plots end up with the same biological samples, read from their outputs;
#   - that the functions shared with lipidomics keep the name-based rule when
#     they are not given an explicit mask.
#
# The value matching itself, build_qc_subsets() and the load-time warning are
# in test-metab-qc-sample-filter.R. All data is synthetic and seeded.

# ---- fixtures ----------------------------------------------------------------

QC_NONE      <- list(qc_flag_column = NULL, qc_flag_value = NULL)
QC_TREATMENT <- list(qc_flag_column = "treatment", qc_flag_value = "QC")

# Three biological groups of four, one of them named like a pool and one sample
# whose id starts with "QC", plus two pooled-QC samples. Six features differ
# between A and B, so differential abundance has features to hand to clustering.
.qc_fixture <- function() {
  bio_ids   <- c("S1", "S2", "S3", "QC_run1", "S5", "S6", "S7", "S8",
                 "S9", "S10", "S11", "S12")
  qc_ids    <- c("Q1", "Q2")
  ids       <- c(bio_ids, qc_ids)
  treatment <- c(rep(c("A", "B", "pool_A"), each = 4), "QC", "QC")
  mat <- withr::with_seed(11, matrix(
    stats::rnorm(20 * length(ids), mean = 10, sd = 0.3), nrow = 20,
    dimnames = list(sprintf("f%02d", 1:20), ids)
  ))
  mat[1:6, treatment == "B"] <- mat[1:6, treatment == "B"] + 3
  meta <- data.frame(sample_id = ids, treatment = treatment,
                     stringsAsFactors = FALSE)
  pre <- list(expr_raw = 2^mat, expr_filt = 2^mat, expr_log = mat,
              expr_work = mat, expr_unscaled = mat, meta = meta,
              row_data = data.frame(feature_id = rownames(mat),
                                    row.names = rownames(mat),
                                    stringsAsFactors = FALSE),
              info = list(normalization = list(scaling = "none")))
  list(mat = mat, meta = meta, pre = pre, bio_ids = bio_ids, qc_ids = qc_ids,
       contrasts = data.frame(Numerator = "B", Denominator = "A",
                              Contrast_name = "B_vs_A", stringsAsFactors = FALSE))
}

.qc_config <- function(qc) {
  list(modes = list(metabolomics = list(
    effects    = list(samples = "sample_id", color = "treatment"),
    de         = list(method = "limma", condition_column = "treatment",
                      p_cutoff = 0.05, linear_fc_cutoff = 1.5),
    clustering = list(enabled = TRUE, group_col = "treatment", steps = list(
      hierarchical    = list(enabled = TRUE),
      partition       = list(enabled = FALSE),
      binary_patterns = list(enabled = FALSE))),
    qc         = qc
  )))
}

# A config that passes every other validation rule, so the QC keys are the only
# thing a test varies.
.valid_mode_cfg <- function(qc) {
  cfg <- list(input = list(format = "processed_wide"),
              files = list(data = "data.csv"))
  cfg["qc"] <- list(qc)
  cfg
}


# ---- the config contract -----------------------------------------------------

test_that("missing QC keys are a config error that shows both ways to write them", {
  fx <- .qc_fixture()
  for (qc in list(NULL, list(), list(enabled = TRUE))) {
    expect_error(metab_qc_flag_mask(fx$meta, qc), "are not set")
    expect_error(validate_metabolomics_config(.valid_mode_cfg(qc)), "are not set")
  }
  expect_error(validate_metabolomics_config(
    .valid_mode_cfg(list(qc_flag_column = "treatment"))),
    "qc\\.qc_flag_value is not set")
  expect_error(metab_qc_flag_mask(fx$meta, list(qc_flag_value = "QC")),
               "qc\\.qc_flag_column is not set")

  # The message carries a paste-ready example of each valid state.
  msg <- tryCatch(metab_qc_flag_mask(NULL, list()), error = conditionMessage)
  expect_match(msg, "qc_flag_column: \"treatment\"", fixed = TRUE)
  expect_match(msg, "qc_flag_value: \"QC\"", fixed = TRUE)
  expect_match(msg, "qc_flag_column: null", fixed = TRUE)
  expect_match(msg, "qc_flag_value: null", fixed = TRUE)

  expect_silent(validate_metabolomics_config(.valid_mode_cfg(QC_NONE)))
  expect_silent(validate_metabolomics_config(.valid_mode_cfg(QC_TREATMENT)))
})

test_that("a half-set or non-scalar QC config stops instead of selecting samples", {
  fx <- .qc_fixture()
  for (qc in list(list(qc_flag_column = "treatment", qc_flag_value = NULL),
                  list(qc_flag_column = NULL, qc_flag_value = "QC"))) {
    expect_error(metab_qc_flag_mask(fx$meta, qc), "set together or both be null")
  }
  # A vector would be recycled against the samples; an empty name matches none.
  for (qc in list(list(qc_flag_column = "treatment", qc_flag_value = c("QC", "pool_A")),
                  list(qc_flag_column = c("treatment", "sample_id"), qc_flag_value = "QC"),
                  list(qc_flag_column = "", qc_flag_value = "QC"),
                  list(qc_flag_column = "treatment", qc_flag_value = NA))) {
    expect_error(metab_qc_flag_mask(fx$meta, qc), "one metadata column")
  }
})

test_that("a missing key and an explicit null stay distinct after loading YAML", {
  skip_if_not_installed("yaml")

  write_cfg <- function(qc_lines) {
    path <- withr::local_tempfile(fileext = ".yaml", .local_envir = parent.frame())
    writeLines(c(
      "modes:",
      "  metabolomics:",
      "    input:",
      "      format: \"processed_wide\"",
      "    files:",
      "      data: \"data.csv\"",
      "    qc:",
      "      enabled: true",
      qc_lines
    ), path)
    load_config(path)$modes$metabolomics
  }
  fx <- .qc_fixture()

  # Explicit nulls, in both YAML spellings: the keys survive loading.
  for (null in c("null", "~")) {
    cfg <- write_cfg(c(paste("      qc_flag_column:", null),
                       paste("      qc_flag_value:", null)))
    expect_true(all(c("qc_flag_column", "qc_flag_value") %in% names(cfg$qc)),
                info = null)
    expect_silent(validate_metabolomics_config(cfg))
    expect_identical(metab_qc_flag_mask(fx$meta, cfg$qc), rep(FALSE, nrow(fx$meta)),
                     info = null)
  }

  # Keys absent: the same file without the two lines is rejected.
  cfg <- write_cfg(character(0))
  expect_false(any(c("qc_flag_column", "qc_flag_value") %in% names(cfg$qc)))
  expect_error(validate_metabolomics_config(cfg), "are not set")

  # One key absent.
  cfg <- write_cfg("      qc_flag_column: \"treatment\"")
  expect_error(validate_metabolomics_config(cfg), "qc\\.qc_flag_value is not set")

  # Values.
  cfg <- write_cfg(c("      qc_flag_column: \"treatment\"",
                     "      qc_flag_value: \"QC\""))
  expect_silent(validate_metabolomics_config(cfg))
  expect_identical(fx$meta$sample_id[metab_qc_flag_mask(fx$meta, cfg$qc)], fx$qc_ids)
})

test_that("the shipped metabolomics template states its QC samples", {
  skip_if_not_installed("yaml")
  root <- normalizePath(if (dir.exists("R")) "." else "../..")
  qc <- yaml::read_yaml(
    file.path(root, "config/templates/metabolomics_template.yaml")
  )$modes$metabolomics$qc
  expect_true(all(c("qc_flag_column", "qc_flag_value") %in% names(qc)))
  expect_silent(metab_qc_flag_mask(NULL, qc))
})


# ---- filter_to_biological(): explicit mask vs name-based rule ----------------

test_that("an explicit mask removes exactly the masked samples, by sample id", {
  fx <- .qc_fixture()
  # Metadata in a different order from the matrix columns.
  meta  <- fx$meta[withr::with_seed(5, sample(nrow(fx$meta))), , drop = FALSE]
  is_qc <- metab_qc_flag_mask(meta, QC_TREATMENT)

  res <- suppressMessages(
    filter_to_biological(fx$mat, meta, "treatment", "sample_id",
                         label = "test", is_qc = is_qc))

  expect_setequal(colnames(res$mat), fx$bio_ids)
  # Each column still holds its own sample's values.
  expect_identical(colnames(res$mat), res$meta$sample_id)
  expect_identical(res$mat, fx$mat[, res$meta$sample_id, drop = FALSE])
  # The group called pool_A and the sample called QC_run1 are biological.
  expect_setequal(levels(res$condition), c("A", "B", "pool_A"))
})

test_that("an all-FALSE mask keeps every sample; only a missing mask uses names", {
  fx <- .qc_fixture()

  # Declared QC-free: nothing goes, although ids and groups look like QC/pool.
  none <- filter_to_biological(fx$mat, fx$meta, "treatment", "sample_id",
                               label = "test",
                               is_qc = metab_qc_flag_mask(fx$meta, QC_NONE))
  expect_identical(colnames(none$mat), colnames(fx$mat))
  expect_identical(none$meta, fx$meta)

  # No mask at all is the lipidomics path: the name-based rule, which drops
  # the pool_A group and the QC-named sample as well.
  legacy <- suppressMessages(
    filter_to_biological(fx$mat, fx$meta, "treatment", "sample_id", label = "test"))
  expect_setequal(colnames(legacy$mat), c("S1", "S2", "S3", "S5", "S6", "S7", "S8"))
})

test_that("a mask that does not fit the metadata is refused", {
  fx <- .qc_fixture()
  for (bad in list(c(TRUE, FALSE), rep(NA, nrow(fx$meta)),
                   rep("FALSE", nrow(fx$meta)))) {
    expect_error(
      filter_to_biological(fx$mat, fx$meta, "treatment", "sample_id",
                           label = "test", is_qc = bad),
      "is_qc must be a logical vector")
  }
})


# ---- every consumer ends up with the same biological samples -----------------

# Runs each metabolomics consumer on the fixture and reads, from what each one
# returns or writes, the samples it was left with after QC exclusion.
.consumer_samples <- function(fx, qc, env = parent.frame()) {
  config  <- .qc_config(qc)
  out_dir <- withr::local_tempdir(.local_envir = env)
  quiet   <- function(expr) suppressWarnings(suppressMessages(expr))

  de  <- quiet(run_metabolomics_de(fx$pre, config, fx$contrasts))
  enr <- quiet(.metab_de_matrix_condition(fx$pre, config))
  cl  <- quiet(mod_metabolomics_clustering(fx$pre, de, config, out_dir))

  subsets <- build_qc_subsets(
    fx$pre$expr_work, fx$pre$expr_filt, fx$pre$meta, "sample_id",
    is_qc = metab_qc_flag_mask(fx$pre$meta, qc))

  # The QC suite's "without QC" run, with the PCA only: its scores table names
  # the samples it analysed.
  suite_dir <- file.path(out_dir, "no_qc")
  dir.create(suite_dir)
  plots <- list(pca = TRUE, density = FALSE, boxplot = FALSE, histogram = FALSE,
                rle = FALSE, heatmap_correlation = FALSE,
                heatmap_distance = FALSE, heatmap_expression = FALSE)
  suite_files <- quiet(qc_full_metabolomics_suite(
    mat = fx$pre$expr_work, meta = fx$pre$meta, stage = "log", pseudocount = 1,
    cfg = c(qc, list(plots = plots)), cfg_mode = config$modes$metabolomics,
    out_dir = suite_dir, subset_mode = "no_qc"))
  metrics <- utils::read.delim(file.path(suite_dir, "metrics_summary.tsv"),
                               stringsAsFactors = FALSE)
  scores  <- file.path(suite_dir, "pca_scores.tsv")

  list(
    de           = de$de_input$samples,
    enrichment   = colnames(enr$mat),
    clustering   = sub("\\.zscore$", "", colnames(cl$excel_order$zscore_mat)),
    qc_pre       = colnames(subsets[[length(subsets)]]$expr_work),
    suite        = if (file.exists(scores)) {
      as.character(utils::read.delim(scores, stringsAsFactors = FALSE)$sample)
    },
    suite_status = metrics$status,
    suite_files  = suite_files,
    n_de_features = sum(de$summary_df$pass_any_contrast == 1, na.rm = TRUE)
  )
}

test_that("DE, enrichment, clustering and the no-QC plots share one sample set", {
  fx   <- .qc_fixture()
  seen <- .consumer_samples(fx, QC_TREATMENT)

  # Clustering only runs on DE features; without them it would show nothing.
  expect_gte(seen$n_de_features, 2)
  for (consumer in c("de", "enrichment", "clustering", "qc_pre", "suite")) {
    expect_setequal(seen[[consumer]], fx$bio_ids)
  }
  # DE and enrichment agree on column order as well as membership.
  expect_identical(seen$de, seen$enrichment)
})

test_that("an experiment without QC runs every consumer on all samples", {
  fx      <- .qc_fixture()
  all_ids <- colnames(fx$mat)
  seen    <- .consumer_samples(fx, QC_NONE)

  for (consumer in c("de", "enrichment", "clustering", "qc_pre")) {
    expect_setequal(seen[[consumer]], all_ids)
  }
  # The no-QC suite has nothing to remove: it records that and draws nothing.
  expect_identical(seen$suite_status, "skipped_no_qc_samples")
  expect_null(seen$suite)
  expect_false(any(grepl("\\.png$", seen$suite_files)))
})


# ---- lipidomics is not touched -----------------------------------------------

test_that("lipidomics callers pass no explicit mask", {
  # Lipidomics shares filter_to_biological() and build_qc_subsets(). It keeps
  # the name-based behaviour only as long as it does not pass is_qc; what that
  # behaviour is, is pinned in test-filter-to-biological.R,
  # test-lipidomics-pipeline.R and test-metab-qc-sample-filter.R.
  for (fn in list(mod_lipidomics_clustering, mod_lipidomics_qc_pre,
                  lipid_is_biological)) {
    body_txt <- paste(deparse(body(fn)), collapse = " ")
    expect_false(grepl("is_qc", body_txt, fixed = TRUE))
    expect_false(grepl("metab_qc_flag_mask", body_txt, fixed = TRUE))
  }
  expect_null(formals(filter_to_biological)$is_qc)
  expect_null(formals(build_qc_subsets)$is_qc)
})
