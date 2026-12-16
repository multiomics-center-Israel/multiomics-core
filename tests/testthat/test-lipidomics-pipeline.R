# tests/testthat/test-lipidomics-pipeline.R
#
# Regression tests for the lipidomics integration, on a seeded synthetic
# dataset with a KNOWN answer:
#   - 10 biological samples (A, B x 5) and 3 pooled QC samples;
#   - every B sample is diluted to half concentration (a loading effect that
#     only sample normalization removes);
#   - the first 12 lipids are truly 2x higher in B.
# On raw intensities the dilution cancels the true effect (ratio ~1) and makes
# every unchanged lipid look halved; on normalized intensities the true lipids
# are ~2x and the rest ~1x. Fold changes taken from the wrong matrix therefore
# fail these tests.
#
# Covers: the PQN argument fix, biological-sample selection (QC pools out of
# every group comparison), fold changes on normalized data, class totals on
# normalized data, the Excel export, and an end-to-end run that evaluates the
# command of every target in pipe_lipidomics().
#
# All data are synthetic.

suppressPackageStartupMessages(library(targets))

LIPID_N_TRUE <- 12L

# --- fixture --------------------------------------------------------------------

.lipid_species <- function() {
  c(paste0("PC ",  c("32:0", "32:1", "34:1", "34:2", "36:1", "36:2", "36:4", "38:4", "38:6", "40:6")),
    paste0("PE ",  c("34:1", "34:2", "36:2", "36:4", "38:4", "38:6", "40:6")),
    paste0("LPC ", c("16:0", "18:0", "18:1", "18:2", "20:4")),
    paste0("TG ",  c("48:1", "50:2", "52:2", "52:3", "54:3", "54:4", "56:6", "58:6")),
    paste0("DG ",  c("32:0", "34:1", "36:2", "36:3")),
    paste0("CE ",  c("16:0", "18:1", "18:2", "20:4")),
    paste0("PI ",  c("36:2", "38:4")))
}

#' Seeded lipid intensity table: features x 13 samples, linear scale.
.lipid_fixture <- function() {
  species <- .lipid_species()
  n_feat  <- length(species)
  bio     <- c(sprintf("A%d", 1:5), sprintf("B%d", 1:5))
  pools   <- sprintf("Pool_%d", 1:3)
  groups  <- c(rep("A", 5), rep("B", 5), rep("Pool", 3))
  rnd <- withr::with_seed(496, list(
    base  = exp(stats::rnorm(n_feat, mean = 13, sd = 1)),
    noise = matrix(exp(stats::rnorm(n_feat * 13, 0, 0.05)), nrow = n_feat)
  ))
  true_idx <- seq_len(LIPID_N_TRUE)
  # The changed lipids are minor species, so doubling them barely moves a
  # sample's total: sum normalization then recovers ~2x for them and ~1x for
  # the rest instead of trading one against the other.
  rnd$base[true_idx] <- rnd$base[true_idx] / 50
  mat <- rnd$base * rnd$noise
  dimnames(mat) <- list(species, c(bio, pools))
  mat[true_idx, groups == "B"] <- mat[true_idx, groups == "B"] * 2
  # A pool is a mix of every biological sample.
  mat[, pools] <- rowMeans(mat[, bio]) * rnd$noise[, 11:13]
  # Loading effect: every B sample at half concentration.
  mat[, groups == "B"] <- mat[, groups == "B"] * 0.5
  list(mat = mat, groups = groups, bio = bio, pools = pools,
       truth = species[true_idx])
}

#' Write the fixture as a translated CSV (group row first) under `dir`.
.write_lipid_fixture <- function(fx, dir) {
  dir.create(file.path(dir, "lipidomics"), recursive = TRUE, showWarnings = FALSE)
  body <- data.frame(Metabolite = rownames(fx$mat), fx$mat,
                     check.names = FALSE, stringsAsFactors = FALSE)
  lines <- c(paste(c("Metabolite", colnames(fx$mat)), collapse = ","),
             paste(c("Label", fx$groups), collapse = ","),
             apply(body, 1, function(r) paste(trimws(r), collapse = ",")))
  writeLines(lines, file.path(dir, "lipidomics", "data.csv"))
  invisible(dir)
}

.lipid_test_config <- function(dir, method = "limma", sample_norm = "sum",
                               scaling = "auto", transform = "log2",
                               run_plsda = NULL) {
  list(
    project = list(dir = dir, name = "lipid_fixture", analysis_round = "T01"),
    paths   = list(raw = ".", out = "outputs"),
    params  = list(seed = 1),
    modes   = list(lipidomics = list(
      input = list(format = "translated_csv", has_group_row = TRUE),
      files = list(data = "lipidomics/data.csv"),
      id_columns = list(name_col = "Metabolite"),
      normalization = list(sample_norm = sample_norm, transform = transform,
                           scaling = scaling, pseudocount = 1,
                           na_policy = "min_half"),
      sample_filter = list(enabled = FALSE),
      effects = list(samples = "sample_id", color = "condition"),
      qc = list(thresholds = list(min_samples_for_pca3d = 100,
                                  max_samples_for_heatmaps = 120)),
      de = list(method = method, condition_column = "condition",
                contrasts = list("B - A"), p_cutoff = 0.05, linear_fc_cutoff = 1.5),
      clustering = list(enabled = FALSE),
      rf    = list(run_rf = TRUE, n_trees = 100, seed = 1234),
      # PLS-DA is opt-in: NULL leaves the block out, as a default config does.
      plsda = if (!is.null(run_plsda)) list(run_plsda = run_plsda)
    ))
  )
}

#' Fixture on disk + config + preprocessed objects.
.lipid_setup <- function(..., env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  fx  <- .lipid_fixture()
  .write_lipid_fixture(fx, dir)
  config <- .lipid_test_config(dir, ...)
  pre <- suppressMessages(preprocess_lipidomics(load_lipidomics_inputs(config), config))
  list(fx = fx, dir = dir, config = config, pre = pre,
       pre_bio = suppressMessages(lipid_biological_pre(pre, config)))
}


# --- PQN argument mismatch ------------------------------------------------------

test_that("normalize_samples(method = 'pqn') reaches norm_pqn()", {
  fx <- .lipid_fixture()
  # Stopped with "unused argument (ref_samples = ...)" before the fix.
  expect_equal(normalize_samples(fx$mat, method = "pqn"), norm_pqn(fx$mat))
  qc <- match(fx$pools, colnames(fx$mat))
  expect_equal(normalize_samples(fx$mat, method = "pqn", ref_samples = qc),
               norm_pqn(fx$mat, qc_idx = qc))
  # The two references differ, so ref_samples really is passed on.
  expect_false(isTRUE(all.equal(normalize_samples(fx$mat, method = "pqn", ref_samples = qc),
                                norm_pqn(fx$mat))))
})

test_that("lipidomics preprocessing runs with sample_norm = 'pqn'", {
  s <- .lipid_setup(sample_norm = "pqn")
  expect_identical(s$pre$info$normalization$sample_norm, "pqn")
  expect_false(anyNA(s$pre$expr_work))
})


# --- biological sample selection ------------------------------------------------

test_that("is_biological_sample() and filter_to_biological() agree", {
  fx   <- .lipid_fixture()
  meta <- data.frame(sample_id = colnames(fx$mat), condition = fx$groups,
                     stringsAsFactors = FALSE)
  mask <- is_biological_sample(meta, "condition", "sample_id")
  expect_identical(meta$sample_id[mask], fx$bio)
  out <- suppressMessages(filter_to_biological(fx$mat, meta, "condition", "sample_id"))
  expect_identical(colnames(out$mat), fx$bio)
  expect_identical(out$meta, meta[mask, , drop = FALSE])
  expect_identical(levels(out$condition), c("A", "B"))

  # Flags and a configured flag column are honoured as well.
  meta$is_QC <- meta$sample_id == "A1"
  meta$kind  <- ifelse(meta$sample_id == "B5", "blank", "sample")
  mask <- is_biological_sample(meta, "condition", "sample_id", qc_flag_column = "kind")
  expect_identical(meta$sample_id[mask], setdiff(fx$bio, c("A1", "B5")))
})

test_that("lipid_biological_pre() keeps the pools for QC and out of the analysis", {
  s <- .lipid_setup()
  # The pools are in the full pre (they took part in normalization and QC).
  expect_true(all(s$fx$pools %in% colnames(s$pre$expr_work)))

  bio <- s$pre_bio
  for (m in c("expr_raw", "expr_filt", "expr_log", "expr_norm_lin", "expr_work")) {
    expect_identical(colnames(bio[[m]]), s$fx$bio, info = m)
  }
  expect_identical(as.character(bio$meta$sample_id), s$fx$bio)
  expect_identical(bio$info$technical_samples, s$fx$pools)
  expect_identical(bio$info$n_samples, length(s$fx$bio))

  # Normalization is not redone: the biological columns are unchanged.
  expect_identical(bio$expr_log, s$pre$expr_log[, s$fx$bio])
  # Scaling is recomputed over the analysed samples only.
  expect_equal(bio$expr_work, scale_metab(bio$expr_log, method = "auto"))
  expect_equal(unname(rowMeans(bio$expr_work)), rep(0, nrow(bio$expr_work)))
  expect_false(isTRUE(all.equal(bio$expr_work, s$pre$expr_work[, s$fx$bio])))

  # Nothing to set aside: the object comes back untouched.
  expect_identical(suppressMessages(lipid_biological_pre(bio, s$config)), bio)
})

test_that("a lipid seen only in the pools does not survive the missingness filter", {
  dir <- withr::local_tempdir()
  fx  <- .lipid_fixture()
  fx$mat["PI 38:4", fx$bio] <- NA          # present in the three pools only
  .write_lipid_fixture(fx, dir)
  config <- .lipid_test_config(dir)
  pre <- suppressMessages(preprocess_lipidomics(load_lipidomics_inputs(config), config))
  expect_false("PI 38:4" %in% rownames(pre$expr_filt))
  expect_true("PI 36:2" %in% rownames(pre$expr_filt))
})


# --- fold changes ---------------------------------------------------------------

test_that("fold changes are computed on normalized intensities and recover the truth", {
  for (method in c("t_test", "t_test_equal", "wilcoxon")) {
    s   <- .lipid_setup(method = method)
    de  <- suppressMessages(run_lipidomics_de(s$pre_bio, s$config))
    tbl <- de$de_tables[["B_vs_A"]]
    expect_identical(de$fold_change_from, "expr_norm_lin", info = method)

    lin <- s$pre_bio$expr_norm_lin[tbl$feature_id, ]
    a   <- s$pre_bio$meta$condition == "A"
    expect_equal(tbl$logFC, unname(log2(rowMeans(lin[, !a]) / rowMeans(lin[, a]))),
                 info = method)

    truth <- tbl$feature_id %in% s$fx$truth
    expect_true(all(abs(tbl$logFC[truth] - 1) < 0.25), info = method)
    expect_true(all(abs(tbl$logFC[!truth]) < 0.25), info = method)

    # The un-normalized matrix would have told the opposite story.
    raw    <- s$pre_bio$expr_filt[tbl$feature_id, ]
    raw_fc <- log2(rowMeans(raw[, !a]) / rowMeans(raw[, a]))
    expect_true(all(abs(raw_fc[truth]) < 0.25), info = method)
    expect_true(all(raw_fc[!truth] < -0.75), info = method)
  }
})

test_that("limma on a log2 transform reports the model's own fold change", {
  skip_if_not_installed("limma")
  s   <- .lipid_setup(method = "limma")
  de  <- suppressMessages(run_lipidomics_de(s$pre_bio, s$config))
  tbl <- de$de_tables[["B_vs_A"]]
  expect_identical(de$fold_change_from, "limma_model")

  lg <- s$pre_bio$expr_log[tbl$feature_id, ]
  a  <- s$pre_bio$meta$condition == "A"
  expect_equal(tbl$logFC, unname(rowMeans(lg[, !a]) - rowMeans(lg[, a])))

  # An independent fit on the biological samples gives the same statistics.
  design <- stats::model.matrix(~ 0 + factor(s$pre_bio$meta$condition))
  colnames(design) <- c("A", "B")
  fit <- limma::eBayes(limma::contrasts.fit(
    limma::lmFit(s$pre_bio$expr_log, design),
    limma::makeContrasts(contrasts = "B - A", levels = design)))
  ref <- limma::topTable(fit, number = Inf, sort.by = "none")
  expect_equal(tbl$P.Value, ref$P.Value)
  expect_equal(tbl$adj.P.Val, ref$adj.P.Val)

  # The pools are not a level of the design.
  expect_identical(ncol(de$de_model$design), 2L)

  truth <- tbl$feature_id %in% s$fx$truth
  expect_true(all(tbl$adj.P.Val[truth] < 0.05))
  expect_true(all(de$summary_df$pass_any_contrast[de$summary_df$feature_id %in% s$fx$truth] == 1))
})

test_that("limma without a transform still reports a log2 fold change", {
  # With transform "none" the tested matrix IS the normalized linear matrix.
  # de_limma() used to skip the fold-change override for identical matrices and
  # return the difference of linear means (thousands, not ~1).
  skip_if_not_installed("limma")
  s   <- .lipid_setup(method = "limma", transform = "none")
  expect_identical(s$pre_bio$expr_log, s$pre_bio$expr_norm_lin)
  de  <- suppressMessages(run_lipidomics_de(s$pre_bio, s$config))
  tbl <- de$de_tables[["B_vs_A"]]
  expect_identical(de$fold_change_from, "expr_norm_lin")

  lin <- s$pre_bio$expr_norm_lin[tbl$feature_id, ]
  a   <- s$pre_bio$meta$condition == "A"
  expect_equal(tbl$logFC, unname(log2(rowMeans(lin[, !a]) / rowMeans(lin[, a]))))
  truth <- tbl$feature_id %in% s$fx$truth
  expect_true(all(abs(tbl$logFC[truth] - 1) < 0.25))
  expect_true(all(abs(tbl$logFC[!truth]) < 0.25))

  # The test statistics are those of an independent fit on the same matrix.
  design <- stats::model.matrix(~ 0 + factor(s$pre_bio$meta$condition))
  colnames(design) <- c("A", "B")
  fit <- limma::eBayes(limma::contrasts.fit(
    limma::lmFit(s$pre_bio$expr_log, design),
    limma::makeContrasts(contrasts = "B - A", levels = design)))
  ref <- limma::topTable(fit, number = Inf, sort.by = "none")
  expect_equal(tbl$P.Value, ref$P.Value)
  expect_equal(tbl$adj.P.Val, ref$adj.P.Val)
  expect_equal(tbl$statistic, ref$t)

  # No unchanged lipid passes the 1.5x cutoff, whatever its p-value.
  called <- de$summary_df$feature_id[de$summary_df$pass_any_contrast == 1]
  expect_true(all(called %in% s$fx$truth))
})

#' Linear matrix whose B/A ratio of group means is exactly `ratios`, per row.
.exact_ratio_matrix <- function(ratios) {
  pattern <- 1000 * c(99, 100, 101)
  mat <- t(vapply(ratios, function(r) c(pattern, r * pattern), numeric(6)))
  dimnames(mat) <- list(sprintf("lipid_%d", seq_along(ratios)),
                        c(sprintf("A%d", 1:3), sprintf("B%d", 1:3)))
  mat
}

test_that("de_limma() computes log2 fold changes when the test and FC matrices are identical", {
  skip_if_not_installed("limma")
  ratios <- c(2, 0.5, 3, 1.49, 1.51, 1 / 1.49, 1 / 1.51, 1)
  mat    <- .exact_ratio_matrix(ratios)
  cond   <- factor(rep(c("A", "B"), each = 3))

  with_fc <- de_limma(mat, cond, "B - A", mat_for_fc = mat)
  expect_equal(with_fc$logFC, log2(ratios))     # 1, -1, 1.585, ...

  # The fold-change source changes logFC only: every test statistic is that of
  # the plain fit.
  plain <- de_limma(mat, cond, "B - A")
  expect_equal(plain$logFC, unname(rowMeans(mat[, 4:6]) - rowMeans(mat[, 1:3])))
  for (col in c("statistic", "P.Value", "adj.P.Val", "AveExpr")) {
    expect_identical(with_fc[[col]], plain[[col]], info = col)
  }
})

test_that("significance near the fold-change cutoff follows the log2 fold change", {
  skip_if_not_installed("limma")
  ratios <- c(2, 0.5, 3, 1.49, 1.51, 1 / 1.49, 1 / 1.51, 1)
  mat    <- .exact_ratio_matrix(ratios)
  cond   <- factor(rep(c("A", "B"), each = 3))
  tbl    <- de_limma(mat, cond, "B - A", mat_for_fc = mat)

  # Every changed row is clearly significant, so the cutoff alone decides.
  expect_true(all(tbl$adj.P.Val[ratios != 1] < 0.05))
  summary_df <- build_de_summary(list(B_vs_A = tbl), padj_cutoff = 0.05,
                                 log2fc_cut = log2(1.5))
  expect_identical(summary_df[["pass.B_vs_A"]] == 1,
                   c(TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE))

  # The uncorrected coefficient (a difference of linear means in the
  # thousands) would have passed every changed row, 1.49x included.
  plain <- de_limma(mat, cond, "B - A")
  wrong <- build_de_summary(list(B_vs_A = plain), 0.05, log2(1.5))
  expect_true(all(wrong[["pass.B_vs_A"]][ratios != 1] == 1))
})

test_that("leaving the pools in the design changes the limma result", {
  # Why lipid_biological_pre() exists: three near-identical pools are a third
  # group whose small variance moves the pooled residual variance.
  skip_if_not_installed("limma")
  s <- .lipid_setup(method = "limma")
  with_pools <- suppressMessages(run_lipidomics_de(s$pre, s$config))$de_tables[["B_vs_A"]]
  bio_only   <- suppressMessages(run_lipidomics_de(s$pre_bio, s$config))$de_tables[["B_vs_A"]]
  expect_equal(with_pools$logFC, bio_only$logFC)
  expect_false(isTRUE(all.equal(with_pools$P.Value, bio_only$P.Value)))
})

test_that("the pass flags follow de.use_adjusted_pval through the shared resolver", {
  s   <- .lipid_setup(method = "t_test")
  adj <- suppressMessages(run_lipidomics_de(s$pre_bio, s$config))
  cfg <- s$config
  cfg$modes$lipidomics$de$use_adjusted_pval <- FALSE
  raw <- suppressMessages(run_lipidomics_de(s$pre_bio, cfg))

  tbl <- adj$de_tables[["B_vs_A"]]
  tbl <- tbl[match(adj$summary_df$feature_id, tbl$feature_id), ]
  big <- abs(tbl$logFC) >= log2(1.5)
  expect_identical(adj$summary_df[["pass.B_vs_A"]] == 1, big & tbl$adj.P.Val < 0.05)
  expect_identical(raw$summary_df[["pass.B_vs_A"]] == 1, big & tbl$P.Value < 0.05)
  # The two gates are not the same set on this fixture.
  expect_gte(sum(raw$summary_df$pass_any_contrast == 1),
             sum(adj$summary_df$pass_any_contrast == 1))
})


# --- class analysis -------------------------------------------------------------

test_that("class totals are sums of normalized intensities", {
  s   <- .lipid_setup()
  ctx <- lipid_class_context(s$pre_bio, s$config)
  ab  <- class_abundance_analysis(ctx, lipid_annotation(s$pre_bio$row_data))
  lin <- s$pre_bio$expr_norm_lin
  cls <- s$pre_bio$row_data$lipid_class
  expect_equal(ab$totals["PC", ], colSums(lin[cls == "PC", ]))
  # Not the raw matrix: B is half-loaded there.
  expect_false(isTRUE(all.equal(ab$totals["PC", ],
                                colSums(s$pre_bio$expr_filt[cls == "PC", ]))))
  # Biological samples only: the pools never reach a total.
  expect_identical(colnames(ab$totals), s$fx$bio)
})

test_that("preprocessing stores one lipid class vocabulary for every later stage", {
  dir <- withr::local_tempdir()
  fx  <- .lipid_fixture()
  n   <- nrow(fx$mat)
  rownames(fx$mat)[(n - 2):n] <- c("Co(Q8)", "HexCer 18:1;O2/16:0", "SPB 18:1;O2")
  .write_lipid_fixture(fx, dir)
  config <- .lipid_test_config(dir)
  pre <- suppressMessages(preprocess_lipidomics(load_lipidomics_inputs(config), config))
  rd  <- pre$row_data

  # Identity is untouched; the chemistry is read from the name column.
  expect_identical(rd$feature_id, rownames(pre$expr_filt))
  expect_identical(pre$info$shorthand_source, "Name")
  expect_identical(rd$shorthand_name[match("Co(Q8)", rd$feature_id)], "Co(Q8)")
  class_of <- function(id) rd$lipid_class[rd$feature_id == id]
  expect_identical(class_of("Co(Q8)"), "Co(Q8)")
  expect_identical(class_of("HexCer 18:1;O2/16:0"), "HexCer")
  expect_identical(class_of("SPB 18:1;O2"), "SPB")
  expect_identical(class_of("PC 34:1"), "PC")

  # The biological view, the display-name step and the class analysis all
  # carry that same column: there is no second class definition downstream.
  bio <- suppressMessages(lipid_biological_pre(pre, config))
  expect_identical(bio$row_data$lipid_class, rd$lipid_class)
  shown <- annotate_lipid_row_data(bio$row_data)
  expect_identical(shown$lipid_class, rd$lipid_class)
  expect_identical(shown$shorthand_name, rd$shorthand_name)
  ab <- class_abundance_analysis(lipid_class_context(bio, config), lipid_annotation(shown))
  expect_setequal(rownames(ab$totals), unique(rd$lipid_class))
})

# The class statistics, the chain parser and the ORA are covered in
# test-lipidomics-class-analysis.R.


# --- permutation steps are seeded -----------------------------------------------

test_that("PERMANOVA is reproducible and runs on the biological groups", {
  skip_if_not_installed("vegan")
  s  <- .lipid_setup()
  r1 <- run_permanova(s$pre_bio, s$config, n_perm = 199)
  r2 <- run_permanova(s$pre_bio, s$config, n_perm = 199)
  expect_identical(r1$p_value, r2$p_value)
  expect_equal(r1$full_result$Df[1], 1)           # two groups, not three
})


# --- Excel export ---------------------------------------------------------------

test_that("write_lipidomics_final_results() writes the TSV and both workbooks", {
  skip_if_not_installed("openxlsx")
  skip_if_not_installed("limma")
  s   <- .lipid_setup()
  out <- withr::local_tempdir()
  de  <- suppressMessages(run_lipidomics_de(s$pre_bio, s$config))
  files <- suppressMessages(suppressWarnings(
    write_lipidomics_final_results(s$pre_bio, de, s$config, out)))

  expect_true(all(file.exists(files)))
  expect_true("Final_results_lipidomics.tsv" %in% basename(files))
  expect_true(any(grepl("^Final_results_ALL_P_.*\\.xlsx$", basename(files))))
  expect_true(any(grepl("^Final_results_DE_P_.*\\.xlsx$", basename(files))))

  tsv <- utils::read.delim(files[basename(files) == "Final_results_lipidomics.tsv"],
                           check.names = FALSE)
  expect_identical(nrow(tsv), nrow(s$pre_bio$expr_work))
  expect_true(all(c("feature_id", "lipid_class", "linearFC.B_vs_A", "pvalue.B_vs_A",
                    "padj.B_vs_A", "pass_any_contrast") %in% names(tsv)))
  # Biological samples only.
  expect_true(all(s$fx$bio %in% names(tsv)))
  expect_false(any(s$fx$pools %in% names(tsv)))

  # No DE result: nothing is written, and that is not an error.
  expect_identical(suppressMessages(
    write_lipidomics_final_results(s$pre_bio, NULL, s$config, out)), character(0))
})

test_that("build_lipidomics_final_results() is the table the writer saves", {
  skip_if_not_installed("openxlsx")
  skip_if_not_installed("limma")
  s   <- .lipid_setup()
  out <- withr::local_tempdir()
  de  <- suppressMessages(run_lipidomics_de(s$pre_bio, s$config))
  fr  <- suppressMessages(build_lipidomics_final_results(s$pre_bio, de))
  files <- suppressMessages(suppressWarnings(
    write_lipidomics_final_results(s$pre_bio, de, s$config, out)))
  tsv <- utils::read.delim(files[basename(files) == "Final_results_lipidomics.tsv"],
                           check.names = FALSE, stringsAsFactors = FALSE)

  expect_identical(names(tsv), names(fr))
  expect_identical(as.character(tsv$feature_id), as.character(fr$feature_id))
  for (col in names(fr)[vapply(fr, is.numeric, logical(1))]) {
    expect_equal(tsv[[col]], fr[[col]], tolerance = 1e-6, info = col)
  }

  # No DE result: no table.
  expect_null(build_lipidomics_final_results(s$pre_bio, NULL))
  expect_null(build_lipidomics_final_results(s$pre_bio, list(summary_df = NULL)))
})


# --- opt-in modules -------------------------------------------------------------

test_that("biomarker and pathway modules run only when enabled", {
  s   <- .lipid_setup()
  out <- withr::local_tempdir()
  de  <- suppressMessages(run_lipidomics_de(s$pre_bio, s$config))
  expect_null(suppressMessages(mod_lipidomics_biomarker(s$pre_bio, de, s$config, out)))
  expect_null(suppressMessages(mod_lipidomics_pathway(s$pre_bio, de, s$config, out)))
})


# --- PLS-DA is opt-in -----------------------------------------------------------

.has_rf_backend <- function() {
  requireNamespace("ranger", quietly = TRUE) ||
    requireNamespace("randomForest", quietly = TRUE)
}

test_that("PLS-DA runs only when plsda.run_plsda is true", {
  s <- .lipid_setup()                                   # no plsda block at all
  expect_null(s$config$modes$lipidomics$plsda)
  expect_null(suppressMessages(run_lipidomics_plsda(s$pre_bio, s$config)))

  off <- .lipid_setup(run_plsda = FALSE)
  expect_null(suppressMessages(run_lipidomics_plsda(off$pre_bio, off$config)))

  skip_if_not_installed("mixOmics")
  on <- .lipid_setup(run_plsda = TRUE)
  expect_false(is.null(suppressMessages(run_lipidomics_plsda(on$pre_bio, on$config))))
})

test_that("with PLS-DA off, feature selection is Random Forest alone and unchanged", {
  skip_if_not_installed("ggplot2")
  if (!.has_rf_backend()) skip("no Random Forest backend installed")
  s   <- .lipid_setup()
  out <- withr::local_tempdir()
  fs  <- suppressMessages(suppressWarnings(
    mod_lipidomics_feature_selection(s$pre_bio, s$config, out)))

  expect_false(is.null(fs$rf))
  expect_null(fs$plsda)
  expect_false(any(grepl("plsda", names(fs$plots), ignore.case = TRUE)))
  expect_false(any(grepl("plsda", basename(fs$files), ignore.case = TRUE)))
  written <- list.files(out, recursive = TRUE)
  expect_false(any(grepl("plsda", written, ignore.case = TRUE)))
  expect_true(any(grepl("rf_importance", written)))

  # Turning PLS-DA on does not change the Random Forest result.
  skip_if_not_installed("mixOmics")
  on   <- .lipid_setup(run_plsda = TRUE)
  out2 <- withr::local_tempdir()
  fs_on <- suppressMessages(suppressWarnings(
    mod_lipidomics_feature_selection(on$pre_bio, on$config, out2)))
  expect_false(is.null(fs_on$plsda))
  expect_identical(fs_on$rf$importance_df, fs$rf$importance_df)
})

test_that("with PLS-DA off, the QC module makes no PLS-DA cross-validation or confusion output", {
  skip_if_not_installed("ggplot2")
  if (!.has_rf_backend()) skip("no Random Forest backend installed")
  s   <- .lipid_setup()
  out <- withr::local_tempdir()
  fs  <- suppressMessages(suppressWarnings(
    mod_lipidomics_feature_selection(s$pre_bio, s$config, out)))
  qc  <- suppressMessages(suppressWarnings(
    mod_lipidomics_qc_enhanced(s$pre_bio, list(objects = list()), fs, s$config, out)))

  expect_false(any(grepl("plsda", names(qc$plots), ignore.case = TRUE)))
  expect_false(any(grepl("plsda", basename(qc$files), ignore.case = TRUE)))
  expect_false(any(grepl("plsda", list.files(out, recursive = TRUE), ignore.case = TRUE)))
  # The rest of the module still runs.
  expect_gt(length(qc$files), 0)
})

test_that("PLS-DA plots say what they show", {
  skip_if_not_installed("ggplot2")
  cv_plot <- plot_plsda_cv(list(accuracy = c(0.75, 1, 1), optimal_ncomp = 2L))
  expect_identical(cv_plot$labels$y, "Balanced accuracy (1 - BER)")

  cm <- table(True = factor(c("A", "A", "B", "B")), Predicted = factor(c("A", "A", "B", "B")))
  cm_plot <- plot_plsda_confusion(list(confusion_matrix = cm, accuracy = 1))
  expect_match(cm_plot$labels$title, "training data", fixed = TRUE)
  expect_match(cm_plot$labels$subtitle, "Resubstitution accuracy", fixed = TRUE)
  expect_match(cm_plot$labels$subtitle, "not cross-validated", fixed = TRUE)
})


# --- the plan -------------------------------------------------------------------

.lipid_plan <- function() {
  plan <- pipe_lipidomics()
  stats::setNames(plan, vapply(plan, function(t) t$settings$name, character(1)))
}

.plan_deps <- function(tgt) all.vars(tgt$command$expr)

test_that("pipe_lipidomics() routes every group analysis through lipid_pre_bio", {
  plan <- .lipid_plan()
  expect_true(all(c("lipid_pre", "lipid_pre_bio", "lipid_de_res", "lipid_clustering_obj",
                    "lipid_class_res", "lipid_final_results", "lipid_report") %in% names(plan)))
  for (nm in c("lipid_de_res", "lipid_clustering_obj", "lipid_feature_sel_res",
               "lipid_class_res", "lipid_final_results", "lipid_biomarker_res",
               "lipid_pathway_res", "lipid_qc_enhanced", "lipid_report")) {
    deps <- .plan_deps(plan[[nm]])
    expect_true("lipid_pre_bio" %in% deps, info = nm)
    expect_false("lipid_pre" %in% deps, info = nm)
  }
  # The QC diagnostics keep every sample.
  for (nm in c("lipid_qc_pre_obj", "lipid_qc_report", "lipid_pool_cv")) {
    expect_true("lipid_pre" %in% .plan_deps(plan[[nm]]), info = nm)
  }
})

test_that("_targets.R wires lipidomics in and keeps it out of bundle mode", {
  src <- readLines(file.path(e2e_repo_root(), "_targets.R"))
  expect_true(any(grepl("cfg_raw$modes$lipidomics", src, fixed = TRUE) &
                  grepl("pipe_lipidomics()", src, fixed = TRUE)))
  guard <- paste(src[grep("single <- intersect", src, fixed = TRUE) + 0:1], collapse = " ")
  expect_match(guard, "lipidomics", fixed = TRUE)
})

test_that("validate_config() validates the lipidomics block", {
  dir    <- withr::local_tempdir()
  config <- .lipid_test_config(dir)
  expect_error(validate_config(config), NA)
  config$modes$lipidomics$normalization$sample_norm <- "not_a_method"
  expect_error(validate_config(config), "sample_norm")
})


# --- end to end: every target of the plan, in order ------------------------------

test_that("the lipidomics plan runs end to end and recovers the injected signal", {
  skip_if_not_installed("limma")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("openxlsx")
  skip_if_not_installed("rmarkdown")
  if (!rmarkdown::pandoc_available()) skip("pandoc not available")

  dir <- withr::local_tempdir()
  fx  <- .lipid_fixture()
  .write_lipid_fixture(fx, dir)
  config <- .lipid_test_config(dir)
  config$modes$lipidomics$clustering <- list(
    enabled = TRUE, group_col = "condition", min_groups = 2,
    de_source = "any_contrast",
    steps = list(hierarchical = list(enabled = TRUE, distance = "euclidean",
                                     linkage = "complete"),
                 partition = list(enabled = FALSE),
                 binary_patterns = list(enabled = FALSE)),
    heatmap = list(cluster_cols = TRUE))

  env <- new.env(parent = environment())
  env$config  <- validate_config(config)
  env$run_dir <- get_run_out_dir(env$config)
  plan <- .lipid_plan()

  # The report templates are resolved relative to the repository root, which is
  # where tar_make() runs the plan from.
  withr::with_dir(e2e_repo_root(), {
    for (nm in names(plan)) {
      value <- NULL
      for (e in as.list(plan[[nm]]$command$expr)) {
        value <- suppressMessages(suppressWarnings(eval(e, env)))
      }
      assign(nm, value, envir = env)
    }
  })

  # Preprocessing kept the pools; the analysis view does not have them.
  expect_true(all(fx$pools %in% colnames(env$lipid_pre$expr_work)))
  expect_identical(colnames(env$lipid_pre_bio$expr_work), fx$bio)

  # DE: the injected lipids, and only those, are called.
  de <- env$lipid_de_res
  expect_error(assert_de_contract(de, stage = "lipidomics"), NA)
  called <- de$summary_df$feature_id[de$summary_df$pass_any_contrast == 1]
  expect_setequal(called, fx$truth)
  expect_true(all(de$summary_df[["linearFC.B_vs_A"]][de$summary_df$feature_id %in% fx$truth] > 1.5))

  # Outputs of each integrated stage.
  expect_false(is.null(env$lipid_qc_pre_obj$plots))
  expect_false(is.null(env$lipid_class_res$abundance$stats))
  expect_false(is.null(env$lipid_class_res$ora))
  expect_false("pairing" %in% names(env$lipid_class_res))
  expect_type(env$lipid_clustering_obj, "list")
  expect_false(is.null(env$lipid_pool_cv$cv_result))
  expect_null(env$lipid_biomarker_res)
  expect_null(env$lipid_pathway_res)

  # PLS-DA is off by default: nothing is computed, written or reported for it,
  # and Random Forest is there.
  expect_null(env$lipid_feature_sel_res$plsda)
  expect_false(is.null(env$lipid_feature_sel_res$rf))
  expect_false(any(grepl("plsda", list.files(dir, recursive = TRUE), ignore.case = TRUE)))
  html <- paste(readLines(env$lipid_report, warn = FALSE), collapse = "\n")
  expect_false(grepl('id="pls-da"', html, fixed = TRUE))
  expect_true(grepl('id="random-forest"', html, fixed = TRUE))

  for (nm in c("lipid_standard_outputs", "lipid_final_results", "lipid_qc_report",
               "lipid_report", "lipid_pipeline_summary")) {
    files <- env[[nm]]
    expect_gt(length(files), 0)
    expect_true(all(file.exists(files)), info = nm)
    expect_true(all(file.size(files) > 0), info = nm)
  }
  expect_true(any(grepl("\\.xlsx$", env$lipid_final_results)))
  expect_match(basename(env$lipid_report), "report_lipidomics\\.html$")

  # Everything was written under the run directory, nothing into the repo.
  written <- unlist(lapply(c("lipid_standard_outputs", "lipid_final_results",
                             "lipid_report", "lipid_shiny_payload"), function(nm) env[[nm]]))
  expect_true(all(startsWith(normalizePath(written), normalizePath(dir))))

  # --- Shiny payload: the contract, filled from the objects above ---
  expect_match(basename(env$lipid_shiny_payload), "^shiny_payload_lipidomics_.*\\.rds$")
  p <- readRDS(env$lipid_shiny_payload)
  expect_identical(p$payload_source, "lipidomics")
  expect_true(all(get_canonical_keys() %in% names(p)))
  expect_error(assert_shiny_payload_contract(p, strict = TRUE, context = "lipidomics"), NA)

  # The analysed samples, and the PCA rows in sample_meta order.
  expect_identical(rownames(p$sample_meta), fx$bio)
  expect_identical(colnames(p$expr_norm), fx$bio)
  expect_identical(rownames(p$pca_object$x), rownames(p$sample_meta))
  expect_s3_class(p$samples_hm, "pheatmap")
  expect_null(p$pca_3d)   # the fixture sets min_samples_for_pca3d above its 10 samples
  expect_identical(nrow(p$analysis_info$display_fill), 0L)

  # With the pools: a separate fit, the one the QC report shows.
  qa <- p$qc_all_samples
  expect_identical(rownames(qa$sample_meta), colnames(env$lipid_pre$expr_work))
  expect_identical(qa$sample_meta$analysed, rownames(qa$sample_meta) %in% fx$bio)
  expect_identical(rownames(qa$pca_object$x), rownames(qa$sample_meta))
  expect_equal(qa$pca_object$x, env$lipid_qc_pre_obj$objects$norm_log_counts_pca$x)

  # DE keys are the pipeline's: flags, counts, cutoffs and exact fold changes.
  sdf <- de$summary_df
  expect_identical(p$de_stats$feature_id, sdf$feature_id)
  expect_identical(p$de_stats[["pass.B_vs_A"]], sdf[["pass.B_vs_A"]])
  tbl <- de$de_tables[["B_vs_A"]]
  l2  <- p$de_stats[["log2FC.B_vs_A"]]
  expect_identical(l2, tbl$logFC[match(p$de_stats$feature_id, tbl$feature_id)])
  expect_equal(abs(p$de_stats[["linearFC.B_vs_A"]]), signif(2^abs(l2), 3))
  expect_identical(p$de_sig_stats$feature_id, sdf$feature_id[sdf$pass_any_contrast == 1])
  expect_identical(p$de_summary, lipid_de_counts(de)$per_contrast)
  expect_identical(p$contrasts$Contrast_name, names(de$de_tables))
  thr <- lipid_de_thresholds(env$config$modes$lipidomics$de)
  expect_identical(c(p$padj_cutoff, p$log_fc_cutoff, p$fc_cutoff),
                   c(thr$p_cutoff, thr$log2fc_cutoff, thr$linear_fc_cutoff))
  expect_identical(p$de_rule$use_adjusted_p, thr$use_adjusted_p)
  expect_identical(p$de_rule$label, lipid_de_rule_label(thr))
  expect_identical(p$norm_method, "sum/log2/auto")
  expect_identical(p$analysis_info$fold_change_from, "limma_model")
  expect_true(p$analysis_info$ave_expr_is_log2)
  expect_false(p$analysis_info$paired)
  expect_setequal(p$de_final_table$feature_id, fx$truth)
  expect_true(is.raw(p$all_final_xlsx) && is.raw(p$de_final_xlsx))
  de_xlsx <- env$lipid_final_results[grepl("^Final_results_DE_P_", basename(env$lipid_final_results))]
  expect_identical(p$de_final_xlsx, readBin(de_xlsx, "raw", file.size(de_xlsx)))
  expect_false(is.null(p$clust_heatmap_hier))

  # Class analysis: the module's tables and figures, without file paths.
  lc <- p$lipid_class
  expect_false(any(c("files", "annotation", "chains") %in% names(lc)))
  expect_identical(lc$abundance$stats, env$lipid_class_res$abundance$stats)
  expect_identical(lc$ora, env$lipid_class_res$ora)
  expect_identical(lc$fdr_cutoff, lipid_class_fdr_cutoff())
  expect_true(all(c("class_abundance", "class_ora", "structure_map") %in% names(lc$notes)))
  expect_true("class_source" %in% names(lc$coverage$per_lipid))

  # Nomenclature: the report and the payload come from the same functions.
  nm <- p$lipid_nomenclature
  expect_identical(nm, lipid_shiny_nomenclature_block(env$lipid_pre_bio))
  rd  <- env$lipid_pre_bio$row_data
  tally <- lipid_class_glossary_counts(
    rd[as.character(rd$feature_id) %in% rownames(env$lipid_pre_bio$expr_work), , drop = FALSE])
  expect_identical(nm$coverage$n_features, nrow(env$lipid_pre_bio$expr_work))
  expect_identical(nm$coverage$n_matched, tally$n_matched)
  expect_identical(nm$coverage$unmatched, tally$unmatched)
  html_flat <- gsub("[[:space:]]+", " ", html)
  for (title in lipid_nomenclature_guide_tabs()) {
    expect_match(html_flat, title, fixed = TRUE, info = title)
  }
  # pandoc renders the note's apostrophe as a typographic one, as it did when
  # the note was markdown: match text without it.
  expect_match(html_flat, "class dictionary, which also names the classes in the result tables",
               fixed = TRUE)
  expect_match(html_flat, sprintf(
    "of %s analysed lipid features, %s carry one of %d classes of this glossary",
    format(nm$coverage$n_features, big.mark = ","), format(nm$coverage$n_matched, big.mark = ","),
    nm$coverage$n_classes_present), fixed = TRUE)
})


# --- end to end, paired ----------------------------------------------------------

test_that("a paired lipidomics run goes end to end and the reports describe it", {
  skip_if_not_installed("limma")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("openxlsx")
  skip_if_not_installed("rmarkdown")
  if (!rmarkdown::pandoc_available()) skip("pandoc not available")

  dir <- withr::local_tempdir()
  fx  <- .lipid_fixture()
  .write_lipid_fixture(fx, dir)
  config <- .lipid_test_config(dir)
  config$modes$lipidomics$de$paired      <- TRUE
  config$modes$lipidomics$de$pairing_col <- "subject"

  env <- new.env(parent = environment())
  env$config  <- validate_config(config)
  env$run_dir <- get_run_out_dir(env$config)
  plan <- .lipid_plan()

  withr::with_dir(e2e_repo_root(), {
    for (nm in names(plan)) {
      value <- NULL
      for (e in as.list(plan[[nm]]$command$expr)) {
        value <- suppressMessages(suppressWarnings(eval(e, env)))
      }
      if (nm == "lipid_pre") {
        # The fixture has no metadata file: A1 and B1 are subject 1, and so
        # on; a pool is its own subject.
        value$meta$subject <- sub("^[AB]", "", value$meta$sample_id)
      }
      assign(nm, value, envir = env)
    }
  })

  de <- env$lipid_de_res
  expect_true(de$paired)
  expect_identical(de$fold_change_from, "limma_blocked_model")
  expect_identical(de$pairing$per_contrast$subjects_in_both, 5L)
  called <- de$summary_df$feature_id[de$summary_df$pass_any_contrast == 1]
  expect_setequal(called, fx$truth)

  # PERMANOVA was not run, and the result says why.
  expect_null(env$lipid_qc_enhanced$permanova)
  expect_match(env$lipid_qc_enhanced$permanova_skipped, "paired design", fixed = TRUE)
  expect_false(any(grepl("permanova", list.files(dir, recursive = TRUE), ignore.case = TRUE)))

  html <- paste(readLines(env$lipid_report, warn = FALSE), collapse = "\n")
  expect_match(html, "with the subject as a fixed effect", fixed = TRUE)
  expect_match(html, "PERMANOVA was not run because this is a paired design", fixed = TRUE)
  expect_match(html, "Subjects measured in both groups", fixed = TRUE)
  expect_match(html, "within-subject difference in log2 normalized intensity", fixed = TRUE)
  expect_match(html, "treat the samples as independent", fixed = TRUE)

  # The class analysis is paired by the same keys, with the same method, and
  # the report says so.
  expect_identical(env$lipid_class_res$pairing, list(column = "subject", method = "limma"))
  expect_false(is.null(env$lipid_class_res$abundance$stats))
  # pandoc wraps long paragraphs, so the sentences are matched with any white
  # space between their words.
  html_flat <- gsub("[[:space:]]+", " ", html)
  expect_match(html_flat, "with the subject as a fixed effect, on log2(total + 1)", fixed = TRUE)
  expect_match(html_flat,
               "The differential analysis and the lipid class statistics used the pairing",
               fixed = TRUE)
  expect_match(html_flat, "within-subject difference in log2(total + 1)", fixed = TRUE)

  for (nm in c("lipid_final_results", "lipid_qc_report", "lipid_report",
               "lipid_pipeline_summary", "lipid_shiny_payload")) {
    expect_true(all(file.exists(env[[nm]])), info = nm)
  }

  # The Shiny payload says what ran, for the app to name the test.
  p <- readRDS(env$lipid_shiny_payload)
  expect_true(p$analysis_info$paired)
  expect_identical(p$analysis_info$pairing_column, "subject")
  expect_identical(p$analysis_info$fold_change_from, "limma_blocked_model")
  expect_identical(p$analysis_info$pairing_per_contrast, de$pairing$per_contrast)
  expect_identical(p$analysis_info$de_test, lipid_de_test_name("limma", paired = TRUE))
  expect_identical(p$lipid_class$pairing, list(column = "subject", method = "limma"))
  expect_match(p$lipid_class$test_phrase, "subject as a fixed effect", fixed = TRUE)
  expect_error(assert_shiny_payload_contract(p, strict = TRUE, context = "lipidomics"), NA)
})
