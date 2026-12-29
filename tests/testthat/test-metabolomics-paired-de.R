# tests/testthat/test-metabolomics-paired-de.R
#
# Paired differential analysis in metabolomics (run_metabolomics_de() with
# de$paired, metab_de_pairing() in R/domain/metabolomics/03d_de_pairing.R).
# See ADR 0014. All data is synthetic and seeded.
#
# What these protect:
#   - pairing is switched on only by de$paired, and an unpaired run is
#     unchanged, including the fields it returns;
#   - a paired run pairs the biological samples by de$pairing_col, keeps the
#     contrasts' own names, and takes its fold changes from the tested log2
#     matrix (model coefficient for limma, mean within-pair difference for
#     the paired tests), never from expr_filt;
#   - a paired run records no de_model: no single fit stands in for the
#     per-contrast blocked fits;
#   - mummichog's own feature population is tested with the same design;
#   - every paired method needs log2, t_test_equal has no paired form, and a
#     missing column, a missing subject ID or pre-computed tables stop instead
#     of running unpaired.

# Six subjects (Pair_no 1-6, numeric as in a sample sheet) measured in A, B and
# C, a strong subject effect, m1-m3 raised in B and C, and two QC samples
# without a Pair_no. Columns are shuffled, so position says nothing about the
# pairing.
paired_metab_pre <- function(transform = "log2", n_subjects = 6, seed = 7) {
  groups <- c("A", "B", "C")
  n_feat <- 10
  subject <- rep(seq_len(n_subjects), length(groups))
  grp     <- rep(groups, each = n_subjects)
  withr::with_seed(seed, {
    subject_effect <- matrix(stats::rnorm(n_feat * n_subjects, sd = 1.5), nrow = n_feat)
    bio <- 12 + subject_effect[, subject, drop = FALSE] +
      outer(c(rep(1, 3), rep(0, n_feat - 3)), (grp == "B") + 2 * (grp == "C")) +
      matrix(stats::rnorm(n_feat * length(grp), sd = 0.2), nrow = n_feat)
    qc <- matrix(stats::rnorm(n_feat * 2, mean = 12, sd = 0.2), nrow = n_feat)
    shuffled <- sample(length(grp) + 2)
  })
  ids <- c(sprintf("S%02d", seq_along(grp)), "QC1", "QC2")
  mat <- cbind(bio, qc)
  dimnames(mat) <- list(sprintf("m%d", seq_len(n_feat)), ids)
  meta <- data.frame(sample_id = ids, grp = c(grp, "QC", "QC"),
                     Pair_no = c(subject, NA, NA), stringsAsFactors = FALSE)
  mat <- mat[, shuffled, drop = FALSE]
  list(expr_unscaled = mat, expr_work = mat, expr_filt = 2^mat, expr_raw = 2^mat,
       meta = meta,
       info = list(normalization = list(transform = transform, scaling = "none")))
}

paired_metab_config <- function(method = "t_test", paired = TRUE, pairing_col = "Pair_no",
                                transform = "log2") {
  de <- list(method = method, condition_column = "grp",
             p_cutoff = 0.05, linear_fc_cutoff = 1.5)
  de$paired      <- paired
  de$pairing_col <- pairing_col
  list(modes = list(metabolomics = list(
    preprocessing = list(chosen_norm = "pqn", transform = transform, scaling = "none"),
    effects       = list(samples = "sample_id", color = "grp"),
    qc            = list(qc_flag_column = "grp", qc_flag_value = "QC"),
    de            = de,
    excel         = list(group_cv = FALSE)
  )))
}

# Contrast names that make_contrast_label() would not produce, so a result
# keyed by them shows the names were kept as given.
paired_contrasts <- data.frame(
  Factor        = "grp",
  Numerator     = c("B", "C"),
  Denominator   = c("A", "A"),
  Contrast_name = c("week4_vs_base", "week8_vs_base"),
  stringsAsFactors = FALSE
)
paired_expressions <- c("B - A", "C - A")

run_paired_metab <- function(config, pre = paired_metab_pre()) {
  suppressMessages(run_metabolomics_de(pre, config, paired_contrasts))
}

# The biological samples of `pre` in matrix order, as the engines see them.
paired_metab_bio <- function(pre) {
  meta <- pre$meta[match(colnames(pre$expr_unscaled), pre$meta$sample_id), ]
  keep <- meta$grp != "QC"
  list(mat       = pre$expr_unscaled[, keep, drop = FALSE],
       condition = factor(meta$grp[keep]),
       block     = meta$Pair_no[keep])
}

# One feature's value per subject in one group, ordered by subject.
paired_metab_by_subject <- function(pre, group, feature) {
  meta <- pre$meta[pre$meta$grp == group, ]
  meta <- meta[order(meta$Pair_no), ]
  unname(pre$expr_unscaled[feature, meta$sample_id])
}


# ---- an unpaired run --------------------------------------------------------

test_that("an unpaired run is unchanged by the pairing keys", {
  for (method in c("limma", "t_test")) {
    base <- run_paired_metab(paired_metab_config(method, paired = NULL, pairing_col = NULL))
    off  <- run_paired_metab(paired_metab_config(method, paired = FALSE))
    expect_equal(off, base, info = method)
    expect_null(base[["paired"]], info = method)
    expect_null(base[["pairing"]], info = method)
  }
  # The unpaired t-test still takes its fold changes from expr_filt.
  base <- run_paired_metab(paired_metab_config("t_test", paired = NULL, pairing_col = NULL))
  expect_identical(base$de_input$fold_change_from, "expr_filt")
})


# ---- paired runs ------------------------------------------------------------

test_that("a paired t-test pairs the biological samples by subject, under the contrasts' own names", {
  pre <- paired_metab_pre()
  res <- run_paired_metab(paired_metab_config("t_test"), pre)
  b   <- paired_metab_bio(pre)

  expect_identical(names(res$de_tables), paired_contrasts$Contrast_name)
  for (i in seq_along(paired_expressions)) {
    expect_equal(res$de_tables[[i]],
                 de_paired_t_test(b$mat, b$condition, paired_expressions[i], b$block),
                 info = paired_expressions[i])
  }

  # Against stats::t.test() on values paired by hand, and the fold change as
  # the mean within-subject log2 difference of the tested matrix.
  after  <- paired_metab_by_subject(pre, "B", "m1")
  before <- paired_metab_by_subject(pre, "A", "m1")
  tbl <- res$de_tables$week4_vs_base
  expect_equal(tbl$P.Value[tbl$feature_id == "m1"],
               stats::t.test(after, before, paired = TRUE)$p.value)
  expect_equal(tbl$logFC[tbl$feature_id == "m1"], mean(after - before))

  expect_true(res$paired)
  expect_identical(res$pairing$column, "Pair_no")
  expect_identical(res$pairing$per_contrast$contrast, paired_contrasts$Contrast_name)
  expect_identical(res$pairing$per_contrast$subjects_in_both, c(6L, 6L))
  expect_identical(res$de_input$fold_change_from, "expr_unscaled")
  expect_false(any(c("QC1", "QC2") %in% res$de_input$samples))
  expect_null(res$de_model)
  expect_identical(res$contrasts$label, paired_contrasts$Contrast_name)
})

test_that("paired limma is the fixed-subject model, with no single model handed on", {
  pre <- paired_metab_pre()
  res <- run_paired_metab(paired_metab_config("limma"), pre)
  b   <- paired_metab_bio(pre)

  expected <- fit_blocked_limma_contrasts(b$mat, b$condition, b$block,
                                          paired_expressions,
                                          paired_contrasts$Contrast_name)$de_tables
  expect_equal(res$de_tables, expected)
  expect_null(res$de_model)
  expect_true(res$paired)
  expect_identical(res$de_input$fold_change_from, "expr_unscaled")
})

test_that("the paired tests share one fold change: the mean within-pair log2 difference", {
  pre <- paired_metab_pre()
  tt  <- run_paired_metab(paired_metab_config("t_test"), pre)
  wx  <- run_paired_metab(paired_metab_config("wilcoxon"), pre)
  expect_identical(names(wx$de_tables), paired_contrasts$Contrast_name)
  for (lab in paired_contrasts$Contrast_name) {
    expect_equal(wx$de_tables[[lab]]$logFC, tt$de_tables[[lab]]$logFC, info = lab)
  }
})

test_that("mummichog's own feature population is tested with the same paired design", {
  pre    <- paired_metab_pre()
  config <- paired_metab_config("t_test")
  own    <- pre
  own$info$main_population <- list(levels = NULL, source_files = NULL,
                                   unlevelled_files = NULL)
  res <- suppressMessages(mod_mummichog_population_de(
    own, de_res = list(), config = config,
    inputs = list(contrasts = paired_contrasts)))

  expect_true(res$paired)
  expect_identical(res$pairing$column, "Pair_no")
  expect_equal(res$de_tables, run_paired_metab(config, pre)$de_tables)
})


# ---- refusals ---------------------------------------------------------------

test_that("a paired run that cannot be carried out stops instead of running unpaired", {
  expect_error(run_paired_metab(paired_metab_config("t_test", pairing_col = "Subject")),
               "'Subject' is not a column of the sample metadata")
  expect_error(run_paired_metab(paired_metab_config("t_test_equal")), "no paired form")
  expect_error(run_paired_metab(paired_metab_config("t_test", pairing_col = NULL)),
               "pairing_col must name")

  log10_pre <- paired_metab_pre(transform = "log10")
  expect_error(run_paired_metab(paired_metab_config("t_test"), log10_pre),
               "paired 't_test' needs preprocessing\\$transform 'log2'")
  expect_error(run_paired_metab(paired_metab_config("wilcoxon"), log10_pre),
               "paired 'wilcoxon' needs preprocessing\\$transform 'log2'")
  expect_error(run_paired_metab(paired_metab_config("limma"), log10_pre),
               "paired limma needs preprocessing\\$transform 'log2'")

  # A biological sample without a subject ID; the QC samples have none and
  # need none.
  missing_id <- paired_metab_pre()
  missing_id$meta$Pair_no[missing_id$meta$sample_id == "S01"] <- NA
  expect_error(run_paired_metab(paired_metab_config("t_test"), missing_id),
               "have no subject ID")
  expect_error(run_paired_metab(paired_metab_config("limma"), missing_id),
               "have no subject ID")
})

test_that("pre-computed DE tables cannot be paired", {
  cfg <- paired_metab_config("t_test")$modes$metabolomics
  cfg$files <- list(de_table = list("de_B_vs_A.tsv"))
  expect_error(metab_de_pairing(cfg, "log2"), "pre-computed DE tables")
  cfg$de$paired <- FALSE
  expect_null(metab_de_pairing(cfg, "log2"))
})

test_that("config validation applies the pairing rules with the preprocessing's default transform", {
  cfg <- list(
    input = list(format = "processed_wide"),
    files = list(data = "data.csv"),
    qc = list(qc_flag_column = NULL, qc_flag_value = NULL),
    preprocessing = list(chosen_norm = "pqn"),
    de = list(method = "wilcoxon", paired = TRUE, pairing_col = "Pair_no")
  )
  # No transform configured: the preprocessing default, log2.
  expect_silent(validate_metabolomics_config(cfg))

  cfg$preprocessing$transform <- "glog10"
  expect_error(validate_metabolomics_config(cfg),
               "paired 'wilcoxon' needs preprocessing\\$transform 'log2'")

  cfg$preprocessing$transform <- "log2"
  cfg$files$de_table <- "de_B_vs_A.tsv"
  expect_error(validate_metabolomics_config(cfg), "pre-computed DE tables")
})


# ---- paired limma with the subject as a random block ------------------------

paired_dupcor_config <- function(...) {
  cfg <- paired_metab_config("limma", ...)
  cfg$modes$metabolomics$de$pairing_model <- "duplicate_correlation"
  cfg
}

test_that("pairing_model 'fixed_effect' is the default and changes nothing", {
  pre <- paired_metab_pre()
  base <- run_paired_metab(paired_metab_config("limma"), pre)
  cfg  <- paired_metab_config("limma")
  cfg$modes$metabolomics$de$pairing_model <- "fixed_effect"
  expect_equal(run_paired_metab(cfg, pre), base)
  expect_identical(base$pairing$model, "fixed_effect")
  expect_null(base$pairing$correlation)
  # The paired tests have no model to choose.
  expect_null(run_paired_metab(paired_metab_config("t_test"), pre)$pairing$model)
})

test_that("duplicate_correlation is limma ~ condition with the subject as a random block", {
  pre <- paired_metab_pre()
  res <- run_paired_metab(paired_dupcor_config(), pre)
  b   <- paired_metab_bio(pre)

  # By hand: cell-means design, one consensus correlation, contrasts.fit (exact
  # here: no value is missing).
  design <- stats::model.matrix(~ 0 + b$condition)
  colnames(design) <- levels(b$condition)
  dc  <- limma::duplicateCorrelation(b$mat, design, block = b$block)
  fit <- limma::lmFit(b$mat, design, block = b$block,
                      correlation = dc$consensus.correlation)
  cm  <- limma::makeContrasts(contrasts = paired_expressions, levels = design)
  fit <- limma::eBayes(limma::contrasts.fit(fit, cm))
  for (i in seq_along(paired_expressions)) {
    tt  <- limma::topTable(fit, coef = i, number = Inf, sort.by = "none")
    tbl <- res$de_tables[[paired_contrasts$Contrast_name[i]]]
    expect_equal(tbl$feature_id, rownames(b$mat))
    expect_equal(tbl$logFC, tt$logFC, tolerance = 1e-8, info = paired_expressions[i])
    expect_equal(tbl$P.Value, tt$P.Value, tolerance = 1e-8, info = paired_expressions[i])
    expect_equal(tbl$adj.P.Val, tt$adj.P.Val, tolerance = 1e-8, info = paired_expressions[i])
  }

  expect_true(res$paired)
  expect_identical(res$pairing$model, "duplicate_correlation")
  expect_equal(res$pairing$correlation$consensus, dc$consensus.correlation)
  expect_identical(res$pairing$correlation$n_blocks, 6L)
  expect_named(res$pairing$correlation$feature_quantiles,
               c("q10", "q25", "q50", "q75", "q90"))
  expect_identical(res$pairing$per_contrast$subjects_in_both, c(6L, 6L))
  expect_null(res$de_model)
  expect_identical(res$de_input$fold_change_from, "expr_unscaled")
})

test_that("with complete pairs both limma models give the same fold change", {
  pre <- paired_metab_pre()
  fx <- run_paired_metab(paired_metab_config("limma"), pre)
  dc <- run_paired_metab(paired_dupcor_config(), pre)
  for (lab in paired_contrasts$Contrast_name) {
    expect_equal(dc$de_tables[[lab]]$logFC, fx$de_tables[[lab]]$logFC, tolerance = 1e-8,
                 info = lab)
  }
})

test_that("a feature that cannot estimate a contrast is not tested", {
  pre <- paired_metab_pre()
  b_samples <- pre$meta$sample_id[pre$meta$grp == "B"]
  pre$expr_unscaled["m2", b_samples] <- NA
  # limma warns "Partial NA coefficients" for m2, once per contrast fit.
  res <- suppressWarnings(run_paired_metab(paired_dupcor_config(), pre))
  tbl <- res$de_tables$week4_vs_base
  expect_true(is.na(tbl$P.Value[tbl$feature_id == "m2"]))
  expect_true(is.na(tbl$logFC[tbl$feature_id == "m2"]))
  expect_false(anyNA(tbl$P.Value[tbl$feature_id != "m2"]))
  # m2 is still tested where both of its groups were measured.
  expect_false(is.na(res$de_tables$week8_vs_base$P.Value[tbl$feature_id == "m2"]))
})

test_that("duplicate_correlation is refused where it has no meaning", {
  cfg <- paired_dupcor_config()$modes$metabolomics
  expect_identical(metab_de_pairing(cfg, "log2")$model, "duplicate_correlation")

  t_cfg <- cfg
  t_cfg$de$method <- "t_test"
  expect_error(metab_de_pairing(t_cfg, "log2"), "is a limma model")

  unpaired <- cfg
  unpaired$de$paired <- FALSE
  expect_error(metab_de_pairing(unpaired, "log2"), "de\\$paired is not true")

  unknown <- cfg
  unknown$de$pairing_model <- "random"
  expect_error(metab_de_pairing(unknown, "log2"), "must be 'fixed_effect' or")
})

test_that("the dupcor engine stops when there is no correlation to estimate", {
  mat <- matrix(c(1, 2, 3, 4, 2, 3, 4, 6), nrow = 2, byrow = TRUE,
                dimnames = list(c("f1", "f2"), paste0("s", 1:4)))
  cond <- c("A", "A", "B", "B")
  expect_error(fit_dupcor_limma_contrasts(mat, cond, c("S1", "S2", "S3", "S4"),
                                          "B - A", "B_vs_A"),
               "every subject has a single sample")
  expect_error(fit_dupcor_limma_contrasts(mat, cond, rep("S1", 4), "B - A", "B_vs_A"),
               "every sample has the same subject ID")
})

test_that("the dupcor engine refuses subjects the conditions already separate", {
  # One subject per condition: limma zeroes the correlation with a warning, and
  # before this check the run went on as an unpaired fit reported as blocked.
  mat <- withr::with_seed(3, matrix(rnorm(10 * 6), nrow = 10,
                                    dimnames = list(paste0("f", 1:10), paste0("s", 1:6))))
  cond <- rep(c("A", "B"), each = 3)
  expect_error(fit_dupcor_limma_contrasts(mat, cond, rep(c("S1", "S2"), each = 3),
                                          "B - A", "B_vs_A"),
               "already tell every subject apart")
  # The pairing column set to the condition itself is the same case.
  expect_error(fit_dupcor_limma_contrasts(mat, cond, cond, "B - A", "B_vs_A"),
               "already tell every subject apart")
})

test_that("dupcor estimates equal feature-wise GLS on unbalanced, partly missing data", {
  # Unbalanced: S1-S3 in both groups, S4 a singleton in A, S5 twice in B only.
  cond  <- c("A", "A", "A", "A", "B", "B", "B", "B", "B")
  block <- c("S1", "S2", "S3", "S4", "S1", "S2", "S3", "S5", "S5")
  n_feat <- 20
  mat <- withr::with_seed(11, {
    subj <- stats::rnorm(5)[match(block, paste0("S", 1:5))]
    matrix(rep(subj, each = n_feat) + stats::rnorm(n_feat * 9) +
             rep(ifelse(cond == "B", 0.8, 0), each = n_feat),
           nrow = n_feat,
           dimnames = list(paste0("f", seq_len(n_feat)), paste0("s", 1:9)))
  })
  mat["f2", "s1"] <- NA               # partly observed, still estimable
  mat["f3", c(2:4, 6:9)] <- NA        # one sample per group: no residual df
  res <- fit_dupcor_limma_contrasts(mat, cond, block, "B - A", "B_vs_A")
  rho <- res$correlation$consensus
  fit <- res$fits$B_vs_A
  tbl <- res$de_tables$B_vs_A

  # Independent generalized least squares with the recorded correlation.
  x_all <- cbind(1, as.numeric(cond == "B"))
  for (f in setdiff(rownames(mat), "f3")) {
    obs <- !is.na(mat[f, ])
    x <- x_all[obs, , drop = FALSE]
    y <- mat[f, obs]
    b <- block[obs]
    v <- outer(b, b, function(i, j) ifelse(i == j, rho, 0))
    diag(v) <- 1
    vi <- solve(v)
    xtvx_inv <- solve(t(x) %*% vi %*% x)
    beta <- xtvx_inv %*% t(x) %*% vi %*% y
    r <- y - x %*% beta
    sigma <- sqrt(drop(t(r) %*% vi %*% r) / (length(y) - ncol(x)))
    expect_equal(unname(fit$coefficients[f, 2]), beta[2], tolerance = 1e-8, info = f)
    # limma's sigma is an unnamed vector, so it is indexed by row position.
    row <- match(f, rownames(fit$coefficients))
    expect_equal(unname(fit$stdev.unscaled[f, 2] * fit$sigma[row]),
                 sigma * sqrt(xtvx_inv[2, 2]), tolerance = 1e-8, info = f)
    expect_equal(tbl$logFC[tbl$feature_id == f], beta[2], tolerance = 1e-8, info = f)
  }

  # No residual df: not tested, and left out of the BH adjustment.
  expect_true(is.na(tbl$P.Value[tbl$feature_id == "f3"]))
  expect_true(is.na(tbl$adj.P.Val[tbl$feature_id == "f3"]))
  tested <- tbl$feature_id != "f3"
  expect_equal(tbl$adj.P.Val[tested],
               stats::p.adjust(tbl$P.Value[tested], method = "BH"))
})

test_that("the test name says which paired limma model ran", {
  expect_match(de_test_name("limma", paired = TRUE, model = "duplicate_correlation"),
               "random block")
  expect_identical(de_test_name("limma", paired = TRUE, model = "fixed_effect"),
                   de_test_name("limma", paired = TRUE))
  expect_identical(de_test_name("limma", paired = FALSE, model = "duplicate_correlation"),
                   "limma moderated t-tests")
})
