# tests/testthat/test-lipidomics-paired-de.R
#
# Paired differential analysis in lipidomics (run_lipidomics_de() with
# de$paired, R/domain/lipidomics/03b_de_pairing.R). See ADR 0010.
# All data is synthetic and seeded.
#
# References are computed independently of the pipeline: stats::t.test() and
# stats::wilcox.test() on vectors paired by hand, and limma on a design written
# out here.
#
# What these protect:
#   - pairing is switched on only by de$paired, and an unpaired run is
#     unchanged, including the fields it returns;
#   - a paired run pairs by the subject column, whatever the sample order, and
#     reports a within-subject log2 fold change from normalized intensities;
#   - paired limma needs log2 data, t_test_equal has no paired form, and a
#     missing column or subject ID stops instead of running unpaired;
#   - PERMANOVA is not run for a paired study, with the reason recorded.

# A `pre` with the fields run_lipidomics_de() reads: n subjects measured in A
# and in B, a strong subject effect, the first 4 of 10 lipids doubled in B, and
# the columns shuffled so position says nothing about the pairing.
paired_lipid_pre <- function(transform = "log2", n_subjects = 6, seed = 11) {
  n_feat <- 10
  withr::with_seed(seed, {
    subject <- rep(paste0("S", seq_len(n_subjects)), 2)
    group   <- rep(c("A", "B"), each = n_subjects)
    subject_effect <- matrix(stats::rnorm(n_feat * n_subjects, sd = 1.5), nrow = n_feat)
    lg <- 12 + subject_effect[, rep(seq_len(n_subjects), 2), drop = FALSE] +
      outer(c(rep(1, 4), rep(0, n_feat - 4)), as.numeric(group == "B")) +
      matrix(stats::rnorm(n_feat * length(subject), sd = 0.15), nrow = n_feat)
    shuffled <- sample(length(subject))
  })
  lg <- lg[, shuffled, drop = FALSE]
  dimnames(lg) <- list(paste0("L", seq_len(n_feat)), paste0("x", seq_along(shuffled)))
  lin <- 2^lg
  tested <- switch(transform, log2 = lg, log10 = log10(lin), none = lin)
  list(expr_work = tested, expr_log = tested, expr_norm_lin = lin,
       meta = data.frame(sample_id = colnames(lg), condition = group[shuffled],
                         subject = subject[shuffled], stringsAsFactors = FALSE),
       info = list(normalization = list(transform = transform)))
}

paired_lipid_config <- function(method = "limma", transform = "log2", ...) {
  de <- utils::modifyList(
    list(method = method, condition_column = "condition", contrasts = list("B - A"),
         p_cutoff = 0.05, linear_fc_cutoff = 1.5, paired = TRUE, pairing_col = "subject"),
    list(...))
  list(modes = list(lipidomics = list(
    effects = list(samples = "sample_id", color = "condition"),
    normalization = list(transform = transform),
    de = de)))
}

# Values of one lipid in one group, ordered by subject: the hand-made pairing.
lipid_by_subject <- function(mat, meta, group, row) {
  cols <- which(meta$condition == group)
  mat[row, cols[order(meta$subject[cols])]]
}

test_that("an unpaired run is unchanged by the pairing keys being absent or off", {
  pre <- paired_lipid_pre()
  for (method in c("t_test", "t_test_equal", "wilcoxon")) {
    absent <- paired_lipid_config(method)
    absent$modes$lipidomics$de[c("paired", "pairing_col")] <- NULL
    off <- paired_lipid_config(method, paired = FALSE)
    res_absent <- suppressMessages(run_lipidomics_de(pre, absent))
    res_off    <- suppressMessages(run_lipidomics_de(pre, off))
    expect_identical(res_off, res_absent, info = method)
    # contrasts and de_input record what was tested (WP2d, lipidomics bundle);
    # an unpaired run still has no pairing fields.
    expect_identical(names(res_absent),
                     c("summary_df", "method", "de_tables", "de_model", "fold_change_from",
                       "contrasts", "de_input"),
                     info = method)
    expect_identical(res_absent$fold_change_from, "expr_norm_lin", info = method)
  }
  # It is the unpaired test.
  welch <- suppressMessages(run_lipidomics_de(pre, paired_lipid_config("t_test", paired = FALSE)))
  ref <- stats::t.test(pre$expr_log[1, pre$meta$condition == "B"],
                       pre$expr_log[1, pre$meta$condition == "A"])
  expect_equal(welch$de_tables$B_vs_A$P.Value[1], ref$p.value)
})

test_that("the paired t-test and signed-rank test pair by the subject column", {
  pre <- paired_lipid_pre()
  refs <- list(
    t_test   = function(b, a) stats::t.test(b, a, paired = TRUE),
    wilcoxon = function(b, a) stats::wilcox.test(b, a, paired = TRUE, exact = FALSE))
  for (method in names(refs)) {
    de  <- suppressMessages(run_lipidomics_de(pre, paired_lipid_config(method)))
    tbl <- de$de_tables$B_vs_A
    expect_true(de$paired, info = method)
    expect_identical(de$method, method)
    expect_identical(de$fold_change_from, "paired_expr_norm_lin", info = method)
    expect_identical(de$pairing$column, "subject")
    expect_identical(de$pairing$per_contrast,
                     data.frame(contrast = "B_vs_A", subjects_in_both = 6L,
                                features_tested = 10L, stringsAsFactors = FALSE),
                     info = method)
    for (row in seq_len(nrow(pre$expr_log))) {
      b <- lipid_by_subject(pre$expr_log, pre$meta, "B", row)
      a <- lipid_by_subject(pre$expr_log, pre$meta, "A", row)
      ref <- refs[[method]](b, a)
      expect_equal(tbl$P.Value[row], ref$p.value, info = paste(method, row))
      expect_equal(tbl$statistic[row], unname(ref$statistic), info = paste(method, row))
      # Within-subject log2 ratio of the normalized intensities.
      lin_b <- lipid_by_subject(pre$expr_norm_lin, pre$meta, "B", row)
      lin_a <- lipid_by_subject(pre$expr_norm_lin, pre$meta, "A", row)
      expect_equal(tbl$logFC[row], mean(log2(lin_b / lin_a)), info = paste(method, row))
    }
    expect_equal(tbl$adj.P.Val, stats::p.adjust(tbl$P.Value, method = "BH"), info = method)

    # Metadata is matched to the matrix columns by sample ID, not by position:
    # the same metadata in another row order gives the same result.
    reversed_meta <- pre
    reversed_meta$meta <- pre$meta[rev(seq_len(nrow(pre$meta))), ]
    de_reversed <- suppressMessages(run_lipidomics_de(reversed_meta, paired_lipid_config(method)))
    expect_equal(de_reversed, de,
                 info = paste("metadata-to-matrix alignment by sample ID:", method))
  }

  # The paired t-test finds the doubled lipids through the subject effect,
  # which the unpaired test on the same data does not see past.
  paired   <- suppressMessages(run_lipidomics_de(pre, paired_lipid_config("t_test")))
  unpaired <- suppressMessages(run_lipidomics_de(pre, paired_lipid_config("t_test", paired = FALSE)))
  truth <- paired$summary_df$feature_id %in% paste0("L", 1:4)
  expect_true(all(paired$summary_df$pass_any_contrast[truth] == 1))
  expect_true(all(paired$summary_df$pass_any_contrast[!truth] == 0))
  expect_false(isTRUE(all.equal(paired$de_tables$B_vs_A$P.Value,
                                unpaired$de_tables$B_vs_A$P.Value)))
})

test_that("a retained zero leaves the test and the fold change of its lipid together", {
  # na_policy "keep" or "zero" can leave a zero normalized intensity, which a
  # pseudocount makes finite on the tested scale.
  pre <- paired_lipid_pre()
  zero <- which(pre$meta$subject == "S2" & pre$meta$condition == "A")
  pre$expr_norm_lin[1, zero] <- 0
  pre$expr_log <- pre$expr_work <- log2(pre$expr_norm_lin + 1)
  de  <- suppressMessages(run_lipidomics_de(pre, paired_lipid_config("t_test")))
  tbl <- de$de_tables$B_vs_A

  keep <- sort(unique(pre$meta$subject)) != "S2"
  b <- lipid_by_subject(pre$expr_log, pre$meta, "B", 1)[keep]
  a <- lipid_by_subject(pre$expr_log, pre$meta, "A", 1)[keep]
  expect_equal(tbl$P.Value[1], stats::t.test(b, a, paired = TRUE)$p.value)
  lin_b <- lipid_by_subject(pre$expr_norm_lin, pre$meta, "B", 1)[keep]
  lin_a <- lipid_by_subject(pre$expr_norm_lin, pre$meta, "A", 1)[keep]
  expect_equal(tbl$logFC[1], mean(log2(lin_b / lin_a)))
  # The contrast still has six subjects; this lipid was tested on five.
  expect_identical(de$pairing$per_contrast$subjects_in_both, 6L)
})

test_that("a paired fold change is in log2 units whatever the transform", {
  log2_run  <- suppressMessages(run_lipidomics_de(paired_lipid_pre("log2"),
                                                  paired_lipid_config("t_test", "log2")))
  log10_run <- suppressMessages(run_lipidomics_de(paired_lipid_pre("log10"),
                                                  paired_lipid_config("t_test", "log10")))
  expect_equal(log10_run$de_tables$B_vs_A$logFC, log2_run$de_tables$B_vs_A$logFC)
  # A paired t-test is unchanged by a change of log base.
  expect_equal(log10_run$de_tables$B_vs_A$P.Value, log2_run$de_tables$B_vs_A$P.Value)
})

test_that("paired limma is the fixed-subject model and reports its coefficient", {
  skip_if_not_installed("limma")
  pre <- paired_lipid_pre()
  de  <- suppressMessages(run_lipidomics_de(pre, paired_lipid_config("limma")))
  tbl <- de$de_tables$B_vs_A
  expect_true(de$paired)
  expect_identical(de$fold_change_from, "limma_blocked_model")
  expect_identical(de$pairing$per_contrast$subjects_in_both, 6L)
  expect_identical(de$pairing$per_contrast$features_tested, 10L)
  expect_error(assert_de_contract(de, stage = "lipidomics"), NA)

  # Against limma on a design written out by hand.
  design <- stats::model.matrix(~ 0 + factor(pre$meta$condition) + factor(pre$meta$subject))
  colnames(design) <- c("A", "B", paste0("subject", seq_len(ncol(design) - 2)))
  by_hand <- limma::eBayes(limma::contrasts.fit(
    limma::lmFit(pre$expr_log, design), limma::makeContrasts(B - A, levels = design)))
  ref <- limma::topTable(by_hand, coef = 1, number = Inf, sort.by = "none")
  expect_equal(tbl$logFC, ref$logFC)
  expect_equal(tbl$P.Value, ref$P.Value)
  expect_equal(tbl$adj.P.Val, ref$adj.P.Val)

  # With complete pairs the coefficient is the mean within-subject difference,
  # and the ordinary t statistic of the model is the paired t statistic.
  fit <- de$de_model
  for (row in seq_len(nrow(pre$expr_log))) {
    b <- lipid_by_subject(pre$expr_log, pre$meta, "B", row)
    a <- lipid_by_subject(pre$expr_log, pre$meta, "A", row)
    expect_equal(tbl$logFC[row], mean(b - a), info = row)
    expect_equal(unname(fit$coefficients[row, 2] / (fit$stdev.unscaled[row, 2] * fit$sigma[row])),
                 unname(stats::t.test(b, a, paired = TRUE)$statistic), info = row)
  }
  truth <- de$summary_df$feature_id %in% paste0("L", 1:4)
  expect_identical(de$summary_df$pass_any_contrast == 1, truth)
})

test_that("a paired run that cannot be carried out stops and never runs unpaired", {
  pre <- paired_lipid_pre()
  run <- function(config, p = pre) suppressMessages(run_lipidomics_de(p, config))

  expect_error(run(paired_lipid_config("t_test_equal")), "no paired form")
  expect_error(run(paired_lipid_config("t_test", pairing_col = "patient")),
               "not a column of the sample metadata")
  no_col <- paired_lipid_config("t_test")
  no_col$modes$lipidomics$de$pairing_col <- NULL
  expect_error(run(no_col), "pairing_col must name")
  expect_error(run(paired_lipid_config("t_test", paired = "yes")), "must be true or false")

  missing_id <- pre
  missing_id$meta$subject[3] <- NA
  expect_error(run(paired_lipid_config("t_test"), missing_id), "have no subject ID")
  skip_if_not_installed("limma")
  expect_error(run(paired_lipid_config("limma"), missing_id), "have no subject ID")

  # Paired limma needs log2: judged on the transform the preprocessing
  # recorded, whatever the config says.
  expect_error(run(paired_lipid_config("limma", "log2"), paired_lipid_pre("log10")),
               "paired limma needs normalization\\$transform 'log2'")
  expect_error(run(paired_lipid_config("limma", "none"), paired_lipid_pre("none")),
               "paired limma needs")

  # Subjects nested in the groups: no pair, and a rank-deficient model.
  nested <- pre
  nested$meta$subject <- paste0(nested$meta$subject, "_", nested$meta$condition)
  expect_error(run(paired_lipid_config("t_test"), nested), "complete pair")
  expect_error(run(paired_lipid_config("limma"), nested), "rank-deficient")
})

test_that("the pairing rules are checked when the config is validated", {
  cfg <- paired_lipid_config("limma")$modes$lipidomics
  expect_null(lipid_de_pairing(list(de = list(method = "limma")), "none"))
  expect_null(lipid_de_pairing(list(de = list(paired = FALSE, pairing_col = "subject")), "log2"))
  expect_identical(lipid_de_pairing(cfg, "log2"), list(column = "subject", method = "limma"))
  expect_true(lipid_de_is_paired(cfg))
  expect_false(lipid_de_is_paired(list()))

  full <- c(cfg, list(input = list(format = "translated_csv"), files = list(data = "x.csv")))
  expect_error(validate_lipidomics_config(full), NA)
  full$normalization$transform <- "glog10"
  expect_error(validate_lipidomics_config(full), "paired limma needs")
  # An absent transform is "none", as preprocessing reads it.
  full$normalization <- NULL
  expect_error(validate_lipidomics_config(full), "paired limma needs")
  full$de$method <- "t_test_equal"
  expect_error(validate_lipidomics_config(full), "no paired form")
  full$de$method <- "wilcoxon"
  expect_error(validate_lipidomics_config(full), NA)
})

test_that("a pairing_model lipidomics does not support stops instead of being ignored", {
  dupcor <- paired_lipid_config("limma", pairing_model = "duplicate_correlation")
  expect_error(suppressMessages(run_lipidomics_de(paired_lipid_pre(), dupcor)),
               "pairing_model 'duplicate_correlation' is not supported")
  unpaired <- paired_lipid_config("limma", paired = FALSE,
                                  pairing_model = "duplicate_correlation")
  expect_error(lipid_de_pairing(unpaired$modes$lipidomics, "log2"), "is not supported")

  # The model lipidomics fits may be named; the result is the default's.
  skip_if_not_installed("limma")
  named <- paired_lipid_config("limma", pairing_model = "fixed_effect")
  expect_equal(suppressMessages(run_lipidomics_de(paired_lipid_pre(), named)),
               suppressMessages(run_lipidomics_de(paired_lipid_pre(), paired_lipid_config("limma"))))
})

test_that("the report names the test that ran", {
  expect_identical(lipid_de_test_name("t_test"), "Welch's t-test")
  expect_identical(lipid_de_test_name("wilcoxon"), "the Wilcoxon rank-sum test")
  expect_identical(lipid_de_test_name("t_test", paired = TRUE), "the paired t-test")
  expect_identical(lipid_de_test_name("wilcoxon", paired = TRUE), "the Wilcoxon signed-rank test")
  expect_match(lipid_de_test_name("limma", paired = TRUE), "subject as a fixed effect")

  thr <- lipid_de_thresholds(list())
  paired_box <- lipid_report_explanation(
    "de_overview", list(de_method = "wilcoxon", de_paired = TRUE, thresholds = thr))
  expect_match(paired_box, "signed-rank", fixed = TRUE)
  expect_false(grepl("rank-sum", paired_box, fixed = TRUE))
  unpaired_box <- lipid_report_explanation(
    "de_overview", list(de_method = "wilcoxon", thresholds = thr))
  expect_match(unpaired_box, "rank-sum", fixed = TRUE)

  expect_match(lipid_permanova_paired_note("subject"), "paired design", fixed = TRUE)
})
