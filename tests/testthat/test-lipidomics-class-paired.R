# tests/testthat/test-lipidomics-class-paired.R
#
# Paired statistics of the lipid class analysis
# (R/domain/lipidomics/05c_lipid_class_paired.R). See ADR 0011.
# All data is synthetic and seeded.
#
# References are computed independently of the pipeline: stats::t.test() and
# stats::wilcox.test() on vectors paired by hand, and limma on a design written
# out here.
#
# What these protect:
#   - an unpaired class analysis is unchanged, and has no pairing element;
#   - a paired study tests the same totals, on log2(total + 1), with the paired
#     engine of de$method, pairing by the subject column whatever the order;
#   - the reported effect is on the tested scale, log2(total + 1), for every
#     paired method, and a zero total is a value like any other;
#   - a paired class analysis refuses intensities with missing values, whose
#     totals would not be comparable within a subject;
#   - the pairing comes from de$paired / de$pairing_col, with the same refusals.

# Category totals (linear scale) of n subjects measured in A and in B, with a
# strong subject effect and the first two of five categories doubled in B.
paired_class_totals <- function(n_subjects = 6, seed = 21) {
  n_cat <- 5
  withr::with_seed(seed, {
    subject <- rep(paste0("S", seq_len(n_subjects)), 2)
    group   <- rep(c("A", "B"), each = n_subjects)
    lg <- 14 + matrix(stats::rnorm(n_cat * n_subjects, sd = 1.5), nrow = n_cat)[
                 , rep(seq_len(n_subjects), 2), drop = FALSE] +
      outer(c(1, 1, 0, 0, 0), as.numeric(group == "B")) +
      matrix(stats::rnorm(n_cat * length(subject), sd = 0.15), nrow = n_cat)
    shuffled <- sample(length(subject))
  })
  totals <- 2^lg[, shuffled, drop = FALSE]
  dimnames(totals) <- list(paste0("Class", seq_len(n_cat)), paste0("x", seq_along(shuffled)))
  list(totals = totals, condition = group[shuffled], subject = subject[shuffled])
}

class_contrast_ba <- function() {
  data.frame(label = "B_vs_A", expression = "B - A", num = "B", den = "A",
             stringsAsFactors = FALSE)
}

# One category's values in one group, ordered by subject.
class_by_subject <- function(mat, fx, group, row) {
  cols <- which(fx$condition == group)
  mat[row, cols[order(fx$subject[cols])]]
}

test_that("an unpaired class statistic is unchanged by the new argument", {
  skip_if_not_installed("limma")
  fx <- paired_class_totals()
  expect_identical(category_contrast_stats(fx$totals, fx$condition, class_contrast_ba()),
                   category_contrast_stats(fx$totals, fx$condition, class_contrast_ba(),
                                           pairing = NULL))
})

test_that("paired class tests pair by subject and report the effect they test", {
  fx <- paired_class_totals()
  y  <- log2(fx$totals + 1)
  refs <- list(
    t_test   = function(b, a) stats::t.test(b, a, paired = TRUE),
    wilcoxon = function(b, a) stats::wilcox.test(b, a, paired = TRUE, exact = FALSE))
  for (method in names(refs)) {
    res <- category_contrast_stats(fx$totals, fx$condition, class_contrast_ba(),
                                   pairing = list(method = method, block = fx$subject))
    expect_identical(colnames(res), c("category", "contrast", "expression", "num", "den",
                                      "log2FC", "p_value", "fdr"), info = method)
    expect_identical(res$category, rownames(fx$totals), info = method)
    for (row in seq_len(nrow(y))) {
      ref <- refs[[method]](class_by_subject(y, fx, "B", row), class_by_subject(y, fx, "A", row))
      expect_equal(res$p_value[row], ref$p.value, info = paste(method, row))
      # The mean within-subject difference on the tested scale.
      expect_equal(res$log2FC[row],
                   mean(class_by_subject(y, fx, "B", row) - class_by_subject(y, fx, "A", row)),
                   info = paste(method, row))
    }
    expect_equal(res$fdr, stats::p.adjust(res$p_value, method = "BH"), info = method)
  }
})

test_that("paired limma on class totals is the fixed-subject model", {
  skip_if_not_installed("limma")
  fx <- paired_class_totals()
  y  <- log2(fx$totals + 1)
  res <- category_contrast_stats(fx$totals, fx$condition, class_contrast_ba(),
                                 pairing = list(method = "limma", block = fx$subject))

  design <- stats::model.matrix(~ 0 + factor(fx$condition) + factor(fx$subject))
  colnames(design) <- c("A", "B", paste0("subject", seq_len(ncol(design) - 2)))
  by_hand <- limma::eBayes(limma::contrasts.fit(
    limma::lmFit(y, design), limma::makeContrasts(B - A, levels = design)))
  ref <- limma::topTable(by_hand, coef = 1, number = Inf, sort.by = "none")
  expect_equal(res$log2FC, ref$logFC)
  expect_equal(res$p_value, ref$P.Value)
  expect_equal(res$fdr, stats::p.adjust(ref$P.Value, method = "BH"))
  # With complete pairs the coefficient is the mean within-subject difference.
  expect_equal(res$log2FC[1],
               mean(class_by_subject(y, fx, "B", 1) - class_by_subject(y, fx, "A", 1)))

  # It is not the unpaired fit: the subject effect is out of the error.
  unpaired <- category_contrast_stats(fx$totals, fx$condition, class_contrast_ba())
  expect_false(isTRUE(all.equal(res$p_value, unpaired$p_value)))
  expect_true(all(res$fdr[1:2] < 0.05))
})

test_that("a subject measured in one group only informs no paired class statistic", {
  fx <- paired_class_totals()
  drop    <- which(fx$subject == "S3" & fx$condition == "B")
  without <- fx$subject != "S3"
  methods <- c("t_test", if (requireNamespace("limma", quietly = TRUE)) "limma")
  for (method in methods) {
    incomplete <- category_contrast_stats(
      fx$totals[, -drop], fx$condition[-drop], class_contrast_ba(),
      pairing = list(method = method, block = fx$subject[-drop]))
    complete <- category_contrast_stats(
      fx$totals[, without], fx$condition[without], class_contrast_ba(),
      pairing = list(method = method, block = fx$subject[without]))
    expect_equal(incomplete$log2FC, complete$log2FC, info = method)
    expect_equal(incomplete$p_value, complete$p_value, info = method)
  }
})

test_that("the paired effect is on the pseudocount scale, where it can differ from a ratio of totals", {
  # Totals small against the pseudocount of 1. Subject S1 goes from 0.1 to 0.8
  # (an eightfold increase, but 1.1 to 1.8 after the pseudocount); S2 and S3
  # halve from 8 to 4. The mean log2 ratio of the totals is positive, the mean
  # difference in log2(total + 1), which is what the test is about, negative.
  totals <- matrix(c(0.1, 8, 8, 0.8, 4, 4,
                     50, 60, 70, 55, 62, 75), nrow = 2, byrow = TRUE,
                   dimnames = list(c("low", "high"), paste0("x", 1:6)))
  condition <- rep(c("A", "B"), each = 3)
  subject   <- rep(c("S1", "S2", "S3"), 2)
  ratio_of_totals <- mean(log2(totals["low", 4:6] / totals["low", 1:3]))
  on_tested_scale <- mean(log2(totals["low", 4:6] + 1) - log2(totals["low", 1:3] + 1))
  expect_gt(ratio_of_totals, 0)
  expect_lt(on_tested_scale, 0)

  methods <- c("t_test", "wilcoxon", if (requireNamespace("limma", quietly = TRUE)) "limma")
  for (method in methods) {
    res <- category_contrast_stats(totals, condition, class_contrast_ba(),
                                   pairing = list(method = method, block = subject))
    expect_equal(res$log2FC[res$category == "low"], on_tested_scale, info = method)
  }
  # The sign of the effect agrees with the statistic of the test.
  t_ref <- stats::t.test(log2(totals["low", 4:6] + 1), log2(totals["low", 1:3] + 1), paired = TRUE)
  expect_lt(unname(t_ref$statistic), 0)
  res <- category_contrast_stats(totals, condition, class_contrast_ba(),
                                 pairing = list(method = "t_test", block = subject))
  expect_equal(res$p_value[res$category == "low"], t_ref$p.value)
})

test_that("a zero total is a value on the tested scale, not a missing pair", {
  fx <- paired_class_totals()
  zero <- which(fx$subject == "S2" & fx$condition == "A")
  fx$totals[1, zero] <- 0
  y <- log2(fx$totals + 1)
  expect_identical(unname(y[1, zero]), 0)
  methods <- c("t_test", if (requireNamespace("limma", quietly = TRUE)) "limma")
  for (method in methods) {
    res <- category_contrast_stats(fx$totals, fx$condition, class_contrast_ba(),
                                   pairing = list(method = method, block = fx$subject))
    # All six pairs, the zero included.
    expect_equal(res$log2FC[1],
                 mean(class_by_subject(y, fx, "B", 1) - class_by_subject(y, fx, "A", 1)),
                 info = method)
    expect_false(anyNA(res$p_value), info = method)
  }
  res <- category_contrast_stats(fx$totals, fx$condition, class_contrast_ba(),
                                 pairing = list(method = "t_test", block = fx$subject))
  expect_equal(res$p_value[1],
               stats::t.test(class_by_subject(y, fx, "B", 1), class_by_subject(y, fx, "A", 1),
                             paired = TRUE)$p.value)
})

test_that("a paired class analysis refuses intensities with missing values", {
  fx <- paired_class_totals()
  # Two lipids per class, each half of the class total.
  lipids <- rbind(fx$totals / 2, fx$totals / 2)
  rownames(lipids) <- paste0("L", seq_len(nrow(lipids)))
  meta <- data.frame(sample_id = colnames(lipids), condition = fx$condition,
                     subject = fx$subject, stringsAsFactors = FALSE)
  config <- function(paired) list(modes = list(lipidomics = list(
    effects = list(samples = "sample_id"),
    de = list(method = "t_test", condition_column = "condition", contrasts = list("B - A"),
              paired = paired, pairing_col = "subject"))))
  pre <- function(mat) list(expr_norm_lin = mat, meta = meta,
                            info = list(normalization = list(transform = "log2")))

  # Complete intensities: the paired context is built, zeros included.
  with_zero <- lipids
  with_zero["L1", 1] <- 0
  expect_false(is.null(lipid_class_context(pre(with_zero), config(TRUE))$pairing))

  # One lipid missing in one sample: its class total there would be a sum
  # over fewer lipids than the same subject's total in the other group.
  holed <- lipids
  holed["L2", which(fx$subject == "S4" & fx$condition == "B")] <- NA
  expect_error(lipid_class_context(pre(holed), config(TRUE)),
               "needs normalized intensities without missing values")
  # A class missing altogether in a sample would have become a total of zero.
  gone <- lipids
  gone[c("L1", "L6"), which(fx$subject == "S2" & fx$condition == "A")] <- NA
  expect_error(lipid_class_context(pre(gone), config(TRUE)), "na_policy")

  # An unpaired class analysis aggregates as before.
  ctx <- lipid_class_context(pre(gone), config(FALSE))
  expect_false("pairing" %in% names(ctx))
  membership <- data.frame(feature_id = rownames(lipids),
                           category = rep(rownames(fx$totals), 2), stringsAsFactors = FALSE)
  totals <- category_totals(ctx$mat, membership)
  expect_identical(unname(totals["Class1", which(fx$subject == "S2" & fx$condition == "A")]), 0)
  expect_equal(category_totals(holed, membership)["Class2", which(fx$subject == "S4" & fx$condition == "B")],
               unname(fx$totals["Class2", which(fx$subject == "S4" & fx$condition == "B")] / 2))
})

test_that("the class context takes its pairing from de$paired and de$pairing_col", {
  fx <- paired_class_totals()
  # Metadata in another order than the matrix columns.
  meta <- data.frame(sample_id = colnames(fx$totals), condition = fx$condition,
                     subject = fx$subject, stringsAsFactors = FALSE)[rev(seq_along(fx$subject)), ]
  pre <- list(expr_norm_lin = fx$totals, meta = meta,
              info = list(normalization = list(transform = "log2")))
  config <- function(...) list(modes = list(lipidomics = list(
    effects = list(samples = "sample_id"),
    de = utils::modifyList(list(condition_column = "condition", contrasts = list("B - A")),
                           list(...)))))

  unpaired <- lipid_class_context(pre, config())
  expect_false("pairing" %in% names(unpaired))
  expect_false("pairing" %in% names(lipid_class_context(
    pre, config(paired = FALSE, pairing_col = "subject"))))

  ctx <- lipid_class_context(pre, config(method = "wilcoxon", paired = TRUE,
                                         pairing_col = "subject"))
  expect_identical(ctx$pairing, list(column = "subject", method = "wilcoxon",
                                     block = fx$subject))
  # The default method is the one differential analysis defaults to.
  expect_identical(lipid_class_context(pre, config(paired = TRUE, pairing_col = "subject"))$pairing$method,
                   "limma")

  expect_error(lipid_class_context(pre, config(paired = TRUE, pairing_col = "patient")),
               "not a column of the sample metadata")
  expect_error(lipid_class_context(pre, config(method = "t_test_equal", paired = TRUE,
                                               pairing_col = "subject")),
               "no paired form")
  expect_error(lipid_class_context(pre, config(paired = TRUE)), "pairing_col must name")

  # The analyses built on the context use it.
  ab <- class_abundance_analysis(
    ctx, data.frame(feature_id = rownames(fx$totals), lipid_class = rownames(fx$totals),
                    stringsAsFactors = FALSE))
  direct <- category_contrast_stats(ab$totals, ctx$condition, ctx$contrasts, ctx$pairing)
  expect_identical(ab$stats, direct)
  ref <- stats::wilcox.test(class_by_subject(log2(fx$totals + 1), fx, "B", 1),
                            class_by_subject(log2(fx$totals + 1), fx, "A", 1),
                            paired = TRUE, exact = FALSE)
  expect_equal(ab$stats$p_value[ab$stats$category == "Class1"], ref$p.value)
})

test_that("the report phrase names the class test that ran", {
  expect_identical(lipid_class_test_phrase(NULL), "limma (moderated t-test) on log2(total + 1)")
  expect_match(lipid_class_test_phrase(list(method = "limma")), "subject as a fixed effect")
  expect_match(lipid_class_test_phrase(list(method = "t_test")), "paired t-test")
  expect_match(lipid_class_test_phrase(list(method = "wilcoxon")), "signed-rank")
})
