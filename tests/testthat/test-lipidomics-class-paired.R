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
#   - the fold change and the test of a category use the same pairs: an
#     incomplete subject and a zero total are handled as in differential
#     analysis;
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

test_that("paired class tests pair by subject and report a within-subject fold change", {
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
      expect_equal(res$log2FC[row],
                   mean(log2(class_by_subject(fx$totals, fx, "B", row) /
                             class_by_subject(fx$totals, fx, "A", row))),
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

test_that("a zero total leaves the paired test and the fold change of its category together", {
  fx <- paired_class_totals()
  zero <- which(fx$subject == "S2" & fx$condition == "A")
  fx$totals[1, zero] <- 0
  y <- log2(fx$totals + 1)
  res <- category_contrast_stats(fx$totals, fx$condition, class_contrast_ba(),
                                 pairing = list(method = "t_test", block = fx$subject))
  keep <- sort(unique(fx$subject)) != "S2"
  b <- class_by_subject(y, fx, "B", 1)[keep]
  a <- class_by_subject(y, fx, "A", 1)[keep]
  expect_equal(res$p_value[1], stats::t.test(b, a, paired = TRUE)$p.value)
  expect_equal(res$log2FC[1],
               mean(log2(class_by_subject(fx$totals, fx, "B", 1)[keep] /
                         class_by_subject(fx$totals, fx, "A", 1)[keep])))
  # The other categories keep all six pairs.
  expect_equal(res$p_value[2],
               stats::t.test(class_by_subject(y, fx, "B", 2), class_by_subject(y, fx, "A", 2),
                             paired = TRUE)$p.value)

  # Fewer than two pairs left: not tested, and not counted in the adjustment.
  fx$totals[3, fx$condition == "A" & fx$subject != "S1"] <- 0
  sparse <- category_contrast_stats(fx$totals, fx$condition, class_contrast_ba(),
                                    pairing = list(method = "t_test", block = fx$subject))
  expect_true(is.na(sparse$p_value[3]))
  expect_true(is.na(sparse$fdr[3]))
  expect_equal(sparse$fdr[-3], stats::p.adjust(sparse$p_value[-3], method = "BH"))

  # limma tests log2(total + 1), where a zero total is the value 0, as in an
  # unpaired run: the fold change is still the coefficient of what was tested.
  skip_if_not_installed("limma")
  fx2 <- paired_class_totals()
  fx2$totals[1, zero] <- 0
  y2 <- log2(fx2$totals + 1)
  lim <- category_contrast_stats(fx2$totals, fx2$condition, class_contrast_ba(),
                                 pairing = list(method = "limma", block = fx2$subject))
  expect_equal(lim$log2FC[1],
               mean(class_by_subject(y2, fx2, "B", 1) - class_by_subject(y2, fx2, "A", 1)))
})

test_that("totals are summed before the paired test, missing lipids included as before", {
  fx <- paired_class_totals()
  # Two lipids per class, each half of the class total; one lipid missing in
  # one sample, and a whole class missing in another.
  lipids <- rbind(fx$totals / 2, fx$totals / 2)
  rownames(lipids) <- paste0("L", seq_len(nrow(lipids)))
  membership <- data.frame(feature_id = rownames(lipids),
                           category = rep(rownames(fx$totals), 2), stringsAsFactors = FALSE)
  one <- which(fx$subject == "S4" & fx$condition == "B")
  all_missing <- which(fx$subject == "S2" & fx$condition == "A")
  lipids["L2", one] <- NA
  lipids[c("L1", "L6"), all_missing] <- NA

  totals <- category_totals(lipids, membership)
  expect_equal(totals["Class2", one], unname(fx$totals["Class2", one] / 2))
  expect_identical(unname(totals["Class1", all_missing]), 0)

  res <- category_contrast_stats(totals, fx$condition, class_contrast_ba(),
                                 pairing = list(method = "t_test", block = fx$subject))
  # Class1 has no total for S2 in A: that pair is not tested.
  y <- log2(totals + 1)
  keep <- sort(unique(fx$subject)) != "S2"
  ref <- stats::t.test(class_by_subject(y, fx, "B", 1)[keep],
                       class_by_subject(y, fx, "A", 1)[keep], paired = TRUE)
  expect_equal(res$p_value[1], ref$p.value)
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
