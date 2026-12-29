# tests/testthat/test-de-paired-engines.R
#
# Paired tests and blocked limma for the shared DE engines
# (R/domain/metabolomics/03c_differential_paired.R, 03b_differential_blocked.R)
# and the shared pairing rules and dispatch (03d_de_pairing.R).
# All data is synthetic and seeded.
#
# The reference for every number is computed independently of the engine:
# stats::t.test(paired = TRUE) and stats::wilcox.test(paired = TRUE) on vectors
# paired by hand, the mean of within-pair differences, and limma fitted on a
# design written out here.
#
# What these protect:
#   - the unpaired engines of 03_differential.R are not involved: pairing is
#     a separate set of functions;
#   - a paired test pairs by subject ID, whatever the order of the samples;
#   - incomplete pairs, missing values, repeated samples, missing IDs and
#     designs that cannot estimate a contrast are handled explicitly, never by
#     silently dropping data or falling back to an unpaired test;
#   - blocked limma is the fixed-subject model, with one variance estimate for
#     every contrast of a run.

# Paired data: n subjects measured in every group, on a log2 scale, with a
# subject effect large enough that pairing matters. Columns are then shuffled,
# so position says nothing about who is paired with whom.
paired_fixture <- function(n_subjects = 6, groups = c("A", "B"), n_features = 8, seed = 1) {
  withr::with_seed(seed, {
    subject <- rep(paste0("S", seq_len(n_subjects)), times = length(groups))
    group   <- rep(groups, each = n_subjects)
    subject_effect <- matrix(stats::rnorm(n_features * n_subjects, sd = 2), nrow = n_features)
    group_effect   <- matrix(stats::rnorm(n_features * length(groups)), nrow = n_features)
    mat <- 10 + subject_effect[, match(subject, unique(subject)), drop = FALSE] +
      group_effect[, match(group, groups), drop = FALSE] +
      matrix(stats::rnorm(n_features * length(subject), sd = 0.3), nrow = n_features)
    shuffled <- sample(length(subject))
  })
  mat <- mat[, shuffled, drop = FALSE]
  dimnames(mat) <- list(paste0("f", seq_len(n_features)), paste0("x", seq_along(shuffled)))
  list(mat = mat, condition = factor(group[shuffled], levels = groups),
       block = subject[shuffled])
}

# Values of one group, ordered by subject: the hand-made pairing.
by_subject <- function(fx, group, row) {
  cols <- which(fx$condition == group)
  fx$mat[row, cols[order(fx$block[cols])]]
}

test_that("the paired t-test pairs by subject, whatever the column order", {
  fx <- paired_fixture()
  res <- de_paired_t_test(fx$mat, fx$condition, "B - A", block = fx$block)
  for (row in seq_len(nrow(fx$mat))) {
    b <- by_subject(fx, "B", row)
    a <- by_subject(fx, "A", row)
    ref <- stats::t.test(b, a, paired = TRUE)
    expect_equal(res$P.Value[row], ref$p.value, info = row)
    expect_equal(res$statistic[row], unname(ref$statistic), info = row)
    # Fold change on the tested scale: the mean within-pair difference.
    expect_equal(res$logFC[row], mean(b - a), info = row)
  }
  expect_equal(res$adj.P.Val, stats::p.adjust(res$P.Value, method = "BH"))
  expect_identical(attr(res, "pairing"), list(n_pairs = 6L, n_incomplete = 0L))

  # It is not the unpaired test: with a strong subject effect the two differ.
  unpaired <- de_t_test(fx$mat, fx$condition, "B - A")
  expect_false(isTRUE(all.equal(res$P.Value, unpaired$P.Value)))

  # The same samples in another order give the same table.
  again <- rev(seq_len(ncol(fx$mat)))
  reordered <- de_paired_t_test(fx$mat[, again], fx$condition[again], "B - A",
                                block = fx$block[again])
  expect_equal(reordered, res, ignore_attr = FALSE)
})

test_that("the paired Wilcoxon test is the signed-rank test on the pairs", {
  fx <- paired_fixture()
  res <- de_paired_wilcoxon(fx$mat, fx$condition, "B - A", block = fx$block)
  for (row in seq_len(nrow(fx$mat))) {
    ref <- stats::wilcox.test(by_subject(fx, "B", row), by_subject(fx, "A", row),
                              paired = TRUE, exact = FALSE)
    expect_equal(res$P.Value[row], ref$p.value, info = row)
    expect_equal(res$statistic[row], unname(ref$statistic), info = row)
  }
})

test_that("a paired fold change is the within-subject log2 ratio of the tested pairs", {
  fx <- paired_fixture()
  linear <- 2^fx$mat
  res <- de_paired_t_test(fx$mat, fx$condition, "B - A", block = fx$block, mat_for_fc = linear)
  # On log2 data the within-subject log2 ratio is the mean within-pair
  # difference: the fold change is the effect the test is about.
  plain <- de_paired_t_test(fx$mat, fx$condition, "B - A", block = fx$block)
  expect_equal(res$logFC, plain$logFC)
  expect_equal(res$P.Value, plain$P.Value)
  # It is not the ratio of the group means, which is what the unpaired
  # analysis reports.
  ratio_of_means <- log2(rowMeans(linear[, fx$condition == "B"]) /
                         rowMeans(linear[, fx$condition == "A"]))
  expect_false(isTRUE(all.equal(res$logFC, unname(ratio_of_means))))

  # Element i of both vectors is one subject. A pair with a missing or
  # non-positive value has no log ratio and is left out.
  expect_equal(paired_log2_fc(c(4, 8), c(2, 2)), 1.5)
  expect_equal(paired_log2_fc(c(4, 8), c(2, 0)), 1)
  expect_equal(paired_log2_fc(c(4, NA), c(2, 2)), 1)
  expect_true(is.na(paired_log2_fc(c(4, NA), c(0, 2))))
})

test_that("a subject seen in one group only is left out, and counted", {
  fx <- paired_fixture()
  # Remove one subject's B sample: that subject has no pair any more.
  drop <- which(fx$block == "S3" & fx$condition == "B")
  incomplete <- de_paired_t_test(fx$mat[, -drop], fx$condition[-drop], "B - A",
                                 block = fx$block[-drop])
  # The same as an analysis that never had that subject.
  without <- fx$block != "S3"
  complete <- de_paired_t_test(fx$mat[, without], fx$condition[without], "B - A",
                               block = fx$block[without])
  expect_equal(incomplete$P.Value, complete$P.Value)
  expect_equal(incomplete$logFC, complete$logFC)
  expect_identical(attr(incomplete, "pairing"), list(n_pairs = 5L, n_incomplete = 1L))
})

test_that("a missing value removes its pair from that feature's test and fold change", {
  fx <- paired_fixture()
  hole <- which(fx$block == "S2" & fx$condition == "A")
  fx$mat[1, hole] <- NA
  res <- de_paired_t_test(fx$mat, fx$condition, "B - A", block = fx$block,
                          mat_for_fc = 2^fx$mat)

  keep <- sort(unique(fx$block)) != "S2"
  b <- by_subject(fx, "B", 1)[keep]
  a <- by_subject(fx, "A", 1)[keep]
  ref <- stats::t.test(b, a, paired = TRUE)
  expect_equal(res$P.Value[1], ref$p.value)
  # The fold change uses the five pairs that were tested, not the lone
  # remaining sample of the sixth subject.
  expect_equal(res$logFC[1], mean(b - a))
  # Other features still use all six pairs.
  expect_equal(res$P.Value[2],
               stats::t.test(by_subject(fx, "B", 2), by_subject(fx, "A", 2), paired = TRUE)$p.value)

  # Fewer than two complete pairs: the feature is not tested.
  sparse <- fx$mat
  sparse[3, fx$condition == "A" & fx$block != "S1"] <- NA
  one_pair <- de_paired_t_test(sparse, fx$condition, "B - A", block = fx$block)
  expect_true(is.na(one_pair$P.Value[3]))
  expect_true(is.na(one_pair$statistic[3]))
  expect_false(anyNA(one_pair$P.Value[-3]))
  # It is not counted in the multiple-testing adjustment either.
  expect_true(is.na(one_pair$adj.P.Val[3]))
  expect_equal(one_pair$adj.P.Val[-3], stats::p.adjust(one_pair$P.Value[-3], method = "BH"))
})

test_that("a pair without a log ratio leaves the test as well as the fold change", {
  fx <- paired_fixture()
  # A zero on the linear scale that a pseudocount makes finite on the tested
  # scale: the pair has no log ratio, so it must not be tested either.
  linear <- 2^fx$mat
  hole <- which(fx$block == "S2" & fx$condition == "A")
  linear[1, hole] <- 0
  tested <- log2(linear + 1)
  expect_true(is.finite(tested[1, hole]))
  res <- de_paired_t_test(tested, fx$condition, "B - A", block = fx$block, mat_for_fc = linear)

  keep <- sort(unique(fx$block)) != "S2"
  by_subj <- function(m, group) {
    cols <- which(fx$condition == group)
    m[1, cols[order(fx$block[cols])]][keep]
  }
  ref <- stats::t.test(by_subj(tested, "B"), by_subj(tested, "A"), paired = TRUE)
  expect_equal(res$P.Value[1], ref$p.value)
  expect_equal(res$statistic[1], unname(ref$statistic))
  expect_equal(res$logFC[1], mean(log2(by_subj(linear, "B") / by_subj(linear, "A"))))
  # Other features keep all six pairs.
  expect_equal(res$P.Value[2],
               stats::t.test(by_subject(list(mat = tested, condition = fx$condition,
                                             block = fx$block), "B", 2),
                             by_subject(list(mat = tested, condition = fx$condition,
                                             block = fx$block), "A", 2),
                             paired = TRUE)$p.value)
})

test_that("subject IDs that make.names() would merge stay apart", {
  fx <- paired_fixture(n_subjects = 4)
  ids <- c(S1 = "S-1", S2 = "S.1", S3 = "S 1", S4 = "S_1")
  expect_identical(length(unique(make.names(ids))), 2L)
  block <- unname(ids[fx$block])
  expect_identical(nlevels(de_block_factor(block, length(block))), 4L)
  expect_equal(de_paired_t_test(fx$mat, fx$condition, "B - A", block = block)$P.Value,
               de_paired_t_test(fx$mat, fx$condition, "B - A", block = fx$block)$P.Value)
})

test_that("an invalid block stops a paired test with the reason", {
  fx <- paired_fixture()
  run <- function(block, mat = fx$mat, condition = fx$condition) {
    de_paired_t_test(mat, condition, "B - A", block = block)
  }
  missing_id <- fx$block; missing_id[2] <- NA
  expect_error(run(missing_id), "have no subject ID")
  empty_id <- fx$block; empty_id[2] <- "  "
  expect_error(run(empty_id), "have no subject ID")
  expect_error(run(fx$block[-1]), "subject ID\\(s\\) for")

  # Two samples of one subject in the same group are not silently reduced to one.
  repeated <- fx$block
  repeated[which(fx$condition == "A")[1:2]] <- "S1"
  expect_error(run(repeated), "more than one sample in a group")

  # Subjects that never span the two groups leave no pair to test.
  nested <- paste0(fx$block, "_", fx$condition)
  expect_error(run(nested), "complete pair")
})

test_that("blocked limma is the fixed-subject model", {
  skip_if_not_installed("limma")
  fx <- paired_fixture()
  res <- fit_blocked_limma_contrasts(fx$mat, fx$condition, fx$block, "B - A", "B_vs_A")
  tbl <- res$de_tables$B_vs_A
  fit <- res$fits$B_vs_A
  expect_identical(tbl$feature_id, rownames(fx$mat))

  # With complete pairs and two groups, the fixed-subject model is the paired
  # t-test: same effect, same ordinary t statistic, n - 1 residual df.
  coef <- 2
  ordinary_t <- fit$coefficients[, coef] / (fit$stdev.unscaled[, coef] * fit$sigma)
  for (row in seq_len(nrow(fx$mat))) {
    b <- by_subject(fx, "B", row)
    a <- by_subject(fx, "A", row)
    expect_equal(tbl$logFC[row], mean(b - a), info = row)
    expect_equal(unname(ordinary_t[row]), unname(stats::t.test(b, a, paired = TRUE)$statistic),
                 info = row)
  }
  expect_true(all(fit$df.residual == 5))
  expect_equal(res$design$df_residual, 5)
  expect_identical(res$design$n_subjects, 6L)
  expect_identical(res$design$subjects_in_both, c(B_vs_A = 6L))

  # Against limma on a design written out by hand.
  design <- stats::model.matrix(~ 0 + fx$condition + factor(fx$block))
  colnames(design) <- c("A", "B", paste0("subject", seq_len(ncol(design) - 2)))
  by_hand <- limma::eBayes(limma::contrasts.fit(
    limma::lmFit(fx$mat, design), limma::makeContrasts(B - A, levels = design)))
  hand_tbl <- limma::topTable(by_hand, coef = 1, number = Inf, sort.by = "none")
  expect_equal(tbl$logFC, hand_tbl$logFC)
  expect_equal(tbl$statistic, hand_tbl$t)
  expect_equal(tbl$P.Value, hand_tbl$P.Value)
  expect_equal(tbl$adj.P.Val, hand_tbl$adj.P.Val)
})

test_that("every contrast of a blocked run shares one variance estimate", {
  skip_if_not_installed("limma")
  fx <- paired_fixture(groups = c("A", "B", "C"), seed = 2)
  contrasts <- c("B - A", "C - A", "C - B")
  labels <- c("B_vs_A", "C_vs_A", "C_vs_B")
  res <- fit_blocked_limma_contrasts(fx$mat, fx$condition, fx$block, contrasts, labels)
  expect_identical(names(res$de_tables), labels)

  # One model in three parametrisations: the same residual and moderated
  # variance, whichever contrast is read.
  expect_equal(res$fits$C_vs_A$sigma, res$fits$B_vs_A$sigma)
  expect_equal(res$fits$C_vs_B$s2.post, res$fits$B_vs_A$s2.post)
  expect_equal(res$fits$C_vs_B$df.total, res$fits$B_vs_A$df.total)

  # Against one joint fit of the hand-written design.
  design <- stats::model.matrix(~ 0 + fx$condition + factor(fx$block))
  colnames(design) <- c("A", "B", "C", paste0("subject", seq_len(ncol(design) - 3)))
  by_hand <- limma::eBayes(limma::contrasts.fit(
    limma::lmFit(fx$mat, design),
    limma::makeContrasts(B - A, C - A, C - B, levels = design)))
  for (i in seq_along(labels)) {
    hand_tbl <- limma::topTable(by_hand, coef = i, number = Inf, sort.by = "none")
    expect_equal(res$de_tables[[i]]$logFC, hand_tbl$logFC, info = labels[i])
    expect_equal(res$de_tables[[i]]$statistic, hand_tbl$t, info = labels[i])
    expect_equal(res$de_tables[[i]]$P.Value, hand_tbl$P.Value, info = labels[i])
  }

  # The order of the samples does not matter.
  again <- rev(seq_len(ncol(fx$mat)))
  reordered <- fit_blocked_limma_contrasts(fx$mat[, again], fx$condition[again],
                                           fx$block[again], contrasts, labels)
  expect_equal(reordered$de_tables, res$de_tables)
})

test_that("blocked limma handles incomplete subjects and missing values exactly", {
  skip_if_not_installed("limma")
  fx <- paired_fixture()

  # A subject with a single sample adds one observation and one parameter: it
  # changes no estimate and no test.
  drop <- which(fx$block == "S3" & fx$condition == "B")
  incomplete <- fit_blocked_limma_contrasts(fx$mat[, -drop], fx$condition[-drop],
                                            fx$block[-drop], "B - A", "B_vs_A")
  without <- fx$block != "S3"
  complete <- fit_blocked_limma_contrasts(fx$mat[, without], fx$condition[without],
                                          fx$block[without], "B - A", "B_vs_A")
  expect_equal(incomplete$de_tables$B_vs_A$logFC, complete$de_tables$B_vs_A$logFC)
  expect_equal(incomplete$de_tables$B_vs_A$statistic, complete$de_tables$B_vs_A$statistic)
  expect_equal(incomplete$de_tables$B_vs_A$P.Value, complete$de_tables$B_vs_A$P.Value)
  expect_identical(incomplete$design$subjects_in_both, c(B_vs_A = 5L))

  # A missing value: for that feature the model is fitted to what was
  # observed, and the contrast is still the paired comparison of the
  # remaining pairs, exactly.
  holed <- fx$mat
  holed[1, which(fx$block == "S2" & fx$condition == "A")] <- NA
  res <- fit_blocked_limma_contrasts(holed, fx$condition, fx$block, "B - A", "B_vs_A")
  fit <- res$fits$B_vs_A
  keep <- sort(unique(fx$block)) != "S2"
  b <- by_subject(list(mat = holed, condition = fx$condition, block = fx$block), "B", 1)[keep]
  a <- by_subject(list(mat = holed, condition = fx$condition, block = fx$block), "A", 1)[keep]
  expect_equal(res$de_tables$B_vs_A$logFC[1], mean(b - a))
  ordinary_t <- fit$coefficients[1, 2] / (fit$stdev.unscaled[1, 2] * fit$sigma[1])
  expect_equal(unname(ordinary_t), unname(stats::t.test(b, a, paired = TRUE)$statistic))
  expect_equal(unname(fit$df.residual[1]), 4)
})

test_that("blocked limma does not test a feature whose observed samples cannot estimate the contrast", {
  skip_if_not_installed("limma")
  # Three subjects, two samples each in A and in B: the design is fine.
  subject   <- rep(rep(c("S1", "S2", "S3"), each = 2), times = 2)
  condition <- factor(rep(c("A", "B"), each = 6))
  withr::with_seed(5, {
    mat <- matrix(stats::rnorm(6 * 12, mean = 10), nrow = 6,
                  dimnames = list(paste0("f", 1:6), paste0("x", 1:12)))
  })
  # Feature 1 is seen only in B for S1 and only in A for S2 and S3. Six
  # values and residual degrees of freedom remain, but no subject is left in
  # both groups: B - A cannot be told from S1 against the others. lmFit()
  # alone would still return an effect and a p-value for it.
  mat[1, !((subject == "S1" & condition == "B") | (subject != "S1" & condition == "A"))] <- NA
  # Feature 2 loses one subject entirely and stays estimable.
  mat[2, subject == "S3"] <- NA
  # Feature 3 keeps a single pair: one A and one B sample of S1. The contrast
  # is estimable, but two values and two parameters leave no residual degree
  # of freedom, so its p-value would come from the other features' variance.
  mat[3, !(seq_along(subject) %in% c(1, 7))] <- NA

  # limma says that some coefficients could not be fitted; that warning is
  # left to reach the user.
  expect_warning(
    res <- fit_blocked_limma_contrasts(mat, condition, subject, "B - A", "B_vs_A"),
    "Partial NA coefficients"
  )
  tbl <- res$de_tables$B_vs_A
  untested <- c(1, 3)
  expect_true(all(is.na(unlist(tbl[untested, c("logFC", "statistic", "P.Value", "adj.P.Val")]))))
  expect_false(anyNA(tbl[-untested, c("logFC", "statistic", "P.Value", "adj.P.Val")]))
  # The untested features are not counted in the multiple-testing adjustment.
  expect_equal(tbl$adj.P.Val[-untested],
               stats::p.adjust(tbl$P.Value[-untested], method = "BH"))
  expect_equal(unname(res$fits$B_vs_A$df.residual[3]), 0)

  # Feature 2 is the fixed-subject model of its two remaining subjects, which
  # lm() fits independently of limma: same effect, same ordinary t statistic.
  seen <- !is.na(mat[2, ])
  ref <- summary(stats::lm(mat[2, seen] ~ condition[seen] + factor(subject[seen])))$coefficients
  fit <- res$fits$B_vs_A
  expect_equal(tbl$logFC[2], unname(ref[2, "Estimate"]))
  expect_equal(unname(fit$coefficients[2, 2] / (fit$stdev.unscaled[2, 2] * fit$sigma[2])),
               unname(ref[2, "t value"]))

  design <- stats::model.matrix(~ condition + factor(subject))
  expect_identical(blocked_coef_estimable(!is.na(mat), design, 2L),
                   c(FALSE, rep(TRUE, 5)))
  # A feature with no value at all is not estimable either.
  expect_identical(blocked_coef_estimable(matrix(FALSE, 1, 12), design, 2L), FALSE)
})

test_that("blocked limma accepts a contrast estimated through a third group", {
  skip_if_not_installed("limma")
  # Subjects 1-4 are measured in A and C, subjects 5-8 in C and B. No subject
  # has both A and B, yet B - A is estimable through C: estimability in the
  # joint model is a weaker requirement than complete pairs.
  withr::with_seed(3, {
    mat <- matrix(stats::rnorm(5 * 16, mean = 10), nrow = 5,
                  dimnames = list(paste0("f", 1:5), paste0("x", 1:16)))
  })
  condition <- factor(rep(c("A", "C", "C", "B"), each = 4), levels = c("A", "B", "C"))
  block <- c(paste0("S", 1:4), paste0("S", 1:4), paste0("S", 5:8), paste0("S", 5:8))
  res <- fit_blocked_limma_contrasts(mat, condition, block, c("B - A", "C - A"),
                                     c("B_vs_A", "C_vs_A"))
  expect_identical(res$design$subjects_in_both, c(B_vs_A = 0L, C_vs_A = 4L))
  expect_false(anyNA(res$de_tables$B_vs_A$P.Value))
  # The paired t-test, which needs complete pairs, refuses the same contrast.
  expect_error(de_paired_t_test(mat, condition, "B - A", block = block), "complete pair")
})

test_that("blocked limma refuses designs that cannot estimate the contrasts", {
  skip_if_not_installed("limma")
  fx <- paired_fixture(groups = c("A", "B", "C"), seed = 4)
  fit <- function(block, contrasts = "B - A", labels = "B_vs_A", condition = fx$condition,
                  mat = fx$mat) {
    fit_blocked_limma_contrasts(mat, condition, block, contrasts, labels)
  }

  # Every subject in one group only: the subject is the group.
  nested <- paste0(fx$block, "_", fx$condition)
  expect_error(fit(nested), "rank-deficient")
  expect_error(fit(nested), "B_vs_A")

  # Group C measured on its own subjects: A and B are paired, C is not.
  separate <- ifelse(fx$condition == "C", paste0("C_", fx$block), fx$block)
  expect_error(fit(separate, c("B - A", "C - A"), c("B_vs_A", "C_vs_A")), "C_vs_A")
  # Refused even when only the estimable contrast is asked for.
  expect_error(fit(separate), "full-rank design is required")

  # One pair and one unpaired sample: as many parameters as samples, so
  # nothing is left to estimate a variance from.
  few <- (fx$block == "S1" & fx$condition %in% c("A", "B")) |
    (fx$block == "S2" & fx$condition == "A")
  expect_error(fit(fx$block[few], condition = droplevels(fx$condition[few]),
                   mat = fx$mat[, few]),
               "no residual degrees of freedom")

  # A pairing column with one value is not a subject.
  expect_error(fit(rep("S1", ncol(fx$mat))), "same subject ID")

  # Bad input.
  missing_id <- fx$block; missing_id[1] <- NA
  expect_error(fit(missing_id), "have no subject ID")
  expect_error(fit(fx$block, "D - A"), "must compare two of the groups present")
  expect_error(fit(fx$block, c("B - A", "C - A"), "only_one"), "one name per contrast")
})


# ---- shared pairing rules and dispatch (03d_de_pairing.R) -------------------

test_that("run_paired_de keys every result by the caller's own contrast names", {
  fx <- paired_fixture(groups = c("A", "B", "C"))
  contrasts <- c("B - A", "C - A")
  labels    <- c("week4_vs_baseline", "week8_vs_baseline")

  for (method in c("t_test", "wilcoxon", "limma")) {
    res <- run_paired_de(fx$mat, fx$condition, fx$block, contrasts, labels, method)
    expect_identical(names(res$de_tables), labels)
    expect_identical(res$per_contrast$contrast, labels)
    expect_identical(res$per_contrast$subjects_in_both, c(6L, 6L))
    expect_identical(res$per_contrast$features_tested,
                     unname(vapply(res$de_tables, function(t) sum(!is.na(t$P.Value)),
                                   integer(1))))
  }

  # The dispatch adds nothing to the engine's numbers.
  res <- run_paired_de(fx$mat, fx$condition, fx$block, contrasts, labels, "t_test")
  expect_equal(res$de_tables$week8_vs_baseline,
               de_paired_t_test(fx$mat, fx$condition, "C - A", fx$block))
  expect_null(res$de_model)
  lim <- run_paired_de(fx$mat, fx$condition, fx$block, contrasts, labels, "limma")
  expect_equal(lim$de_tables,
               fit_blocked_limma_contrasts(fx$mat, fx$condition, fx$block,
                                           contrasts, labels)$de_tables)
})

test_that("run_paired_de refuses contrast names that do not match the contrasts", {
  fx <- paired_fixture()
  expect_error(run_paired_de(fx$mat, fx$condition, fx$block, "B - A",
                             c("one", "two"), "t_test"),
               "one name per contrast")
})

test_that("the lipidomics wrappers return what the shared helpers return", {
  fx <- paired_fixture(groups = c("A", "B", "C"))
  contrasts <- c("B - A", "C - A")
  labels <- vapply(contrasts, make_contrast_label, character(1), USE.NAMES = FALSE)
  for (method in c("t_test", "limma")) {
    expect_equal(run_lipid_paired_de(fx$mat, fx$condition, fx$block, contrasts, method),
                 run_paired_de(fx$mat, fx$condition, fx$block, contrasts, labels, method))
  }
  cfg <- list(de = list(method = "wilcoxon", paired = TRUE, pairing_col = "subject"))
  expect_identical(lipid_de_pairing(cfg, "none"), de_pairing(cfg$de, "none", "x", "y"))
  expect_identical(lipid_de_test_name("t_test", TRUE), de_test_name("t_test", TRUE))
})

test_that("de_pairing names the mode and its transform key when it stops", {
  rule <- function(...) de_pairing(list(...), "log10", "metabolomics", "preprocessing$transform")
  expect_null(rule(method = "limma"))
  expect_null(rule(paired = FALSE, pairing_col = "Pair_no"))
  expect_identical(rule(method = "t_test", paired = TRUE, pairing_col = "Pair_no"),
                   list(column = "Pair_no", method = "t_test"))
  expect_error(rule(method = "limma", paired = TRUE, pairing_col = "Pair_no"),
               "^metabolomics DE: paired limma needs preprocessing\\$transform 'log2'")
  expect_error(rule(method = "t_test_equal", paired = TRUE, pairing_col = "Pair_no"),
               "^metabolomics DE: .*no paired form")
  expect_error(rule(paired = TRUE), "^metabolomics DE: .*pairing_col must name")
  expect_error(rule(paired = "yes"), "^metabolomics DE: de\\$paired must be true or false")
})
