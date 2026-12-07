# tests/testthat/test-metab-de-paired.R
#
# Paired / blocked metabolomics DE:
#   - a pair_id column (any case/spacing, or de$pairing_column) is detected;
#   - limma then fits ~ 0 + condition + pair, and the t-tests / Wilcoxon run as
#     paired tests on samples matched by pair label (not by column order);
#   - a pairing that is not a valid crossed block falls back to unpaired;
#   - the result says which design was used.
# All data are synthetic and seeded.

# 6 subjects, each measured before (A) and after (B). Subject effects are large;
# the treatment effect on m1-m4 is small but consistent within each subject, so
# only a paired analysis detects it.
.paired_fixture <- function(pair_col = "pair_id", shuffle = TRUE) {
  n_subj <- 6
  n_feat <- 40
  subj   <- withr::with_seed(11, stats::rnorm(n_subj, 0, 2))
  ids    <- c(sprintf("A%d", 1:n_subj), sprintf("B%d", 1:n_subj))
  grp    <- rep(c("A", "B"), each = n_subj)
  pair   <- rep(sprintf("P%d", 1:n_subj), 2)
  mat <- withr::with_seed(12, matrix(stats::rnorm(n_feat * 2 * n_subj, 12, 0.15),
                                     nrow = n_feat))
  mat <- sweep(mat, 2, rep(subj, 2), "+")
  mat[1:4, grp == "B"] <- mat[1:4, grp == "B"] + 0.6
  dimnames(mat) <- list(sprintf("m%d", seq_len(n_feat)), ids)

  meta <- data.frame(sample_id = ids, grp = grp, stringsAsFactors = FALSE)
  if (!is.null(pair_col)) meta[[pair_col]] <- pair
  if (shuffle) {
    # Columns of B in a different subject order than A: pairing must follow
    # the labels, not the column order.
    ord <- c(1:n_subj, n_subj + c(4, 1, 6, 2, 5, 3))
    mat <- mat[, ord]
  }
  list(expr_unscaled = mat, expr_work = mat, expr_filt = 2^mat, expr_raw = 2^mat,
       meta = meta)
}

.paired_config <- function(method = "limma", pairing_column = NULL) {
  de <- list(method = method, condition_column = "grp",
             p_cutoff = 0.05, linear_fc_cutoff = 1.2)
  if (!is.null(pairing_column)) de$pairing_column <- pairing_column
  list(modes = list(metabolomics = list(
    preprocessing = list(chosen_norm = "pqn", transform = "log2", scaling = "none"),
    effects = list(samples = "sample_id", color = "grp"),
    de      = de,
    excel   = list(group_cv = FALSE)
  )))
}

.paired_contrasts <- data.frame(Factor = "grp", Numerator = "B", Denominator = "A",
                                Contrast_name = "B_vs_A", stringsAsFactors = FALSE)

.run_paired <- function(pre, method = "limma", pairing_column = NULL) {
  suppressWarnings(suppressMessages(
    run_metabolomics_de(pre, .paired_config(method, pairing_column), .paired_contrasts)))
}


test_that("resolve_pairing_column_metab() finds pair_id however it is written", {
  expect_identical(resolve_pairing_column_metab(list(), data.frame(Pair_ID = 1)), "Pair_ID")
  expect_identical(resolve_pairing_column_metab(list(), data.frame(`pair id` = 1,
                                                                   check.names = FALSE)),
                   "pair id")
  expect_identical(resolve_pairing_column_metab(list(pairing_column = "Mouse"),
                                                data.frame(mouse = 1)), "mouse")
  expect_null(resolve_pairing_column_metab(list(), data.frame(grp = 1)))
  expect_warning(res <- resolve_pairing_column_metab(list(), data.frame(subject = 1)),
                 "may define a paired design")
  expect_null(res)
  expect_warning(res <- resolve_pairing_column_metab(list(pairing_column = "nope"),
                                                     data.frame(grp = 1)),
                 "not found")
  expect_null(res)
})

test_that(".pairing_block_valid() accepts only crossed, complete blocks", {
  cond <- c("A", "A", "B", "B")
  expect_true(.pairing_block_valid(c("p1", "p2", "p1", "p2"), cond))
  expect_false(.pairing_block_valid(c("p1", "p2", "p3", "p4"), cond))  # nested
  expect_false(.pairing_block_valid(c("p1", "p2", "p1", NA), cond))     # missing
  expect_false(.pairing_block_valid(c("p1", "p1", "p1", "p1"), cond))   # one block
  expect_false(.pairing_block_valid(c("p1", "p2"), c("A", "A")))        # one group
})

test_that("limma uses a blocked design when pair_id is present", {
  pre      <- .paired_fixture()
  paired   <- .run_paired(pre)
  unpaired <- .run_paired(.paired_fixture(pair_col = NULL))

  expect_true(paired$paired)
  expect_identical(paired$pairing_column, "pair_id")
  expect_identical(paired$n_pairs, 6L)
  expect_false(unpaired$paired)
  expect_true(is.na(unpaired$n_pairs))

  # The fit carries the pair coefficients, and the contrast is still named.
  expect_identical(colnames(paired$de_model$coefficients), "B_vs_A")
  expect_true(any(grepl("pair", colnames(paired$de_model$design))))

  # Same answer as fitting the blocked design by hand.
  meta   <- pre$meta[match(colnames(pre$expr_unscaled), pre$meta$sample_id), ]
  cond   <- factor(meta$grp)
  pair_f <- factor(meta$pair_id)
  design <- stats::model.matrix(~ 0 + cond + pair_f)
  colnames(design)[1:2] <- levels(cond)
  fit <- limma::eBayes(limma::contrasts.fit(
    limma::lmFit(pre$expr_unscaled, design),
    limma::makeContrasts(contrasts = "B - A", levels = design)))
  tt <- limma::topTable(fit, number = Inf, sort.by = "none")
  expect_equal(paired$de_tables$B_vs_A$P.Value, tt$P.Value, tolerance = 1e-10)

  # The paired analysis finds the within-subject effect the unpaired one misses.
  p_paired   <- paired$de_tables$B_vs_A$P.Value[1:4]
  p_unpaired <- unpaired$de_tables$B_vs_A$P.Value[1:4]
  expect_true(all(p_paired < p_unpaired))
  expect_true(all(p_paired < 0.01))
})

test_that("t-tests and Wilcoxon run paired, matching samples by pair label", {
  pre <- .paired_fixture()
  meta <- pre$meta[match(colnames(pre$expr_unscaled), pre$meta$sample_id), ]
  a <- pre$expr_unscaled[1, meta$grp == "A"][order(meta$pair_id[meta$grp == "A"])]
  b <- pre$expr_unscaled[1, meta$grp == "B"][order(meta$pair_id[meta$grp == "B"])]

  res_t <- .run_paired(pre, method = "t_test")
  expect_true(res_t$paired)
  expect_equal(res_t$de_tables$B_vs_A$P.Value[1],
               stats::t.test(b, a, paired = TRUE)$p.value, tolerance = 1e-12)

  res_eq <- .run_paired(pre, method = "t_test_equal")
  expect_equal(res_eq$de_tables$B_vs_A$P.Value[1],
               stats::t.test(b, a, var.equal = TRUE, paired = TRUE)$p.value,
               tolerance = 1e-12)

  res_w <- .run_paired(pre, method = "wilcoxon")
  expect_equal(res_w$de_tables$B_vs_A$P.Value[1],
               stats::wilcox.test(b, a, exact = FALSE, paired = TRUE)$p.value,
               tolerance = 1e-12)
})

test_that("an invalid pairing falls back to an unpaired analysis", {
  pre <- .paired_fixture()
  pre$meta$pair_id[pre$meta$grp == "B"] <- sprintf("Q%d", 1:6)  # no shared labels
  res <- .run_paired(pre)
  expect_false(res$paired)
  expect_identical(colnames(res$de_model$design), c("A", "B"))
})

test_that("an explicit de$pairing_column is honoured", {
  res <- .run_paired(.paired_fixture(pair_col = "Mouse"), pairing_column = "Mouse")
  expect_true(res$paired)
  expect_identical(res$pairing_column, "Mouse")
})
