# Tests for the shared batch-correction backends (R/core/19_batch_correction.R)
# test-core-batch-correction.R
#
# All data here is synthetic.

# Eight samples, two batches. `layout = "balanced"` puts two Ctrl and two Treat
# in each batch; `layout = "unbalanced"` puts three Ctrl + one Treat in B1 and
# one Ctrl + three Treat in B2.
make_batch_fixture <- function(n_feat = 20, layout = c("balanced", "unbalanced"),
                               group_effect = 4, batch_shift = 0, noise = 0) {
    layout <- match.arg(layout)
    batch <- factor(rep(c("B1", "B2"), each = 4))
    group <- factor(if (layout == "balanced") {
        c("Ctrl", "Ctrl", "Treat", "Treat", "Ctrl", "Ctrl", "Treat", "Treat")
    } else {
        c("Ctrl", "Ctrl", "Ctrl", "Treat", "Ctrl", "Treat", "Treat", "Treat")
    })
    expr <- withr::with_seed(7, {
        base <- matrix(rnorm(n_feat, mean = 10, sd = 1), nrow = n_feat, ncol = 8)
        base + noise * matrix(rnorm(n_feat * 8), nrow = n_feat)
    })
    expr <- sweep(expr, 2, group_effect * (group == "Treat") +
                           batch_shift * (batch == "B2"), "+")
    dimnames(expr) <- list(paste0("F", seq_len(n_feat)), paste0("S", 1:8))
    list(expr = expr, batch = batch, group = group)
}

group_diff <- function(expr, group) {
    mean(expr[, group == "Treat"]) - mean(expr[, group == "Ctrl"])
}
batch_diff <- function(expr, batch) {
    mean(expr[, batch == "B2"]) - mean(expr[, batch == "B1"])
}

# --- Confounding check -------------------------------------------------------

test_that("assert_batch_not_confounded passes a design where batches share groups", {
    fx <- make_batch_fixture(layout = "unbalanced")
    expect_true(assert_batch_not_confounded(fx$batch, fx$group))
    expect_true(assert_batch_not_confounded(fx$batch))   # nothing to keep
})

test_that("assert_batch_not_confounded stops when each batch holds one group", {
    batch <- factor(rep(c("B1", "B2"), each = 4))
    group <- factor(rep(c("Ctrl", "Treat"), each = 4))
    expect_error(assert_batch_not_confounded(batch, group), "confounded")
})

test_that("assert_batch_not_confounded stops when the second batch repeats the first", {
    fx <- make_batch_fixture()
    expect_error(assert_batch_not_confounded(fx$batch, fx$group, batch2 = fx$batch),
                 "confounded")
})

test_that("unused factor levels are not read as confounding", {
    # A level left over from subsetting samples would be an all-zero column.
    fx <- make_batch_fixture(layout = "unbalanced", batch_shift = 2)
    group <- factor(as.character(fx$group), levels = c("Ctrl", "Treat", "Dropped"))
    batch <- factor(as.character(fx$batch), levels = c("B1", "B2", "B9"))
    covs <- data.frame(Sex = factor(rep(c("F", "M"), 4), levels = c("F", "M", "X")))

    expect_true(assert_batch_not_confounded(batch, group, covariates = covs))
    out <- correct_batch_limma(fx$expr, batch, group_var = group, covariates = covs)
    # The shift of 2 is removed; what is left between the batches is the
    # 3-vs-1 Treat composition, 4 * (3/4 - 1/4) = 2.
    expect_equal(batch_diff(fx$expr, fx$batch), 4, tolerance = 1e-8)
    expect_equal(batch_diff(out, fx$batch), 2, tolerance = 1e-8)
    expect_equal(group_diff(out, fx$group), 4, tolerance = 1e-8)
})

# --- limma backend -----------------------------------------------------------

test_that("correct_batch_limma removes an additive batch shift", {
    fx <- make_batch_fixture(batch_shift = 5, noise = 0.1)
    out <- correct_batch_limma(fx$expr, fx$batch, group_var = fx$group)

    expect_equal(dim(out), dim(fx$expr))
    expect_identical(dimnames(out), dimnames(fx$expr))
    expect_lt(abs(batch_diff(out, fx$batch)), 0.1 * abs(batch_diff(fx$expr, fx$batch)))
    expect_equal(group_diff(out, fx$group), 4, tolerance = 0.1)
})

test_that("correct_batch_limma keeps the group effect when batches are unbalanced", {
    # No batch effect at all. Batch means still differ, because B2 holds more
    # Treat samples. With the group in the design nothing is removed; estimated
    # from batch means alone, a quarter of the group effect would be lost.
    fx <- make_batch_fixture(layout = "unbalanced", batch_shift = 0)

    out <- correct_batch_limma(fx$expr, fx$batch, group_var = fx$group)
    expect_equal(group_diff(out, fx$group), 4, tolerance = 1e-8)
    expect_equal(out, fx$expr, tolerance = 1e-8)

    blind <- limma::removeBatchEffect(fx$expr, batch = fx$batch)
    expect_equal(group_diff(blind, fx$group), 3, tolerance = 1e-8)
})

test_that("correct_batch_limma corrects two batch factors and returns the result", {
    # Guards against a corrected matrix that is computed and then dropped.
    fx <- make_batch_fixture(batch_shift = 3)
    run <- factor(rep(c("R1", "R2"), times = 4))
    shifted <- sweep(fx$expr, 2, 2 * (run == "R2"), "+")

    out <- correct_batch_limma(shifted, fx$batch, batch2 = run, group_var = fx$group)

    expect_false(isTRUE(all.equal(out, shifted)))
    expect_lt(abs(batch_diff(out, fx$batch)), 1e-8)
    expect_lt(abs(mean(out[, run == "R2"]) - mean(out[, run == "R1"])), 1e-8)
    expect_equal(group_diff(out, fx$group), 4, tolerance = 1e-8)
})

test_that("correct_batch_limma stops on a confounded design", {
    fx <- make_batch_fixture()
    group <- factor(rep(c("Ctrl", "Treat"), each = 4))
    expect_error(correct_batch_limma(fx$expr, fx$batch, group_var = group), "confounded")
})

test_that("correct_batch_limma rejects missing and non-finite values", {
    fx <- make_batch_fixture()
    na_expr <- fx$expr
    na_expr[1, 1] <- NA
    expect_error(correct_batch_limma(na_expr, fx$batch, group_var = fx$group), "finite")
    inf_expr <- fx$expr
    inf_expr[2, 3] <- -Inf
    expect_error(correct_batch_limma(inf_expr, fx$batch, group_var = fx$group), "finite")
})

# --- ComBat backend (requires sva) -------------------------------------------

test_that("correct_batch_combat reduces the batch shift and is reproducible", {
    skip_if_not_installed("sva")
    fx <- make_batch_fixture(batch_shift = 5, noise = 0.3)

    out1 <- suppressMessages(correct_batch_combat(fx$expr, fx$batch, fx$group, seed = 1))
    out2 <- suppressMessages(correct_batch_combat(fx$expr, fx$batch, fx$group, seed = 1))

    expect_equal(dim(out1), dim(fx$expr))
    expect_identical(dimnames(out1), dimnames(fx$expr))
    expect_identical(out1, out2)
    expect_lt(abs(batch_diff(out1, fx$batch)), abs(batch_diff(fx$expr, fx$batch)))
})

test_that("correct_batch_combat with mean_only shifts batches without rescaling them", {
    skip_if_not_installed("sva")
    fx <- make_batch_fixture(batch_shift = 5, noise = 0.3)
    # Make B2 twice as spread out as B1, so a scale adjustment would show.
    b2 <- fx$batch == "B2"
    centre <- rowMeans(fx$expr[, b2])
    fx$expr[, b2] <- centre + 2 * (fx$expr[, b2] - centre)

    sd_in_b2 <- function(m) apply(m[, b2], 1, stats::sd)
    mean_only <- suppressMessages(
        correct_batch_combat(fx$expr, fx$batch, fx$group, mean_only = TRUE, seed = 1))
    full <- suppressMessages(
        correct_batch_combat(fx$expr, fx$batch, fx$group, mean_only = FALSE, seed = 1))

    expect_equal(sd_in_b2(mean_only), sd_in_b2(fx$expr), tolerance = 1e-8)
    expect_false(isTRUE(all.equal(sd_in_b2(full), sd_in_b2(fx$expr))))
})

test_that("correct_batch_combat needs mean_only for a single-sample batch", {
    # sva::ComBat switches to mean-only by itself when a batch has one sample;
    # refusing instead keeps the configured flag equal to what ran.
    skip_if_not_installed("sva")
    fx <- make_batch_fixture(noise = 0.3)
    batch <- factor(c("B1", "B1", "B1", "B1", "B2", "B2", "B2", "B3"))

    expect_error(correct_batch_combat(fx$expr, batch, fx$group, mean_only = FALSE),
                 "single sample")
    out <- suppressMessages(
        correct_batch_combat(fx$expr, batch, fx$group, mean_only = TRUE, seed = 1))
    expect_equal(dim(out), dim(fx$expr))
})

test_that("correct_batch_combat stops on a confounded design", {
    skip_if_not_installed("sva")
    fx <- make_batch_fixture()
    group <- factor(rep(c("Ctrl", "Treat"), each = 4))
    expect_error(correct_batch_combat(fx$expr, fx$batch, group), "confounded")
})

test_that("correct_batch_combat rejects missing and non-finite values", {
    skip_if_not_installed("sva")
    fx <- make_batch_fixture()
    fx$expr[1, 1] <- NA
    expect_error(correct_batch_combat(fx$expr, fx$batch, fx$group), "finite")
})

# --- block_encoded_in_design(): the case limma warns "already encoded" for ---

block_cases <- function() {
    two <- rep(c("ctl", "trt"), each = 4)
    list(
        crossed      = list(group = two, block = rep(c("S1", "S2", "S3", "S4"), 2),
                            encoded = FALSE),
        one_per_cond = list(group = two, block = rep(c("S1", "S2"), each = 4),
                            encoded = TRUE),
        is_condition = list(group = two, block = two, encoded = TRUE),
        nested       = list(group = two, block = rep(c("L1", "L2", "L3", "L4"), each = 2),
                            encoded = FALSE),
        some_crossed = list(group = c("ctl", "trt", "ctl", "trt", "ctl", "ctl", "trt", "trt"),
                            block = c("L1", "L1", "L2", "L2", "L3", "L3", "L4", "L4"),
                            encoded = FALSE),
        single_block = list(group = two, block = rep("S1", 8), encoded = FALSE)
    )
}

test_that("block_encoded_in_design flags exactly the encoded layouts", {
    for (nm in names(block_cases())) {
        case <- block_cases()[[nm]]
        design <- stats::model.matrix(~ 0 + factor(case$group))
        expect_identical(block_encoded_in_design(design, case$block), case$encoded,
                         label = nm)
    }
})

test_that("block_encoded_in_design is TRUE iff limma warns 'already encoded'", {
    # The predicate must agree, case by case, with limma's own check (dups.R).
    # The warning is what is compared, not the returned correlation.
    skip_if_not_installed("limma")
    expr <- withr::with_seed(7, matrix(rnorm(30 * 8), nrow = 30))
    cases <- block_cases()
    cases$single_block <- NULL  # limma needs two blocks
    for (nm in names(cases)) {
        case <- cases[[nm]]
        design <- stats::model.matrix(~ 0 + factor(case$group))
        warned <- FALSE
        withCallingHandlers(
            limma::duplicateCorrelation(expr, design, block = case$block),
            warning = function(w) {
                if (grepl("already encoded", conditionMessage(w))) warned <<- TRUE
                invokeRestart("muffleWarning")
            })
        expect_identical(block_encoded_in_design(design, case$block), warned,
                         label = nm)
    }
})

test_that("block_encoded_in_design is FALSE for a rank-zero design", {
    design <- matrix(0, nrow = 4, ncol = 1)
    expect_false(block_encoded_in_design(design, c("S1", "S1", "S2", "S2")))
})

test_that("block_encoded_in_design sees batch columns of the design", {
    group <- rep(c("ctl", "trt"), times = 4)
    batch <- rep(c("B1", "B2", "B3", "B4"), each = 2)
    with_batch <- stats::model.matrix(~ 0 + factor(group) + factor(batch))
    expect_true(block_encoded_in_design(with_batch, batch))
    expect_false(block_encoded_in_design(stats::model.matrix(~ 0 + factor(group)), batch))
})
