# utils/estimate_ruv3c_covariate.R: RUV-III-C's unwanted factor W as a sample
# covariate. The parts that need RUVIIIC (not in renv.lock) skip without it, so
# CI covers input handling and the W rebuild; the check against RUVIII_C itself
# runs only where the package is installed.
#
# All fixtures synthetic.

repo_root <- normalizePath(if (dir.exists("R")) "." else "../..")
source(file.path(repo_root, "utils", "estimate_ruv3c_covariate.R"))

# 3 groups x 4 samples; proteins P001-P100 differ between groups, C01-C40 are
# controls with no group effect. Every protein loads on one planted unwanted
# factor w. A few non-control proteins have missing values. Values sit around
# 0: RUVIII_C sets missing values to 0 when it finds the factor, so on a
# log2 scale far from 0 two proteins with gaps would dominate it.
ruv3c_fixture <- function(seed = 11) {
    withr::with_seed(seed, {
        samples <- sprintf("S%02d", 1:12)
        group <- rep(c("A", "B", "C"), each = 4)
        w <- rnorm(12)
        ids <- c(sprintf("P%03d", 1:100), sprintf("C%02d", 1:40))
        effect <- rbind(matrix(rnorm(100 * 3, sd = 1.5), 100, 3), matrix(0, 40, 3))
        loading <- rnorm(length(ids), mean = 1, sd = 0.3)
        Y <- t(effect[, match(group, c("A", "B", "C"))] + outer(loading, w) +
                   matrix(rnorm(length(ids) * 12, sd = 0.1), length(ids), 12))
        dimnames(Y) <- list(samples, ids)
        Y[1:3, "P001"] <- NA
        Y[5, "P002"] <- NA
        meta <- data.frame(SampleID = samples, group = group,
                           depth = w + rnorm(12, sd = 0.05), stringsAsFactors = FALSE)
        list(Y = Y, meta = meta, w = w, controls = sprintf("C%02d", 1:40))
    })
}

test_that("prepare_ruv3c_matrix log-transforms, blanks non-positive values and filters", {
    x <- matrix(c(4, 0, 8, 16,
                  2, NA, -1, 0,
                  1, 2, 4, 8), nrow = 3, byrow = TRUE,
                dimnames = list(c("a", "b", "c"), c("S1", "S2", "S3", "S4")))
    Y <- prepare_ruv3c_matrix(x, "linear", min_obs = 2)
    expect_equal(dim(Y), c(4, 2))                       # b has one observation
    expect_equal(colnames(Y), c("a", "c"))
    expect_equal(unname(Y[, "a"]), c(2, NA, 3, 4))
    expect_equal(unname(prepare_ruv3c_matrix(x, "log2", min_obs = 1)[, "b"]),
                 c(2, NA, -1, 0))
    expect_error(prepare_ruv3c_matrix(x, "linear", min_obs = 5), "observed in at least 5")
})

test_that("ruv3c_design follows Y's sample order and rejects unknown samples", {
    meta <- data.frame(SampleID = c("S3", "S1", "S2"), group = c("B", "A", "B"))
    M <- ruv3c_design(meta, c("S1", "S2", "S3"))
    expect_equal(rownames(M), c("S1", "S2", "S3"))
    expect_equal(unname(M[, "A"]), c(1, 0, 0))
    expect_equal(unname(M[, "B"]), c(0, 1, 1))
    expect_error(ruv3c_design(meta, c("S1", "S9")), "S9")
    expect_error(ruv3c_design(meta, "S1", group_col = "treatment"), "treatment")
})

test_that("read_ruv3c_controls skips a header equal to the id column", {
    f <- withr::local_tempfile(fileext = ".txt")
    writeLines(c("Protein.Group", "C01", "C02", "", "C01"), f)
    expect_equal(read_ruv3c_controls(f), c("C01", "C02"))
    writeLines(c("C05", "C06"), f)
    expect_equal(read_ruv3c_controls(f), c("C05", "C06"))
})

test_that("read_ruv3c_matrix names the missing sample columns", {
    f <- withr::local_tempfile(fileext = ".tsv")
    write.table(data.frame(Protein.Group = c("a", "b"), S1 = c(1, 2), S2 = c("3", "x")),
                f, sep = "\t", quote = FALSE, row.names = FALSE)
    x <- read_ruv3c_matrix(f, c("S2", "S1"))
    expect_equal(colnames(x), c("S2", "S1"))
    expect_equal(unname(x[, "S2"]), c(3, NA))
    expect_error(read_ruv3c_matrix(f, c("S1", "S3")), "S3")
    expect_error(read_ruv3c_matrix(f, "S1", id_col = "ID"), "--id-col")
})

test_that("rebuild_ruv3c_w recovers the planted factor", {
    fx <- ruv3c_fixture()
    M <- ruv3c_design(fx$meta, rownames(fx$Y))
    rb <- rebuild_ruv3c_w(fx$Y, M, 1, fx$controls)
    expect_equal(dim(rb$W), c(12, 1))
    expect_equal(colnames(rb$W), "ruv3c_W1")
    # W is identified up to scale, sign and group means.
    resid_w <- residuals(lm(fx$w ~ fx$meta$group))
    resid_W <- residuals(lm(rb$W[, 1] ~ fx$meta$group))
    expect_gt(abs(cor(resid_w, resid_W)), 0.95)
})

test_that("group differences in non-control proteins do not move W", {
    fx <- ruv3c_fixture()
    M <- ruv3c_design(fx$meta, rownames(fx$Y))
    shifted <- fx$Y
    shifted[fx$meta$group == "B", "P010"] <- shifted[fx$meta$group == "B", "P010"] + 5
    shifted[fx$meta$group == "C", "P020"] <- shifted[fx$meta$group == "C", "P020"] - 3
    # abs(): the eigenvector's sign, and so W's, is arbitrary between calls.
    expect_equal(abs(rebuild_ruv3c_w(shifted, M, 1, fx$controls)$W),
                 abs(rebuild_ruv3c_w(fx$Y, M, 1, fx$controls)$W), tolerance = 1e-8)
})

test_that("estimate_ruv3c_w checks its inputs before running RUV-III-C", {
    fx <- ruv3c_fixture()
    M <- ruv3c_design(fx$meta, rownames(fx$Y))
    expect_error(estimate_ruv3c_w(fx$Y, M[12:1, ], 1, fx$controls), "same order")
    expect_error(estimate_ruv3c_w(fx$Y, M, 10, fx$controls), "out of range")
    expect_error(estimate_ruv3c_w(fx$Y, M, 1, "C01"), "more than k")
    expect_error(estimate_ruv3c_w(fx$Y, M, 1, c(fx$controls, "P001")),
                 "missing in some samples")
})

test_that("add_ruv3c_covariates matches by sample id and scales", {
    W <- matrix(c(1, 2, 3, 6), ncol = 1, dimnames = list(c("S1", "S2", "S3", "S4"), "ruv3c_W1"))
    meta <- data.frame(SampleID = c("S4", "S2", "S1", "S3", "S9"), x = 1:5)
    out <- add_ruv3c_covariates(meta, W, scale = FALSE)
    expect_equal(out$ruv3c_W1, c(6, 2, 1, 3, NA))
    expect_equal(out$x, 1:5)
    sc <- add_ruv3c_covariates(meta, W)$ruv3c_W1
    expect_equal(mean(sc, na.rm = TRUE), 0)
    expect_equal(sd(sc, na.rm = TRUE), 1)
    expect_equal(cor(sc[1:4], c(6, 2, 1, 3)), 1)
})

test_that("describe_ruv3c_w reports group R^2 and both correlations", {
    fx <- ruv3c_fixture()
    W <- matrix(fx$w, ncol = 1, dimnames = list(fx$meta$SampleID, "ruv3c_W1"))
    d <- describe_ruv3c_w(W, fx$meta[12:1, ], compare_cols = "depth")
    expect_equal(d$variable, c("group", "depth"))
    expect_equal(d$r_squared[1], summary(lm(fx$w ~ fx$meta$group))$r.squared)
    expect_equal(d$pearson_r[2], cor(fx$w, fx$meta$depth))
    expect_equal(d$spearman_rho[2], cor(fx$w, fx$meta$depth, method = "spearman"))
    expect_error(describe_ruv3c_w(W, fx$meta, compare_cols = "nope"), "nope")
})

test_that("the rebuilt W reproduces RUVIII_C on fully observed proteins", {
    skip_if_not_installed("RUVIIIC")
    fx <- ruv3c_fixture()
    M <- ruv3c_design(fx$meta, rownames(fx$Y))
    res <- estimate_ruv3c_w(fx$Y, M, 1, fx$controls)
    expect_lt(res$check$max_abs_diff, 1e-6)
    expect_equal(res$check$n_controls, 40)
    expect_equal(res$check$n_full_proteins, 138)
    expect_gt(res$W[which.max(abs(res$W[, 1])), 1], 0)
    # Fitting W next to the groups removes the planted factor from a control.
    fit <- lm(fx$Y[, "C01"] ~ fx$meta$group + res$W[, 1])
    expect_lt(sd(residuals(fit)), 0.2)
})

test_that("run_ruv3c_covariate writes the sample sheet and the check table", {
    skip_if_not_installed("RUVIIIC")
    fx <- ruv3c_fixture()
    dir <- withr::local_tempdir()
    lin <- data.frame(Protein.Group = colnames(fx$Y), t(2^fx$Y), check.names = FALSE)
    lin[is.na(lin)] <- 0                               # DIA-NN style: 0 = not observed
    write.table(lin, file.path(dir, "pg.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    write.csv(fx$meta, file.path(dir, "meta.csv"), row.names = FALSE)
    writeLines(c("Protein.Group", fx$controls), file.path(dir, "controls.txt"))

    out <- file.path(dir, "meta_ruv3c.csv")
    suppressMessages(run_ruv3c_covariate(file.path(dir, "pg.tsv"), file.path(dir, "meta.csv"),
                                         file.path(dir, "controls.txt"), out,
                                         compare_cols = "depth"))
    written <- read.csv(out)
    expect_equal(names(written), c(names(fx$meta), "ruv3c_W1"))
    expect_equal(written$SampleID, fx$meta$SampleID)
    expect_equal(sd(written$ruv3c_W1), 1)
    check <- read.delim(file.path(dir, "meta_ruv3c_check.tsv"))
    expect_equal(check$variable, c("group", "depth"))
    expect_true(all(check$max_abs_diff < 1e-6))
})
