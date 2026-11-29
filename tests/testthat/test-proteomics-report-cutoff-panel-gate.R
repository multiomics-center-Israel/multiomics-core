# tests/testthat/test-proteomics-report-cutoff-panel-gate.R
#
# The cutoff panel treats passFlag as a hard gate, so a feature without it stays
# NS at any p-value type or cut-off. The proteomics report therefore sends
# pass.imputs.<contrast> only when it holds a vote across imputation runs
# (proteomics_imputation_runs() > 1). With one run the panel recomputes calls
# from p / adjusted p and log2FC. Values below are synthetic.

PROT_ROOT <- normalizePath(if (dir.exists("R")) "." else "../..", mustWork = FALSE)
PROT_TEMPLATE <- file.path(PROT_ROOT, "R", "domain", "proteomics",
                           "report_template_proteomics.Rmd")

test_that("proteomics_imputation_runs follows multi_imputation and no_repetitions", {
    expect_identical(proteomics_imputation_runs(list(multi_imputation = FALSE,
                                                     no_repetitions = 10)), 1L)
    expect_identical(proteomics_imputation_runs(list(multi_imputation = TRUE,
                                                     no_repetitions = 10)), 10L)
    # multi_imputation defaults to TRUE, as in make_imputations_proteomics()
    expect_identical(proteomics_imputation_runs(list(no_repetitions = 3)), 3L)
    expect_identical(proteomics_imputation_runs(list(no_repetitions = 1)), 1L)
    expect_error(proteomics_imputation_runs(list(multi_imputation = TRUE)),
                 "no_repetitions")
    expect_error(proteomics_imputation_runs(list(no_repetitions = 0)), "no_repetitions")
})

test_that("make_imputations_proteomics draws as many matrices as the resolver says", {
    m <- matrix(c(20, NA, 21, 22, 19, NA, 23, 20, 21, 22, 20, 19), nrow = 3,
                dimnames = list(paste0("P", 1:3), paste0("S", 1:4)))
    cfg <- function(multi, n) list(params = list(seed = 1), modes = list(proteomics = list(
        imputation = list(method = "perseus_like", multi_imputation = multi,
                          no_repetitions = n, min_no_passed = 1))))
    one <- make_imputations_proteomics(m, cfg(FALSE, 5))
    three <- make_imputations_proteomics(m, cfg(TRUE, 3))
    n_draws <- function(x) if (is.list(x)) length(x) else 1L
    expect_identical(n_draws(one), 1L)
    expect_identical(n_draws(three), 3L)
})

test_that("both cutoff-panel registrations send passFlag only under a consensus", {
    code <- readLines(PROT_TEMPLATE, warn = FALSE)
    code <- code[!grepl("^\\s*#", code)]
    flag_lines <- grep("pass_flag <- if \\(pass_col %in% names\\(df\\)", code, value = TRUE)
    expect_length(flag_lines, 2L)
    expect_true(all(grepl("&& pass_flag_is_consensus", flag_lines, fixed = TRUE)))
    expect_length(grep("^pass_flag_is_consensus <- ", code), 1L)
    expect_true(any(grepl("proteomics_imputation_runs(", code, fixed = TRUE)))
})

test_that("without passFlag the panel registration carries no gate", {
    df <- data.frame(name = c("P1", "P2"), logFC = c(1, -1), pval = c(0.01, 0.2),
                     adjPval = c(0.2, 0.4))
    html <- cutoff_register_plot("v1", df)
    expect_true(grepl("passFlag: null", html, fixed = TRUE))
    html_flag <- cutoff_register_plot("v2", transform(df, passFlag = c(1, NA)))
    expect_false(grepl("passFlag: null", html_flag, fixed = TRUE))
})
