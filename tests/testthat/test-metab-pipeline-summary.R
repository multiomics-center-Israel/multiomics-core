# tests/testthat/test-metab-pipeline-summary.R
#
# The fold-change cutoff the metabolomics pipeline summary states (#525). It
# used to default to 1.0 when no key was set, although the DE step applied
# 1.5, and it ignored logfc_cutoff. It now reads de_fc_cutoff(), the DE
# step's resolver. Synthetic data only.

metab_stats_with <- function(de, de_res) {
    config <- list(project = list(name = "synthetic"),
                   modes = list(metabolomics = list(de = de)))
    pre <- list(meta = data.frame(sample_type = c("A", "B"), stringsAsFactors = FALSE))
    collect_metab_pipeline_stats(config, pre, de_res,
                                 feature_sel_res = NULL, enrichment_res = NULL)
}

flagged_res <- list(summary_df = data.frame(
    feature_id = c("F1", "F2"), linearFC.A_vs_B = c(2, -3),
    pass.A_vs_B = c(1L, 0L), pass_any_contrast = c(1L, 0L)))

test_that("the stated fold-change cutoff is the one the DE step applied", {
    expect_identical(metab_stats_with(list(linear_fc_cutoff = 1.2), flagged_res)$methods$fc_cutoff, 1.2)
    # No key: the DE default of 1.5, not the old 1.0.
    expect_identical(metab_stats_with(list(), flagged_res)$methods$fc_cutoff, 1.5)
    expect_identical(metab_stats_with(list(logfc_cutoff = 1), flagged_res)$methods$fc_cutoff, 2)
    expect_identical(metab_stats_with(list(linear_fc_cutoff = 1.5, logfc_cutoff = 1),
                                      flagged_res)$methods$fc_cutoff, 2)
})

test_that("counts from the pass flags do not depend on the cutoff keys", {
    for (de in list(list(), list(linear_fc_cutoff = 1.5), list(logfc_cutoff = 1))) {
        st <- metab_stats_with(de, flagged_res)
        expect_equal(st$de$total, 1)
        expect_equal(st$de$contrasts$A_vs_B$up, 1)
    }
})

test_that("the stated DE method says paired only when the run was paired", {
    de <- list(method = "t_test", paired = TRUE, pairing_col = "Pair_no")
    expect_identical(metab_stats_with(de, flagged_res)$methods$de_method, "t_test")
    paired_res <- c(flagged_res, list(paired = TRUE))
    expect_identical(metab_stats_with(de, paired_res)$methods$de_method, "t_test, paired")
})
