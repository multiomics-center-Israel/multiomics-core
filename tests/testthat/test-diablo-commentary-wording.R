# tests/testthat/test-diablo-commentary-wording.R
#
# ADR 0005: DIABLO is exploratory, supervised integration. The pipeline fits a
# non-sparse block.plsda, so its deterministic commentary must not call the
# model sparse or LASSO-like, read group separation as a biomarker panel, treat
# loadings as differential-abundance evidence, or read circos links as
# regulation. These tests pin that wording; they check DIABLO text only.

diablo_fig <- function(id) list(figure_id = id, title = id)
diablo_ctx <- list(condition_col = "condition")
commentary_text <- function(x) paste(unlist(x), collapse = " ")

test_that("the DIABLO sample commentary does not read separation as a biomarker panel", {
    txt <- commentary_text(fallback_diablo_sample(diablo_fig("diablo_sample_plot"), diablo_ctx,
                                                  list(diablo = list())))
    expect_false(grepl("reliable multi-omics biomarker panel", txt, fixed = TRUE))
    expect_match(txt, "does not demonstrate a reliable or predictive biomarker panel", fixed = TRUE)
    expect_match(txt, "per-omics differential-abundance results", fixed = TRUE)
})

test_that("the DIABLO loadings commentary describes a non-sparse model and no DA evidence", {
    txt <- commentary_text(fallback_diablo_loadings(diablo_fig("diablo_loadings_rna"), diablo_ctx,
                                                    list(diablo = list())))
    expect_false(grepl("LASSO|sparse regularization", txt, ignore.case = TRUE))
    expect_false(grepl("biomarker panel development", txt, fixed = TRUE))
    expect_match(txt, "non-sparse (block.plsda)", fixed = TRUE)
    expect_match(txt, "not test statistics or differential-abundance evidence", fixed = TRUE)
    expect_match(txt, "not as validated biomarkers", fixed = TRUE)
    expect_match(txt, "rna features", fixed = TRUE)
})

test_that("the DIABLO circos commentary describes associations, not regulation", {
    txt <- commentary_text(fallback_diablo_circos(diablo_fig("diablo_circos"), diablo_ctx,
                                                  list(diablo = list())))
    expect_false(grepl("revealing cross-omics regulatory relationships", txt, fixed = TRUE))
    expect_match(txt, "component-derived associations", fixed = TRUE)
    expect_match(txt, "not as demonstrated regulation", fixed = TRUE)
})

test_that("the DIABLO static explanations match the non-sparse model", {
    sample <- get_static_explanation("diablo_sample_plot")
    expect_false(grepl("sparse multi-omics signatures", sample, fixed = TRUE))
    expect_match(sample, "non-sparse block PLS-DA (block.plsda)", fixed = TRUE)
    expect_match(sample, "not differential-abundance evidence", fixed = TRUE)

    circos <- get_static_explanation("diablo_circos")
    expect_false(grepl("may indicate transcriptional control", circos, fixed = TRUE))
    expect_match(circos, "do not show transcriptional control or other regulatory relationships", fixed = TRUE)
})
