# tests/testthat/test-proteomics-sample-figures.R
#
# Inputs of the DE-matrix sample figures and of the clustering heatmap rows:
#   - select_top_variable_measured()        (07g_sample_figures.R)
#   - build_proteomics_sample_annotation()  (07g_sample_figures.R)
#   - get_clustering_de_cutoffs(), apply_clustering_de_cutoffs() (05_de_summary.R)
#
# Synthetic data only.

test_that("top-N ranks by variance among fully measured proteins only", {
    x <- rbind(
        steady   = c(10, 10.1, 9.9, 10, 10.1, 9.9),
        wide     = c(5, 15, 5, 15, 5, 15),        # largest variance, one value imputed
        middle   = c(8, 12, 8, 12, 8, 12),
        small    = c(9, 11, 9, 11, 9, 11),
        flat     = c(7, 7, 7, 7, 7, 7)
    )
    colnames(x) <- paste0("S", 1:6)
    observed <- matrix(TRUE, nrow(x), ncol(x), dimnames = dimnames(x))
    observed["wide", "S3"] <- FALSE

    expect_equal(select_top_variable_measured(x, observed, n = 2), c("middle", "small"))
    expect_equal(select_top_variable_measured(x, observed, n = 10),
                 c("middle", "small", "steady", "flat"))
    # The full set keeps matrix order and drops the protein with an imputed value.
    expect_equal(select_top_variable_measured(x, observed, n = NULL),
                 c("steady", "middle", "small", "flat"))
    expect_error(select_top_variable_measured(x, observed[, 1:5], n = 2), "same shape")
})

test_that("ties keep their input order", {
    x <- rbind(a = c(1, 3, 1, 3), b = c(1, 3, 1, 3), c = c(2, 2, 2, 2.1))
    colnames(x) <- paste0("S", 1:4)
    observed <- matrix(TRUE, 3, 4, dimnames = dimnames(x))
    expect_equal(select_top_variable_measured(x, observed, n = 2), c("a", "b"))
})

test_that("sample annotation follows report$sample_annotation_cols in order, numbers sorted numerically", {
    meta <- data.frame(SampleID = paste0("S", 1:6),
                       group = c("g0", "g0", "g4", "g4", "g24", "g24"),
                       time_h = c(0, 0, 4, 4, 24, 24),
                       heme = c("absent", "absent", "present", "absent", "present", "absent"),
                       stringsAsFactors = FALSE)
    p_cfg <- list(effects = list(samples = "SampleID", color = "group"),
                  report = list(sample_annotation_cols = list("time_h", "heme")))
    annot <- build_proteomics_sample_annotation(meta, p_cfg)
    expect_equal(colnames(annot), c("time_h", "heme"))
    expect_equal(rownames(annot), meta$SampleID)
    expect_equal(levels(annot$time_h), c("0", "4", "24"))

    # Numbers stored as text sort the same way.
    meta$time_h <- as.character(meta$time_h)
    expect_equal(levels(build_proteomics_sample_annotation(meta, p_cfg)$time_h), c("0", "4", "24"))

    cols <- build_sample_annotation_colors(annot)
    expect_equal(names(cols), c("time_h", "heme"))
    expect_equal(names(cols$heme), c("absent", "present"))

    p_cfg$report$sample_annotation_cols <- list("time_h", "missing_col")
    expect_error(build_proteomics_sample_annotation(meta, p_cfg), "missing_col")
})

test_that("without the key the annotation is the existing condition annotation", {
    meta <- data.frame(SampleID = paste0("S", 1:4), group = c("a", "a", "b", "b"),
                       stringsAsFactors = FALSE)
    p_cfg <- list(effects = list(samples = "SampleID", color = "group"))
    expect_equal(build_proteomics_sample_annotation(meta, p_cfg),
                 build_heatmap_annotation_col(meta, p_cfg))
})

test_that("clustering cut-offs are off by default and fall back to the de block", {
    expect_null(get_clustering_de_cutoffs(list(clustering = list(enabled = TRUE))))
    co <- get_clustering_de_cutoffs(list(
        clustering = list(de_log2fc_cutoff = 0.6),
        de = list(p_cutoff = 0.01, linear_fc_cutoff = 1.5)))
    expect_equal(co$padj_cutoff, 0.01)
    expect_equal(co$log2fc_cutoff, 0.6)
    co2 <- get_clustering_de_cutoffs(list(clustering = list(de_padj_cutoff = 0.05),
                                          de = list(linear_fc_cutoff = 1.5)))
    expect_equal(co2$log2fc_cutoff, log2(1.5))
})

test_that("clustering cut-offs re-mark the pass columns with padj < and |log2FC| >=", {
    df <- data.frame(
        FeatureID = paste0("P", 1:5),
        padj.imputs.a = c(0.01, 0.01, 0.05, 0.01, NA),
        log2FC.imputs.a = c(0.59, -0.6, 1.0, 0.2, 2),
        pass.imputs.a = c(1, 1, 1, NA, NA),
        padj.imputs.b = c(0.2, 0.2, 0.2, 0.001, 0.2),
        log2FC.imputs.b = c(0, 0, 0, -0.7, 0),
        pass.imputs.b = c(NA, NA, NA, 1, NA),
        stringsAsFactors = FALSE)
    expect_identical(apply_clustering_de_cutoffs(df, NULL), df)

    out <- apply_clustering_de_cutoffs(df, list(padj_cutoff = 0.05, log2fc_cutoff = 0.6))
    # P1: |0.59| < 0.6; P2: exactly 0.6 passes; P3: padj 0.05 is not < 0.05.
    expect_equal(out$pass.imputs.a, c(NA, 1, NA, NA, NA))
    expect_equal(out$pass.imputs.b, c(NA, NA, NA, 1, NA))
    expect_equal(out$pass_any_contrast, c(NA, 1, NA, 1, NA))
    expect_equal(get_de_features(list(summary_df = out), list()), c("P2", "P4"))
})
