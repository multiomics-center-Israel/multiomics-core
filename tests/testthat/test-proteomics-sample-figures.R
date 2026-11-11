# tests/testthat/test-proteomics-sample-figures.R
#
# Inputs of the DE-matrix sample figures and of the clustering heatmap rows:
#   - select_top_variable_measured()        (07g_sample_figures.R)
#   - order_annotation_levels(), build_proteomics_sample_annotation(),
#     build_sample_annotation_colors(), proteomics_heatmap_annotation() (07g)
#   - wrap_qc_heatmap() drawing the resolver's annotation        (08_qc.R)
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

test_that("level order: leading number, then no/yes, then first appearance", {
    expect_equal(levels(order_annotation_levels(c("24h", "0h", "4h", "24h", "0h"))),
                 c("0h", "4h", "24h"))
    expect_equal(levels(order_annotation_levels(c(24, 0, 4))), c("0", "4", "24"))
    expect_equal(levels(order_annotation_levels(c("yes", "no", "yes"))), c("no", "yes"))
    expect_equal(levels(order_annotation_levels(c("Present", "Absent"))), c("Absent", "Present"))
    expect_equal(levels(order_annotation_levels(c("ctrl", "trt", "ctrl"))), c("ctrl", "trt"))
    expect_equal(levels(order_annotation_levels(c("b", "a", NA))), c("b", "a"))
})

test_that("sample annotation follows effects$heatmap_annotations, with the EDA colours", {
    meta <- data.frame(SampleID = paste0("S", 1:6),
                       group = c("g24", "g24", "g0", "g0", "g4", "g4"),
                       time = c("24h", "24h", "0h", "0h", "4h", "4h"),
                       heme = c("yes", "no", "no", "no", "yes", "no"),
                       stringsAsFactors = FALSE)
    p_cfg <- list(effects = list(samples = "SampleID", color = "group",
                                 heatmap_annotations = list("time", "heme")))
    annot <- build_proteomics_sample_annotation(meta, p_cfg)
    expect_equal(colnames(annot), c("time", "heme"))
    expect_equal(rownames(annot), meta$SampleID)
    expect_equal(levels(annot$time), c("0h", "4h", "24h"))
    expect_equal(levels(annot$heme), c("no", "yes"))

    cols <- build_sample_annotation_colors(annot)
    expect_equal(cols$time, c("0h" = "#DADAEB", "4h" = "#9E9AC8", "24h" = "#54278F"))
    expect_equal(cols$heme, c(no = "#BDBDBD", yes = "#B8864B"))

    # A column without a matching palette is left to pheatmap's defaults.
    p_cfg$effects$heatmap_annotations <- list("group")
    expect_null(build_sample_annotation_colors(build_proteomics_sample_annotation(meta, p_cfg)))

    # Missing columns: warn and keep the rest; none left -> the colour column.
    p_cfg$effects$heatmap_annotations <- list("time", "missing_col")
    expect_warning(a2 <- build_proteomics_sample_annotation(meta, p_cfg), "missing_col")
    expect_equal(colnames(a2), "time")
    p_cfg$effects$heatmap_annotations <- list("missing_col")
    expect_warning(a3 <- build_proteomics_sample_annotation(meta, p_cfg), "colour column")
    expect_equal(a3, build_heatmap_annotation_col(meta, p_cfg))
})

test_that("a QC heatmap draws exactly the resolver's annotation when the key is set", {
    meta <- data.frame(SampleID = paste0("S", 1:6),
                       group = rep(c("g0", "g4", "g24"), each = 2),
                       time = rep(c("0h", "4h", "24h"), each = 2),
                       heme = c("no", "no", "no", "yes", "no", "yes"),
                       stringsAsFactors = FALSE)
    p_cfg <- list(effects = list(samples = "SampleID", color = "group",
                                 heatmap_annotations = list("time", "heme")))
    x <- withr::with_seed(3, matrix(rnorm(60), nrow = 10,
                                    dimnames = list(paste0("P", 1:10), rev(meta$SampleID))))

    hm_ann <- proteomics_heatmap_annotation(meta, p_cfg, colnames(x))
    # pheatmap draws the first column at the bottom and lists it last, so the
    # columns arrive reversed: time ends up on top and first in the legend.
    expected <- build_proteomics_sample_annotation(meta, p_cfg)[colnames(x), c("heme", "time"),
                                                                drop = FALSE]
    expect_equal(hm_ann$annot, expected)

    # Capture what wrap_qc_heatmap() hands to pheatmap.
    # The R/ files are sourced, not a package, so the stub replaces the binding
    # where wrap_qc_heatmap() looks it up and is restored afterwards.
    seen <- NULL
    env <- environment(wrap_qc_heatmap)
    original <- get("plot_heatmap_core", envir = env)
    withr::defer(assign("plot_heatmap_core", original, envir = env))
    assign("plot_heatmap_core", function(expr_mat, annotation_col = NULL, ...) {
        seen <<- annotation_col
        invisible(NULL)
    }, envir = env)
    wrap_qc_heatmap(x, meta, p_cfg, stage = "proteomics",
                    annot = hm_ann$annot, annot_colors = hm_ann$colors)
    expect_equal(seen, expected)

    # Without the key the helper returns NULL and callers keep their annotation,
    # and the default annotation is not reordered.
    default_annot <- data.frame(a = 1:2, b = 3:4)
    expect_identical(annotation_for_pheatmap(default_annot,
                                             list(effects = list(samples = "SampleID"))),
                     default_annot)
    p_cfg$effects$heatmap_annotations <- NULL
    expect_null(proteomics_heatmap_annotation(meta, p_cfg, colnames(x)))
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
