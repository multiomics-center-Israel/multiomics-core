# The DIABLO circos plot (plot_diablo_circos(),
# R/domain/multiomics/04_integration_diablo.R) is drawn, for the heatmap's
# features, with the shared condition colours. All data are synthetic.

circos_mae <- function() {
    # Conditions not in sorted order; 20 features per layer, more than are drawn.
    ids <- sprintf("S%02d", 1:12)
    conditions <- rep(c("treated", "control", "mock"), 4)
    exps <- lapply(c(l1 = 1, l2 = 2, l3 = 3), function(i) {
        m <- withr::with_seed(i, matrix(stats::rnorm(20 * 12), 20, 12,
                                        dimnames = list(sprintf("b%d_%02d", i, 1:20), ids)))
        m[1:10, ] <- m[1:10, ] + rep(2 * as.integer(factor(conditions)), each = 10)
        SummarizedExperiment::SummarizedExperiment(
            list(expr = m),
            rowData = S4Vectors::DataFrame(
                original_id = sprintf("%s with quite a long name", rownames(m)),
                row.names = rownames(m)))
    })
    MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(exps),
        colData = S4Vectors::DataFrame(condition = conditions, row.names = ids))
}

test_that("the circos plot is drawn for the top features in the condition colours", {
    skip_if_not_installed("mixOmics")
    skip_if_not_installed("MultiAssayExperiment")
    cfg <- list(modes = list(multiomics = list(integration = list(
        diablo = list(cv_folds = 0)))))
    dir <- withr::local_tempdir()
    devices <- grDevices::dev.list()

    args <- similarity <- NULL
    real_circos <- mixOmics::circosPlot
    testthat::with_mocked_bindings(
        res <- suppressMessages(run_diablo_integration(circos_mae(), cfg, dir)),
        circosPlot = function(object, ...) {
            args <<- c(list(object = object), list(...))
            similarity <<- real_circos(object, ...)
        }, .package = "mixOmics")

    expect_gt(file.size(file.path(dir, "diablo_circos.png")), 0)
    expect_identical(res$plots$circos, file.path(dir, "diablo_circos.png"))
    expect_identical(grDevices::dev.list(), devices)

    # mixOmics colours the lines by levels(Y).
    colors <- stats::setNames(scales::hue_pal()(3), c("control", "mock", "treated"))
    expect_identical(args$color.Y, unname(colors[levels(args$object$Y)]))
    expect_true(all(nchar(unlist(args$var.names)) <= 24))

    # The heatmap's features, with the similarities of the full model.
    top <- unlist(lapply(res$top_features[c("l1", "l2", "l3")], function(x) {
        utils::head(x$feature[x$component == "comp1"], 15)
    }))
    expect_setequal(rownames(similarity), top)
    full <- args$object
    full$loadings <- res$loadings
    grDevices::pdf(NULL)
    withr::defer(grDevices::dev.off())
    everything <- real_circos(full, cutoff = 0.7, line = TRUE)
    expect_identical(nrow(everything), 60L)
    expect_equal(similarity, everything[rownames(similarity), colnames(similarity)],
                 tolerance = 1e-12)
})
