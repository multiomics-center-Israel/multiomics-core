# MOFA2 variance-explained heatmap (plot_mofa_variance_heatmap(),
# R/domain/multiomics/04b_integration_mofa.R): MOFA2 returns r2_per_factor as
# factors x views, and the plot must put factors on the x axis and views on
# the y axis. The matrix is rectangular with a distinct value in every cell, so
# a swapped axis cannot pass by symmetry. All data are synthetic.

r2_native <- matrix(c(1, 2, 3, 40, 50, 60), nrow = 3, ncol = 2,
                    dimnames = list(paste0("Factor", 1:3),
                                    c("transcriptomics", "proteomics")))

expect_factors_by_views <- function(p) {
    d <- ggplot2::layer_data(p, 1)
    b <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]
    x_labs <- b$x$get_labels()
    y_labs <- b$y$get_labels()
    expect_setequal(x_labs, rownames(r2_native))
    expect_setequal(y_labs, colnames(r2_native))

    # The value printed in each tile is the one at that factor and view.
    txt <- ggplot2::layer_data(p, 2)
    expect_equal(nrow(d), length(r2_native))
    expect_equal(nrow(txt), length(r2_native))
    expected <- r2_native[cbind(x_labs[as.integer(txt$x)], y_labs[as.integer(txt$y)])]
    expect_identical(txt$label, sprintf("%.1f", expected))
}

test_that("factors are on the x axis, views on the y axis, each R2 in its own cell", {
    expect_factors_by_views(plot_mofa_variance_heatmap(r2_native))
})

test_that("the matrix MOFA2 returns reaches the heatmap in the orientation it expects", {
    skip_if_not_installed("MOFA2")
    factors <- matrix(1:12, 4, 3, dimnames = list(paste0("S", 1:4), rownames(r2_native)))
    weights <- lapply(stats::setNames(nm = colnames(r2_native)), function(v) {
        matrix(1:6, 2, 3, dimnames = list(paste0(v, 1:2), rownames(r2_native)))
    })
    testthat::local_mocked_bindings(
        get_factors = function(...) list(group1 = factors),
        get_weights = function(...) weights,
        get_variance_explained = function(...) {
            list(r2_per_factor = list(group1 = r2_native),
                 r2_total = list(group1 = colSums(r2_native)))
        },
        .package = "MOFA2")
    meta <- data.frame(condition = c("A", "A", "B", "B"), row.names = rownames(factors))
    res <- suppressMessages(
        extract_mofa_results(NULL, meta, list(modes = list(multiomics = list()))))
    expect_factors_by_views(plot_mofa_variance_heatmap(res$r2_per_factor))
})
