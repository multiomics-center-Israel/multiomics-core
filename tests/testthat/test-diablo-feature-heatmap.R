# DIABLO feature heatmap (plot_diablo_feature_heatmap(),
# R/domain/multiomics/04_integration_diablo.R): a lipidomics layer has its own
# colour, the expression heatmap is the only one drawn, and its PNG device is
# closed even when drawing fails, without touching any other device.
#
# The DIABLO results are written by hand: top-feature CSVs in the format
# write_diablo_results() writes, over a synthetic four-layer MAE. ComplexHeatmap's
# draw() is wrapped (testthat::local_mocked_bindings()) to record whether it
# succeeded, or to make it fail. All data are synthetic and seeded.

hm_prefix <- c(transcriptomics = "g", proteomics = "p", metabolomics = "m",
               lipidomics = "l")
hm_ids <- sprintf("S%d", 1:8)

hm_mae <- function() {
    exps <- lapply(seq_along(hm_prefix), function(i) {
        m <- withr::with_seed(i, matrix(stats::rnorm(6 * 8), 6, 8,
                                        dimnames = list(paste0(hm_prefix[[i]], 1:6), hm_ids)))
        SummarizedExperiment::SummarizedExperiment(list(expr = m))
    })
    names(exps) <- names(hm_prefix)
    MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(exps),
        colData = S4Vectors::DataFrame(condition = rep(c("A", "B"), 4), row.names = hm_ids))
}

# Top features of comp1 and comp2 for every layer, as write_diablo_results()
# leaves them in the engine's directory.
hm_dir <- function(env = parent.frame()) {
    d <- withr::local_tempdir(.local_envir = env)
    for (i in seq_along(hm_prefix)) {
        feats <- paste0(hm_prefix[[i]], 1:6)
        loading <- withr::with_seed(10 + i, stats::rnorm(12))
        utils::write.csv(data.frame(feature = rep(feats, 2), loading = loading,
                                    abs_loading = abs(loading),
                                    component = rep(c("comp1", "comp2"), each = 6)),
                         file.path(d, paste0("diablo_top_features_", names(hm_prefix)[i], ".csv")),
                         row.names = FALSE)
    }
    d
}

hm_cfg <- list(modes = list(multiomics = list()))

skip_without_heatmap_pkgs <- function() {
    for (p in c("ComplexHeatmap", "circlize", "scales", "MultiAssayExperiment")) {
        skip_if_not_installed(p)
    }
    # Loaded, so that draw() can be wrapped in its namespace.
    loadNamespace("ComplexHeatmap")
}

# Runs the heatmap with draw() wrapped by `wrap`; returns the messages.
hm_run <- function(dir, wrap) {
    testthat::local_mocked_bindings(draw = wrap, .package = "ComplexHeatmap")
    msgs <- character(0)
    withCallingHandlers(plot_diablo_feature_heatmap(hm_mae(), dir, hm_cfg),
                        message = function(m) {
                            msgs <<- c(msgs, conditionMessage(m))
                            invokeRestart("muffleMessage")
                        })
    msgs
}

failing_draw <- function(...) stop("drawing failed on purpose")


test_that("a lipidomics layer is drawn in the one heatmap, without the fallback image", {
    skip_without_heatmap_pkgs()
    real_draw <- ComplexHeatmap::draw
    outcomes <- character(0)
    # ComplexHeatmap's own methods call draw() on the heatmap's parts, and the
    # wrapper sees those calls too; only the outermost call is recorded, and
    # an error anywhere inside reaches it.
    depth <- 0L
    dir <- hm_dir()
    msgs <- hm_run(dir, function(...) {
        depth <<- depth + 1L
        on.exit(depth <<- depth - 1L)
        if (depth > 1L) return(real_draw(...))
        res <- tryCatch(real_draw(...), error = function(e) {
            outcomes <<- c(outcomes, conditionMessage(e))
            stop(e)
        })
        outcomes <<- c(outcomes, "ok")
        invisible(res)
    })
    # The heatmap drew and did not fall back to its error image. No heatmap
    # clustered by DIABLO loadings is drawn: loadings are scaled within each
    # block, so they are not comparable between features of different omics.
    expect_identical(outcomes, "ok")
    expect_identical(list.files(dir, "\\.png$"), "diablo_feature_heatmap.png")
    expect_false(any(grepl("heatmap failed", msgs, ignore.case = TRUE)))
})

test_that("a failed draw closes its own device", {
    skip_without_heatmap_pkgs()
    before <- grDevices::dev.list()
    hm_run(hm_dir(), failing_draw)
    expect_identical(grDevices::dev.list(), before)
})

test_that("a device the caller has open stays open and current", {
    skip_without_heatmap_pkgs()
    own <- tempfile(fileext = ".pdf")
    grDevices::pdf(own)
    mine <- grDevices::dev.cur()
    withr::defer(if (mine %in% grDevices::dev.list()) grDevices::dev.off(mine))
    others <- grDevices::dev.list()

    hm_run(hm_dir(), failing_draw)
    expect_identical(grDevices::dev.list(), others)
    expect_identical(grDevices::dev.cur(), mine)

    real_draw <- ComplexHeatmap::draw
    hm_run(hm_dir(), function(...) real_draw(...))
    expect_identical(grDevices::dev.list(), others)
    expect_identical(grDevices::dev.cur(), mine)
})
