# DIABLO feature heatmaps (plot_diablo_feature_heatmap(),
# R/domain/multiomics/04_integration_diablo.R): a lipidomics layer has its own
# colour, and the latent-space heatmap closes the PNG device it opened even
# when drawing fails, without touching any other device.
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

# Runs the heatmaps with draw() wrapped by `wrap`; returns the messages.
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


test_that("a lipidomics layer is drawn in both heatmaps, without the fallback image", {
    skip_without_heatmap_pkgs()
    real_draw <- ComplexHeatmap::draw
    outcomes <- character(0)
    # ComplexHeatmap's own methods call draw() on the heatmap's parts, and the
    # wrapper sees those calls too; only the outermost call of each heatmap
    # is recorded, and an error anywhere inside reaches it.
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
    # Both heatmaps drew: the first did not fall back to its error image, and
    # the latent one was saved.
    expect_identical(outcomes, c("ok", "ok"))
    expect_true(file.exists(file.path(dir, "diablo_feature_heatmap.png")))
    expect_true(file.exists(file.path(dir, "diablo_feature_heatmap_latent.png")))
    expect_true(any(grepl("DIABLO latent space heatmap saved", msgs, fixed = TRUE)))
    expect_false(any(grepl("heatmap failed", msgs, ignore.case = TRUE)))
})

test_that("a failed latent draw closes its own device and is reported as before", {
    skip_without_heatmap_pkgs()
    before <- grDevices::dev.list()
    msgs <- hm_run(hm_dir(), failing_draw)
    expect_identical(grDevices::dev.list(), before)
    expect_true(any(grepl("Latent space heatmap failed: drawing failed on purpose", msgs,
                          fixed = TRUE)))
    expect_false(any(grepl("DIABLO latent space heatmap saved", msgs, fixed = TRUE)))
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
