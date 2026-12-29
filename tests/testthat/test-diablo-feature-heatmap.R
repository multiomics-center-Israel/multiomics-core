# DIABLO feature heatmap (plot_diablo_feature_heatmap(),
# R/domain/multiomics/04_integration_diablo.R): a lipidomics layer has its own
# colour, the expression heatmap is the only one drawn, its sample labels and
# conditions follow the samples by ID, and its PNG device is closed even when
# drawing fails, without touching any other device.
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
hm_run <- function(dir, wrap, mae = hm_mae()) {
    testthat::local_mocked_bindings(draw = wrap, .package = "ComplexHeatmap")
    msgs <- character(0)
    withCallingHandlers(plot_diablo_feature_heatmap(mae, dir, hm_cfg),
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

# The Heatmap object handed to draw(), without drawing it.
hm_capture <- function(mae, dir = hm_dir(parent.frame())) {
    ht <- NULL
    hm_run(dir, function(object, ...) ht <<- object, mae)
    ht
}

hm_conditions <- function(ht) ht@top_annotation@anno_list$Condition@fun@var_env$value

test_that("sample labels, conditions and values stay together, whatever the order", {
    skip_without_heatmap_pkgs()
    mae <- hm_mae()
    truth <- stats::setNames(mae$condition, hm_ids)
    base <- hm_capture(mae)

    # Samples shuffled in colData, and in a different order in each layer.
    exps <- lapply(seq_along(hm_prefix), function(i) {
        x <- SummarizedExperiment::assay(mae[[i]], "expr")
        SummarizedExperiment::SummarizedExperiment(
            list(expr = x[, withr::with_seed(20 + i, sample(hm_ids))]))
    })
    names(exps) <- names(hm_prefix)
    shuffled_ids <- c("S6", "S1", "S8", "S3", "S2", "S7", "S5", "S4")
    shuffled <- hm_capture(MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(exps),
        colData = S4Vectors::DataFrame(condition = unname(truth[shuffled_ids]),
                                       row.names = shuffled_ids)))

    for (ht in list(base, shuffled)) {
        ids <- colnames(ht@matrix)
        expect_true(ht@column_names_param$show)
        expect_identical(as.character(ht@column_names_param$labels), ids)
        expect_identical(as.vector(hm_conditions(ht)), unname(truth[ids]))
        # Independent z-score of one feature per layer, by sample ID.
        for (i in seq_along(hm_prefix)) {
            f <- paste0(hm_prefix[[i]], 1)
            x <- SummarizedExperiment::assay(mae[[i]], "expr")[f, ids]
            expect_equal(ht@matrix[sprintf("[%s] %s", names(hm_prefix)[i], f), ],
                         (x - mean(x)) / stats::sd(x), info = f)
        }
    }
    expect_equal(shuffled@matrix[rownames(base@matrix), colnames(base@matrix)], base@matrix)
})

test_that("long sample IDs get the room they need", {
    skip_without_heatmap_pkgs()
    skip_if_not_installed("png")
    dims <- function(ids) {
        mae <- hm_mae()
        exps <- lapply(seq_along(hm_prefix), function(i) {
            x <- SummarizedExperiment::assay(mae[[i]], "expr")
            colnames(x) <- ids
            SummarizedExperiment::SummarizedExperiment(list(expr = x))
        })
        names(exps) <- names(hm_prefix)
        dir <- hm_dir()
        real_draw <- ComplexHeatmap::draw
        msgs <- hm_run(dir, function(...) real_draw(...), MultiAssayExperiment::MultiAssayExperiment(
            experiments = MultiAssayExperiment::ExperimentList(exps),
            colData = S4Vectors::DataFrame(condition = mae$condition, row.names = ids)))
        dim(png::readPNG(file.path(dir, "diablo_feature_heatmap.png")))[1:2]
    }
    long <- sprintf("SYNTH_a_very_long_sample_identifier_%02d", 1:8)
    # 150 dpi; the label's own width, measured by grid, is the height it needs.
    grDevices::pdf(NULL)
    needed <- grid::convertWidth(ComplexHeatmap::max_text_width(
        long, gp = grid::gpar(fontsize = 8)), "in", valueOnly = TRUE)
    grDevices::dev.off()
    expect_gte(dims(long)[1] - 8 * 150, needed * 150)
})

test_that("a gap in the open devices' numbers does not divert the drawing", {
    skip_without_heatmap_pkgs()
    for (i in 1:3) grDevices::pdf(NULL)
    mine <- utils::tail(grDevices::dev.list(), 3)
    withr::defer(for (d in intersect(mine, grDevices::dev.list())) grDevices::dev.off(d))
    grDevices::dev.off(mine[[1]])
    grDevices::dev.set(mine[[2]])
    others <- grDevices::dev.list()

    dir <- hm_dir()
    real_draw <- ComplexHeatmap::draw
    hm_run(dir, function(...) real_draw(...))
    expect_identical(grDevices::dev.list(), others)
    expect_identical(unname(grDevices::dev.cur()), unname(mine[[2]]))
    expect_gt(file.size(file.path(dir, "diablo_feature_heatmap.png")), 0)
})
