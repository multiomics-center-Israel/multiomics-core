# SNF fuses every layer in one SNFtool::SNF() call (run_snf_integration(),
# R/domain/multiomics/05_integration_snf.R).
#
# References are built here, independently of the pipeline: each layer's
# affinity matrix from its own data with SNFtool (scale, Euclidean distance,
# affinityMatrix()), then SNFtool::SNF() called directly. All data are
# synthetic and seeded.

snf_ids <- sprintf("S%02d", 1:12)

# One features x samples layer: two groups of six samples, apart by `shift`.
snf_layer <- function(n_feat, seed, shift = 1.5) {
    withr::with_seed(seed, {
        m <- matrix(stats::rnorm(n_feat * 12), n_feat, 12,
                    dimnames = list(paste0("f", seed, "_", seq_len(n_feat)), snf_ids))
        m[, 7:12] <- m[, 7:12] + shift
        m
    })
}

# Layers l1..l4, each with its own feature count and seed.
snf_layers <- function() {
    list(l1 = snf_layer(30, 11), l2 = snf_layer(20, 12), l3 = snf_layer(25, 13, 1),
         l4 = snf_layer(15, 14, 0.8))
}

snf_mae <- function(layers) {
    MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(lapply(layers, function(m) {
            SummarizedExperiment::SummarizedExperiment(list(expr = m))
        })),
        colData = S4Vectors::DataFrame(condition = rep(c("A", "B"), each = 6),
                                       row.names = snf_ids))
}

snf_cfg <- function() {
    list(modes = list(multiomics = list(integration = list(
        snf = list(K = 5, alpha = 0.5, T = 10, n_clusters = 2)))))
}

# The affinity matrix of one layer, as SNF's input: samples x samples.
snf_affinity_ref <- function(m) {
    x <- scale(t(m), center = TRUE, scale = TRUE)
    SNFtool::affinityMatrix(as.matrix(stats::dist(x, method = "euclidean")),
                            K = 5, sigma = 0.5)
}

run_snf <- function(layers) suppressMessages(run_snf_integration(snf_mae(layers), snf_cfg()))

skip_without_snf <- function() {
    skip_if_not_installed("SNFtool")
    skip_if_not_installed("MultiAssayExperiment")
    skip_if_not_installed("cluster")
}


test_that("two and three layers fuse exactly as the explicit SNFtool call did", {
    skip_without_snf()
    all_layers <- snf_layers()
    for (n in 2:3) {
        layers <- all_layers[seq_len(n)]
        res <- run_snf(layers)
        # The call the two- and three-layer branches made before.
        ref <- SNFtool::SNF(unname(lapply(layers, snf_affinity_ref)), K = 5, t = 10)
        expect_identical(res$fused_network, ref, info = n)
        expect_identical(unname(res$clusters), SNFtool::spectralClustering(ref, K = 2), info = n)
        expect_identical(names(res$clusters), snf_ids, info = n)
    }
})

test_that("four layers fuse in one simultaneous SNFtool call, not pairwise", {
    skip_without_snf()
    layers <- snf_layers()
    res <- run_snf(layers)
    aff <- unname(lapply(layers, snf_affinity_ref))
    ref <- SNFtool::SNF(aff, K = 5, t = 10)
    expect_identical(res$fused_network, ref)
    expect_identical(unname(res$clusters), SNFtool::spectralClustering(ref, K = 2))

    # What the removed pairwise loop computed is a different network.
    pairwise <- aff[[1]]
    for (i in 2:4) pairwise <- SNFtool::SNF(list(pairwise, aff[[i]]), K = 5, t = 10)
    expect_false(isTRUE(all.equal(res$fused_network, pairwise)))
})

test_that("the fused network does not depend on the order of the layers", {
    skip_without_snf()
    layers <- snf_layers()
    base <- run_snf(layers)
    # Groups of the same partition, labelled in order of first appearance.
    partition <- function(cl) match(cl, unique(cl))
    for (ord in list(c(4, 3, 2, 1), c(2, 4, 1, 3), c(3, 1, 4, 2))) {
        res <- run_snf(layers[ord])
        expect_equal(res$fused_network, base$fused_network, tolerance = 1e-10,
                     info = paste(ord, collapse = ""))
        expect_identical(partition(res$clusters), partition(base$clusters),
                         info = paste(ord, collapse = ""))
    }
})

test_that("the SNF result keeps its fields", {
    skip_without_snf()
    res <- run_snf(snf_layers())
    expect_named(res, c("fused_network", "clusters", "silhouette", "silhouette_avg",
                        "affinity_list", "plots", "config"))
    expect_named(res$affinity_list, c("l1", "l2", "l3", "l4"))
    expect_identical(names(res$clusters), snf_ids)
})


# --- plots ---------------------------------------------------------------------------

# Runs SNF with plots; keeps the Heatmap object handed to ComplexHeatmap::draw()
# and the arguments of the barplot() that cluster draws the silhouette with.
snf_plotted <- function(mae, dir = withr::local_tempdir(.local_envir = parent.frame())) {
    seen <- list(dir = dir)
    loadNamespace("ComplexHeatmap")
    testthat::local_mocked_bindings(draw = function(object, ...) seen$ht <<- object,
                                    .package = "ComplexHeatmap")
    real_barplot <- graphics::barplot
    testthat::local_mocked_bindings(barplot = function(height, ...) {
        seen$bars <<- c(list(height = height), list(...))
        real_barplot(height, ...)
    }, .package = "cluster")
    seen$res <- suppressMessages(run_snf_integration(mae, snf_cfg(), dir))
    seen
}

snf_strip <- function(ht, name) {
    as.vector(ht@top_annotation@anno_list[[name]]@fun@var_env$value)
}

# Conditions that do not follow the two sample groups, and interleaved samples.
snf_mixed_mae <- function(ids = snf_ids) {
    ord <- c(7, 1, 9, 2, 12, 3, 8, 4, 10, 5, 11, 6)
    layers <- lapply(snf_layers()[1:3], function(m) {
        colnames(m) <- ids
        m[, ord]
    })
    MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(lapply(layers, function(m) {
            SummarizedExperiment::SummarizedExperiment(list(expr = m))
        })),
        colData = S4Vectors::DataFrame(condition = rep(c("B", "A", "A"), 4), row.names = ids[ord]))
}

skip_without_snf_plots <- function() {
    skip_without_snf()
    for (p in c("ComplexHeatmap", "circlize", "RColorBrewer", "scales")) skip_if_not_installed(p)
}

test_that("the network heatmap shows the fused affinities themselves, by sample ID", {
    skip_without_snf_plots()
    mae <- snf_mixed_mae()
    out <- snf_plotted(mae)
    ht <- out$ht
    expect_s4_class(ht, "Heatmap")
    ids <- colnames(ht@matrix)
    expect_identical(rownames(ht@matrix), ids)
    expect_setequal(ids, snf_ids)
    expect_identical(as.character(ht@row_names_param$labels), ids)
    expect_identical(as.character(ht@column_names_param$labels), ids)

    fused <- out$res$fused_network
    off <- row(fused) != col(fused)
    expect_identical(ht@matrix[off], fused[ids, ids][off])
    expect_true(all(is.na(diag(ht@matrix))))
    expect_identical(unname(diag(fused)), rep(0.5, 12))

    # The legend spans the drawn values, and says the diagonal is left out.
    at <- ht@matrix_legend_param$at
    expect_equal(range(at), range(fused[off]))
    expect_equal(as.numeric(ht@matrix_legend_param$labels), signif(at, 2))
    expect_match(ht@column_title, "self-affinity, excluded from the color scale")

    # Both strips belong to the sample below them; clusters are contiguous.
    truth <- stats::setNames(mae$condition, rownames(MultiAssayExperiment::colData(mae)))
    expect_identical(snf_strip(ht, "Condition"), unname(truth[ids]))
    expect_identical(snf_strip(ht, "Cluster"), as.character(out$res$clusters[ids]))
    expect_false(is.unsorted(out$res$clusters[ids]))
})

test_that("silhouette bars carry their sample's ID, width and cluster colour", {
    skip_without_snf_plots()
    out <- snf_plotted(snf_mixed_mae())
    bars <- out$bars
    ids <- bars$names.arg
    expect_setequal(ids, snf_ids)
    cl <- out$res$clusters
    width <- stats::setNames(out$res$silhouette[, "sil_width"], names(cl))
    expect_identical(unname(bars$height), unname(width[ids]))
    # One colour per cluster, and never the same for two.
    by_cluster <- tapply(bars$col, cl[ids], unique, simplify = FALSE)
    expect_identical(as.vector(lengths(by_cluster)), c(1L, 1L))
    expect_length(unique(unlist(by_cluster)), 2L)
})

test_that("cluster colours are not condition colours", {
    clusters <- snf_cluster_colors(c(2, 1, 3, 1))
    expect_named(clusters, c("1", "2", "3"))
    rgb <- grDevices::col2rgb(clusters)
    expect_true(all(rgb["red", ] == rgb["green", ] & rgb["green", ] == rgb["blue", ]))
    expect_length(intersect(clusters, scales::hue_pal()(8)), 0L)
})

test_that("drawing and the condition labels change no result, and the CSVs keep their columns", {
    skip_without_snf_plots()
    mae <- snf_mixed_mae()
    plain <- suppressMessages(run_snf_integration(mae, snf_cfg()))
    out <- snf_plotted(mae)
    other <- mae
    other$condition <- rev(other$condition)
    relabelled <- snf_plotted(other)
    for (f in c("fused_network", "clusters", "silhouette_avg", "affinity_list")) {
        expect_identical(out$res[[f]], plain[[f]], info = f)
        expect_identical(relabelled$res[[f]], plain[[f]], info = f)
    }
    expect_identical(out$res$silhouette[, ], plain$silhouette[, ])
    expect_identical(relabelled$ht@matrix, out$ht@matrix)

    suppressMessages(write_snf_results(out$res, out$dir))
    header <- function(f) names(utils::read.csv(file.path(out$dir, f), check.names = FALSE))
    expect_identical(header("snf_silhouette_scores.csv"), c("cluster", "sil_width"))
    expect_identical(header("snf_clusters.csv"), c("sample_id", "cluster"))
})

test_that("long sample IDs fit in both SNF images", {
    skip_without_snf_plots()
    skip_if_not_installed("png")
    long <- sprintf("SYNTH_a_very_long_sample_identifier_%02d", 1:12)
    size <- function(ids) {
        d <- withr::local_tempdir()
        suppressMessages(run_snf_integration(snf_mixed_mae(ids), snf_cfg(), d))
        vapply(c("snf_network_heatmap.png", "snf_silhouette.png"), function(f) {
            dim(png::readPNG(file.path(d, f)))[1:2]
        }, numeric(2))
    }
    # Room added for the longer IDs covers their own extra width at 8 pt, 120 dpi.
    grDevices::pdf(NULL)
    width_px <- function(x) 120 * grid::convertWidth(ComplexHeatmap::max_text_width(
        x, gp = grid::gpar(fontsize = 8)), "in", valueOnly = TRUE)
    extra <- width_px(long) - width_px(snf_ids)
    grDevices::dev.off()
    grown <- size(long) - size(snf_ids)
    expect_true(all(grown[, "snf_network_heatmap.png"] >= extra))
    expect_gte(grown[2, "snf_silhouette.png"], extra)
})

test_that("identical affinities still give a drawable colour scale", {
    skip_without_snf_plots()
    flat <- matrix(0.1, 3, 3, dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
    grDevices::pdf(NULL)
    withr::defer(grDevices::dev.off())
    expect_no_error(plot_snf_network_heatmap(flat, c(a = 1, b = 2, c = 1)))
})

test_that("other open devices are neither drawn on nor closed", {
    skip_without_snf_plots()
    # A gap in the device numbers, which ComplexHeatmap alone does not survive.
    for (i in 1:3) grDevices::pdf(NULL)
    mine <- utils::tail(grDevices::dev.list(), 3)
    withr::defer(for (d in intersect(mine, grDevices::dev.list())) grDevices::dev.off(d))
    grDevices::dev.off(mine[[1]])
    others <- grDevices::dev.list()
    dir <- withr::local_tempdir()
    suppressMessages(run_snf_integration(snf_mixed_mae(), snf_cfg(), dir))
    expect_identical(grDevices::dev.list(), others)
    expect_true(all(file.exists(file.path(dir, c("snf_network_heatmap.png",
                                                 "snf_silhouette.png")))))
})
