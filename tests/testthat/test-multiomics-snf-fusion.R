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
