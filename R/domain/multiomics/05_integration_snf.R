#' Run SNF (Similarity Network Fusion) integration analysis
#'
#' SNF integrates multiple omics layers by fusing patient similarity networks.
#' It's an unsupervised method that identifies patient clusters.
#'
#' @param mae MultiAssayExperiment object with aligned samples
#' @param config Full config object
#' @param out_dir Output directory for plots
#' @param cond_colors Colour by condition, from
#'   \code{multiomics_condition_colors()}; NULL builds it from \code{mae}.
#' @return List with: fused_network, clusters, silhouette, plots
run_snf_integration <- function(mae, config, out_dir = NULL, cond_colors = NULL) {

    if (!requireNamespace("SNFtool", quietly = TRUE)) {
        stop(
            "Package 'SNFtool' is required for SNF integration. ",
            "Install with: install.packages('SNFtool')",
            call. = FALSE
        )
    }

    cfg <- config$modes$multiomics$integration$snf %||% list()
    K <- cfg$K %||% 20              # Number of neighbors
    alpha <- cfg$alpha %||% 0.5     # Hyperparameter (0-1)
    T <- cfg$T %||% 20              # Number of iterations
    n_clusters <- cfg$n_clusters %||% 2

    # Cap K at n_samples - 1 (SNFtool requires K < n_samples)
    n_samples <- ncol(mae[[1]])
    if (K >= n_samples) {
        K <- max(2, n_samples - 1)
        message(sprintf("  SNF: K reduced to %d (n_samples = %d)", K, n_samples))
    }

    message("Running SNF integration...")

    # Extract data from MAE (transpose to samples x features)
    omics <- names(mae@ExperimentList)
    data_list <- lapply(omics, function(om) {
        expr_mat <- tryCatch(
            SummarizedExperiment::assay(mae[[om]], "expr"),
            error = function(e) {
                avail <- SummarizedExperiment::assayNames(mae[[om]])
                if (length(avail) > 0) {
                    message("  SNF: '", om, "' has no 'expr' assay, using '", avail[1], "'")
                    SummarizedExperiment::assay(mae[[om]], avail[1])
                } else {
                    stop("No assays available for ", om)
                }
            }
        )
        t(expr_mat)
    })
    names(data_list) <- omics

    # Standardize each omics layer (mean=0, sd=1)
    data_list <- lapply(data_list, function(x) {
        scale(x, center = TRUE, scale = TRUE)
    })

    # Build distance matrices (Euclidean)
    dist_list <- lapply(data_list, function(x) {
        as.matrix(dist(x, method = "euclidean"))
    })

    # Convert distance matrices to affinity matrices (patient similarity networks)
    affinity_list <- lapply(dist_list, function(dist_mat) {
        SNFtool::affinityMatrix(dist_mat, K = K, sigma = alpha)
    })

    # Fuse networks using SNF
    if (length(affinity_list) < 2) {
        stop("SNF requires at least 2 omics layers")
    }

    # All layers in one call, whatever their number: SNF diffuses each network
    # through the others simultaneously. Fusing them pairwise instead would
    # depend on the layer order and weight the later layers more.
    fused_network <- tryCatch({
        SNFtool::SNF(affinity_list, K = K, t = T)
    }, error = function(e) {
        stop("SNF fusion failed: ", e$message, call. = FALSE)
    })

    # Spectral clustering on fused network
    clusters <- SNFtool::spectralClustering(fused_network, K = n_clusters)
    names(clusters) <- rownames(data_list[[1]])

    # Compute silhouette score for cluster quality
    fused_dist <- as.dist(1 - fused_network)
    sil <- cluster::silhouette(clusters, fused_dist)
    sil_avg <- mean(sil[, "sil_width"])

    message(sprintf(
        "SNF integration complete: %d clusters, silhouette = %.3f",
        n_clusters, sil_avg
    ))

    # Generate plots
    plots <- list()
    if (!is.null(out_dir)) {
        dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

        # Heatmap of fused network
        plots$network_heatmap <- file.path(out_dir, "snf_network_heatmap.png")
        n <- length(clusters)
        labels_in <- label_width_inches(names(clusters), 8)
        png(plots$network_heatmap, width = max(5, n * 0.14) + labels_in + 2.5,
            height = max(5, n * 0.14) + labels_in + 1.2, units = "in", res = 120)
        tryCatch({
            plot_snf_network_heatmap(
                fused_network, clusters,
                conditions = multiomics_sample_conditions(mae, config),
                cond_colors = cond_colors %||% multiomics_condition_colors(mae, config))
        }, error = function(e) {
            plot.new()
            text(0.5, 0.5, paste("Heatmap failed:", e$message), cex = 1.2)
        })
        dev.off()

        # Silhouette plot
        plots$silhouette_plot <- file.path(out_dir, "snf_silhouette.png")
        png(plots$silhouette_plot, width = 6 + labels_in, height = max(5, 2 + n * 0.16),
            units = "in", res = 120)
        tryCatch({
            plot_snf_silhouette(sil, names(clusters), sil_avg)
        }, error = function(e) {
            plot.new()
            text(0.5, 0.5, paste("Silhouette plot failed:", e$message), cex = 1.2)
        })
        dev.off()

        message("  SNF plots saved to: ", out_dir)
    }

    list(
        fused_network = fused_network,
        clusters = clusters,
        silhouette = sil,
        silhouette_avg = sil_avg,
        affinity_list = affinity_list,
        plots = plots,
        config = cfg
    )
}


#' Greys for the SNF clusters
#'
#' Clusters are found without the condition labels, so they never share the
#' hues that stand for conditions.
#'
#' @param clusters Integer cluster per sample.
#' @return Named character vector, grey by cluster number.
snf_cluster_colors <- function(clusters) {
    k <- sort(unique(as.integer(clusters)))
    stats::setNames(grDevices::gray.colors(length(k), start = 0.25, end = 0.8), k)
}


#' Draw the fused network as a heatmap of its own affinities
#'
#' Samples are ordered by cluster, and by input order within one. The
#' off-diagonal values are drawn as SNF returned them, unlike
#' \code{SNFtool::displayClustersWithHeatmap()}, which normalises a copy. The
#' diagonal is greyed out: SNF sets every self-affinity to 0.5, far above the
#' others, which would leave them one colour.
#'
#' @param fused_network Samples x samples affinity matrix with sample IDs as
#'   dimnames.
#' @param clusters Cluster per sample, named by sample ID.
#' @param conditions Condition per sample, named by sample ID, or NULL. Shown
#'   as an annotation only.
#' @param cond_colors Colour by condition, from
#'   \code{multiomics_condition_colors()}.
#' @return Invisibly, the drawn ComplexHeatmap object.
plot_snf_network_heatmap <- function(fused_network, clusters, conditions = NULL,
                                     cond_colors = NULL) {
    ids <- names(clusters)[order(clusters)]
    shown <- fused_network[ids, ids]
    diag(shown) <- NA
    limits <- range(shown, na.rm = TRUE)
    # Colour breaks must differ, also when every affinity is the same.
    if (diff(limits) == 0) limits <- limits + c(-1, 1) * max(abs(limits[1]), 1) * 1e-3

    annotation <- data.frame(Cluster = as.character(clusters[ids]))
    colors <- list(Cluster = snf_cluster_colors(clusters))
    if (!is.null(cond_colors)) {
        annotation <- cbind(Condition = unname(conditions[ids]), annotation)
        colors$Condition <- cond_colors
    }
    label_gp <- grid::gpar(fontsize = 8)
    label_room <- ComplexHeatmap::max_text_width(ids, gp = label_gp)
    ticks <- seq(limits[1], limits[2], length.out = 5)

    ht <- ComplexHeatmap::Heatmap(
        shown,
        name = "Fused affinity",
        col = circlize::colorRamp2(seq(limits[1], limits[2], length.out = 9),
                                   RColorBrewer::brewer.pal(9, "YlOrRd")),
        na_col = "grey90",
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        row_names_gp = label_gp,
        column_names_gp = label_gp,
        row_names_max_width = label_room,
        column_names_max_height = label_room,
        top_annotation = ComplexHeatmap::HeatmapAnnotation(
            df = annotation, col = colors, annotation_name_gp = label_gp),
        column_title = paste0("SNF fused network\n",
                              "(grey diagonal: self-affinity, excluded from the color scale)"),
        column_title_gp = grid::gpar(fontsize = 10),
        heatmap_legend_param = list(at = ticks, labels = signif(ticks, 2))
    )
    invisible(ComplexHeatmap::draw(ht, merge_legend = TRUE))
}


#' Draw the silhouette of the SNF clusters with sample IDs
#'
#' Labels a copy: naming the result's own rows would add a column to
#' snf_silhouette_scores.csv.
#'
#' @param sil Silhouette object, rows in the order of \code{sample_ids}.
#' @param sample_ids Sample ID per row.
#' @param sil_avg Average silhouette width, for the title.
#' @return Invisibly, NULL.
plot_snf_silhouette <- function(sil, sample_ids, sil_avg) {
    rownames(sil) <- sample_ids
    # plot() sorts the bars but takes one colour per bar as already sorted.
    sil <- cluster::sortSilhouette(sil)
    bar_colors <- unname(snf_cluster_colors(sil[, "cluster"])[as.character(sil[, "cluster"])])
    graphics::par(mai = c(1, label_width_inches(sample_ids, 8) + 0.4, 0.8, 0.4))
    plot(sil, col = bar_colors, border = NA, nmax.lab = Inf,
         max.strlen = max(nchar(sample_ids)), cex.names = 8 / graphics::par("ps"),
         main = sprintf("SNF Clusters (avg silhouette = %.3f)", sil_avg))
    invisible(NULL)
}


#' Estimate optimal number of clusters for SNF
#'
#' Uses eigengap heuristic from SNFtool to suggest optimal cluster count.
#'
#' @param fused_network Fused similarity network from SNF
#' @param K_range Range of cluster numbers to test
#' @return List with: K_opt, eigengaps
estimate_snf_clusters <- function(fused_network, K_range = 2:10) {

    if (!requireNamespace("SNFtool", quietly = TRUE)) {
        stop("Package 'SNFtool' is required")
    }

    K_opt <- SNFtool::estimateNumberOfClustersGivenGraph(fused_network, K_range)

    list(
        K_opt = K_opt[[1]],  # First estimate
        K_range = K_range
    )
}


#' Write SNF results to CSV
#'
#' @param snf_results Output from run_snf_integration()
#' @param out_dir Output directory
write_snf_results <- function(snf_results, out_dir) {

    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    # Cluster assignments
    clusters_df <- data.frame(
        sample_id = names(snf_results$clusters),
        cluster = snf_results$clusters,
        row.names = NULL,
        stringsAsFactors = FALSE
    )
    write.csv(clusters_df, file.path(out_dir, "snf_clusters.csv"), row.names = FALSE)

    # Silhouette scores
    sil_df <- as.data.frame(snf_results$silhouette[, c("cluster", "sil_width")])
    sil_df$sample_id <- rownames(snf_results$silhouette)
    write.csv(sil_df, file.path(out_dir, "snf_silhouette_scores.csv"), row.names = FALSE)

    # Fused network (adjacency matrix)
    write.csv(snf_results$fused_network, file.path(out_dir, "snf_fused_network.csv"),
              row.names = TRUE)

    message("SNF results written to: ", out_dir)

    invisible(NULL)
}
