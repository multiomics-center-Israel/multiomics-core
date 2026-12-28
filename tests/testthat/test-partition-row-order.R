# Row order of the partition heatmaps.
#
# Features are assigned to clusters on group means; inside each cluster the rows
# follow a hierarchical clustering on the per-sample values (1 - Pearson
# correlation, Ward.D2). The combined
# heatmap (report, Shiny payload), the per-cluster heatmaps and the Excel
# Partition_Order must all show that one order. These tests read the order and
# the gaps from the drawn grobs, not from the arguments. All data is synthetic.

pro_meta <- function() {
    meta <- data.frame(
        SampleID  = sprintf("S%d", 1:9),
        Condition = rep(c("A", "B", "C"), each = 3),
        stringsAsFactors = FALSE
    )
    rownames(meta) <- meta$SampleID
    meta
}

# 24 features in three group-level patterns, with sample-level noise. The IDs
# are shuffled, so ID order says nothing about similarity.
pro_expr <- function() {
    withr::with_seed(11, {
        pattern <- rbind(c(0, 0, 4), c(0, 4, 0), c(4, 0, 0))[rep(1:3, each = 8), ]
        m <- 8 + pattern[, rep(1:3, each = 3)] + matrix(stats::rnorm(24 * 9), 24)
        dimnames(m) <- list(sample(sprintf("F%02d", 1:24)), pro_meta()$SampleID)
        m
    })
}

# Five clusters over pro_expr(): 1 has a constant row, 2 has identical profiles
# and tied distances, 3 is left with one row, 4 with none, 5 is plain.
pro_edge_case <- function() {
    m <- pro_expr()
    ids <- rownames(m)
    clusters <- stats::setNames(rep(c(1L, 2L, 3L, 4L, 5L), c(7, 7, 2, 2, 6)), ids)
    undrawable <- c(ids[3], ids[16], ids[17], ids[18])
    m[undrawable[1:3], ] <- 5
    m[undrawable[4], ] <- c(5, rep(NA, 8))
    # Unit steps at different samples: every pair is equally far apart.
    for (i in 1:4) m[ids[7 + i], ] <- replace(rep(1, 9), i, 2)
    m[ids[12], ] <- m[ids[8], ]
    m[ids[13], ] <- m[ids[8], ]
    list(m = m, clusters = clusters, undrawable = undrawable)
}

pro_cfg <- function(hierarchical = TRUE, partition = TRUE) {
    mode <- list(
        effects    = list(samples = "SampleID", color = "Condition"),
        de_table   = list(id_col = "FeatureID"),
        id_columns = list(gene_id = "gene_id", protein_id = "FeatureID"),
        de         = list(p_cutoff = 0.05, linear_fc_cutoff = 1.5,
                          condition_column = "Condition"),
        clustering = list(
            enabled = TRUE, group_col = "Condition",
            steps = list(
                hierarchical    = list(enabled = hierarchical),
                partition       = list(enabled = partition, algorithm = "hclust", k = 3),
                binary_patterns = list(enabled = FALSE)
            )
        )
    )
    # Metabolomics requires the QC keys; NULL states there are no QC samples.
    metab <- c(mode, list(qc = list(qc_flag_column = NULL, qc_flag_value = NULL)))
    list(modes = list(rna = mode, proteomics = mode, metabolomics = metab,
                      lipidomics = mode))
}

pro_modules <- function() {
    list(rna = mod_rnaseq_clustering, proteomics = mod_proteomics_clustering,
         metabolomics = mod_metabolomics_clustering,
         lipidomics = mod_lipidomics_clustering)
}

pro_run_module <- function(module, m, out_dir, cfg = pro_cfg()) {
    ids <- rownames(m)
    pre <- list(expr_raw = m, expr_filt = m, expr_work = m, expr_imp_single = m,
                meta = pro_meta(), row_data = data.frame(FeatureID = ids))
    de_res <- list(
        method = "limma", imputations = list(),
        summary_df = data.frame(FeatureID = ids, feature_id = ids,
                                pass_any_contrast = 1L),
        tables = list(B_vs_A = data.frame(FeatureID = ids, log2FoldChange = 3,
                                          pvalue = 1e-4, padj = 1e-3))
    )
    suppressMessages(module(pre, de_res, cfg, out_dir))
}

# The code under test is sourced, not packaged, so replacing a function means
# assigning into the environment it was sourced to.
pro_replace <- function(name, value, frame = parent.frame()) {
    env <- environment(plot_heatmap_core)
    old <- get(name, envir = env)
    assign(name, value, envir = env)
    withr::defer(assign(name, old, envir = env), envir = frame)
}

# Collects every heatmap that is written, by file name, without rendering it.
pro_capture_heatmaps <- function(frame = parent.frame()) {
    seen <- new.env()
    pro_replace("save_heatmap_to_file", function(pheatmap_obj, out_file, ...) {
        assign(basename(out_file), pheatmap_obj, envir = seen)
        invisible(out_file)
    }, frame)
    seen
}

pro_fix_clusters <- function(clusters, frame = parent.frame()) {
    pro_replace("perform_partition_clustering_effects", function(...) {
        list(clusters = clusters, k = length(unique(clusters)))
    }, frame)
}

pro_rect <- function(ph) {
    layout <- ph$gtable$layout
    ph$gtable$grobs[[which(layout$name == "matrix")]]$children[[1]]
}

drawn_rows <- function(ph) rownames(pro_rect(ph)$gp$fill)

# Rows followed by a gap: pheatmap adds 4 bigpts to the row spacing there.
drawn_gaps <- function(ph) {
    rect <- pro_rect(ph)
    n <- nrow(rect$gp$fill)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    y <- grid::convertY(rect$y[seq_len(n)], "bigpts", valueOnly = TRUE)
    step <- -diff(y)
    which(step - min(step) > 2)
}

combined_name <- "Partition_clustering_heatmap.png"
cluster_name <- function(ci) sprintf("Partition_clustering_heatmap_cluster%d.png", ci)

test_that("in every omics module the combined heatmap stacks the per-cluster heatmaps", {
    skip_if_not_installed("pheatmap")
    m <- pro_expr()
    for (omics in names(pro_modules())) {
        seen <- pro_capture_heatmaps()
        res <- pro_run_module(pro_modules()[[omics]], m, withr::local_tempdir())
        clusters <- res$objects$clusters
        expect_length(unique(clusters), 3)

        # Reference: pheatmap's own correlation distance and Ward.D2.
        reference <- unlist(lapply(1:3, function(ci) {
            ph <- pheatmap::pheatmap(m[names(clusters)[clusters == ci], ], scale = "row",
                                     clustering_distance_rows = "correlation",
                                     clustering_method = "ward.D2",
                                     cluster_cols = FALSE, silent = TRUE)
            ph$tree_row$labels[ph$tree_row$order]
        }))
        by_id <- names(clusters)[order(clusters, names(clusters))]
        expect_false(identical(reference, by_id))

        combined <- res$plots$partition_heatmap
        expect_identical(drawn_rows(combined), reference, info = omics)
        expect_identical(unlist(lapply(1:3, function(ci) drawn_rows(seen[[cluster_name(ci)]]))),
                         reference, info = omics)
        expect_equal(drawn_gaps(combined), unname(cumsum(table(clusters))[1:2]), info = omics)
        expect_identical(res$excel_order$partition_order, reference, info = omics)

        payload <- extract_shiny_clustering_keys(res)
        expect_identical(drawn_rows(list(gtable = payload$clust_heatmap_partition_fig)),
                         reference, info = omics)
        expect_identical(payload$clust_partition, clusters, info = omics)
    }
})

test_that("rows that cannot be drawn move neither the order nor the gaps, in every module", {
    skip_if_not_installed("pheatmap")
    x <- pro_edge_case()
    pro_fix_clusters(x$clusters)
    for (omics in names(pro_modules())) {
        seen <- pro_capture_heatmaps()
        res <- pro_run_module(pro_modules()[[omics]], x$m, withr::local_tempdir())
        combined <- seen[[combined_name]]
        rows <- drawn_rows(combined)

        expect_setequal(rows, setdiff(names(x$clusters), x$undrawable))
        # Drawn: 6 of 7, 7 of 7, 1 of 2, 0 of 2 and 6 of 6.
        expect_identical(unname(x$clusters[rows]), rep(c(1L, 2L, 3L, 5L), c(6, 7, 1, 6)),
                         info = omics)
        expect_equal(drawn_gaps(combined), c(6, 13, 14), info = omics)

        # Clusters 3 and 4 have fewer than two rows to draw.
        expect_setequal(ls(seen, pattern = "heatmap_cluster[0-9]"), cluster_name(c(1, 2, 5)))
        for (ci in c(1, 2, 5)) {
            expect_identical(drawn_rows(seen[[cluster_name(ci)]]),
                             rows[x$clusters[rows] == ci], info = paste(omics, ci))
        }

        # What is not drawn is still assigned.
        expect_identical(res$excel_order$partition_order, rows, info = omics)
        expect_identical(res$objects$clusters, x$clusters, info = omics)
        expect_identical(res$excel_order$partition_clusters, x$clusters, info = omics)
        expect_setequal(res$plots$pt_tbl$feature_id, names(x$clusters))
    }
})

test_that("rows are ordered by the shape of the profile, not by its Euclidean distance", {
    # Expected heights by hand: with 1 - Pearson correlation, "a" and "b" (the
    # same profile on another scale) are 0 apart and "c", the mirror of "a", is
    # 2 from both. Ward.D2 then joins c to {a, b} at sqrt((4 * 2^2 - 0) / 3).
    m <- rbind(a = c(1, 2, 3, 4), c = c(4, 3, 2, 1), b = c(10, 20, 30, 40))
    colnames(m) <- paste0("S", 1:4)
    tree <- build_partition_row_layout(m, c(a = 1L, c = 1L, b = 1L))$trees[["1"]]
    expect_identical(tree$method, "ward.D2")
    expect_equal(tree$height, c(0, sqrt(16 / 3)))
})

test_that("a missing value is left out of the correlation, not read as no correlation", {
    m <- rbind(a = c(1, 2, 3, 4, 5), b = c(2, 4, NA, 8, 10), c = c(5, 1, 4, 2, 3))
    colnames(m) <- paste0("S", 1:5)
    tree <- build_partition_row_layout(m, c(a = 1L, b = 1L, c = 1L))$trees[["1"]]
    # a and b agree on every sample they share.
    expect_equal(tree$height[1], 0)
    expect_setequal(tree$labels[-tree$merge[1, ]], c("a", "b"))
})

test_that("tied distances and identical profiles are drawn in one order", {
    skip_if_not_installed("pheatmap")
    x <- pro_edge_case()
    tied <- names(x$clusters)[x$clusters == 2]
    d <- signif(zapsmall(stats::as.dist(1 - stats::cor(t(x$m[tied, ])))), 8)
    expect_gt(sum(d == 0), 1)
    expect_gt(sum(duplicated(d[d > 0])), 1)

    # Whatever order the assignments arrive in, the two views agree.
    for (ids in list(tied, rev(tied), sort(tied))) {
        layout <- build_partition_row_layout(x$m, x$clusters[ids])
        seen <- pro_capture_heatmaps()
        save_per_cluster_heatmaps(x$m, x$clusters[ids], NULL, tempdir(), row_layout = layout)
        expect_identical(drawn_rows(seen[[cluster_name(2)]]), names(layout$clusters))
    }
})

test_that("feature-ID order is used only when the tree cannot be computed, and is logged", {
    skip_if_not_installed("pheatmap")
    m <- rbind(
        z = c(1, 2, NA, NA), a = c(NA, NA, 1, 3), k = c(1, 5, 2, 2), # z and a share no sample
        q = c(1, 2, 9, NA), b = c(9, 1, 2, 3), p = c(1, 2, 8, 1)     # missing, but comparable
    )
    colnames(m) <- paste0("S", 1:4)
    clusters <- c(z = 1L, a = 1L, k = 1L, q = 2L, b = 2L, p = 2L)

    msgs <- testthat::capture_messages(layout <- build_partition_row_layout(m, clusters))
    expect_length(msgs, 1)
    expect_match(msgs, "cluster 1 \\(3 features\\).*feature ID.*failed: .+")
    expect_named(layout$trees, "2")
    expect_identical(names(layout$clusters)[1:3], c("a", "k", "z"))
    expect_identical(names(layout$clusters)[4:6],
                     layout$trees[["2"]]$labels[layout$trees[["2"]]$order])

    # The individual heatmap of the cluster without a tree shows the same order.
    seen <- pro_capture_heatmaps()
    save_per_cluster_heatmaps(m, clusters, NULL, tempdir(), row_layout = layout)
    expect_identical(drawn_rows(seen[[cluster_name(1)]]), c("a", "k", "z"))
})

test_that("excluded rows are logged with their cluster and counts", {
    x <- pro_edge_case()
    msgs <- testthat::capture_messages(build_partition_row_layout(x$m, x$clusters))
    expect_length(msgs, 3)
    expect_match(msgs[1], "cluster 1: 1 of 7 features not drawn")
    expect_match(msgs[2], "cluster 3: 1 of 2 features not drawn")
    expect_match(msgs[3], "cluster 4: 2 of 2 features not drawn")
})

test_that("a layout with nothing to draw is empty rather than an error", {
    m <- matrix(5, 2, 3, dimnames = list(c("a", "b"), NULL))
    layout <- suppressMessages(build_partition_row_layout(m, c(a = 1L, b = 2L)))
    expect_length(layout$clusters, 0)
    expect_length(layout$gaps_row, 0)
    expect_identical(nrow(layout$annotation_row), 0L)
    expect_length(layout$trees, 0)
})

test_that("ten or more clusters are stacked in numeric order, each in one block", {
    skip_if_not_installed("pheatmap")
    m <- pro_expr()
    # Clusters 1 to 12, two features each and assigned out of order; 11 is
    # removed whole by the visualization filter.
    clusters <- stats::setNames(as.integer(c(12:1, 1:12)), rownames(m))
    m[names(clusters)[clusters == 11], ] <- 5
    layout <- suppressMessages(build_partition_row_layout(m, clusters))
    kept <- c(1:10, 12)

    expect_identical(rle(unname(layout$clusters))$values, as.integer(kept))
    expect_equal(layout$gaps_row, 2 * (1:10))
    expect_identical(levels(layout$annotation_row$Cluster), paste0("C", kept))
    expect_identical(names(layout$trees), as.character(kept))

    ph <- plot_heatmap_core(m[names(layout$clusters), ], cluster_rows = FALSE,
                            cluster_cols = FALSE, gaps_row = layout$gaps_row)
    expect_identical(drawn_rows(ph), names(layout$clusters))
    expect_equal(drawn_gaps(ph), 2 * (1:10))
})

# The Results sheet of the DE workbook, in the order of the features of `m`.
pro_excel <- function(m, excel_order) {
    ids <- rownames(m)
    res <- data.frame(Gene = ids, m, log2FC.B_vs_A = 3, linearFC.B_vs_A = 8,
                      pvalue.B_vs_A = 1e-4, padj.B_vs_A = 1e-3, upDown.B_vs_A = "up",
                      pass_any_contrast = 1L)
    out_dir <- withr::local_tempdir()
    suppressMessages(write_final_results_excels_legacy_generic(
        final_results = res, config = pro_cfg(), out_dir = out_dir, mode = "rna",
        id_col = "Gene", expr_for_de = m, with_cutoffs = FALSE,
        clustering_res = list(excel_order = excel_order)))
    f <- list.files(out_dir, pattern = "Final_results_DE", full.names = TRUE)
    sheet <- openxlsx::read.xlsx(f, startRow = 2) # row 1 holds the column groups
    sheet[match(ids, sheet$Gene), ]
}

test_that("Partition_Order is the row position in the combined heatmap, NA when not drawn", {
    skip_if_not_installed("pheatmap")
    skip_if_not_installed("openxlsx")
    x <- pro_edge_case()
    pro_fix_clusters(x$clusters)
    seen <- pro_capture_heatmaps()
    res <- pro_run_module(mod_rnaseq_clustering, x$m, withr::local_tempdir())
    rows <- drawn_rows(seen[[combined_name]])

    sheet <- pro_excel(x$m, res$excel_order)
    expect_equal(sheet$Partition_Cluster_ID, unname(x$clusters[sheet$Gene]))
    expect_equal(sheet$Partition_Order, match(sheet$Gene, rows))
    expect_setequal(sheet$Gene[is.na(sheet$Partition_Order)], x$undrawable)
})

test_that("a saved excel_order without partition_order keeps the earlier ranking", {
    skip_if_not_installed("openxlsx")
    m <- pro_expr()[1:4, ]
    ids <- rownames(m)
    sheet <- pro_excel(m, list(
        ordered_ids        = ids[c(4, 3, 2, 1)],
        partition_clusters = stats::setNames(c(2L, 1L, 2L, 1L), ids)
    ))
    # Cluster 1: fourth then second feature; cluster 2: third then first.
    expect_equal(sheet$Partition_Order, c(4, 2, 3, 1))
})

test_that("a partition-only run has the heatmap order but no Partition columns in the workbook", {
    skip_if_not_installed("pheatmap")
    skip_if_not_installed("openxlsx")
    m <- pro_expr()
    for (omics in names(pro_modules())) {
        seen <- pro_capture_heatmaps()
        res <- pro_run_module(pro_modules()[[omics]], m, withr::local_tempdir(),
                              pro_cfg(hierarchical = FALSE))
        expect_setequal(drawn_rows(seen[[combined_name]]), rownames(m))
        # excel_order is created by the hierarchical step only.
        expect_null(res$excel_order, info = omics)
    }
    # The workbook then ranks the features itself and says nothing of clusters.
    sheet <- pro_excel(m, NULL)
    expect_false(any(c("Partition_Cluster_ID", "Partition_Order") %in% names(sheet)))
    expect_false(anyNA(sheet$Hierarchical_Order))
})

# --- the Shiny payload ----------------------------------------------------------

test_that("the four on/off combinations of the two clusterings give the right payload keys", {
    skip_if_not_installed("pheatmap")
    m <- pro_expr()
    for (omics in names(pro_modules())) {
        run <- function(hierarchical, partition) {
            seen <- pro_capture_heatmaps()
            cfg <- pro_cfg(hierarchical, partition)
            mode <- cfg$modes[[omics]]
            # With k set, the hierarchical step also assigns clusters.
            mode$clustering$steps$hierarchical$k <- 2
            cfg$modes[[omics]] <- mode
            res <- pro_run_module(pro_modules()[[omics]], m, withr::local_tempdir(), cfg)
            list(keys = extract_shiny_clustering_keys(res), res = res,
                 rows = if (partition) drawn_rows(seen[[combined_name]]))
        }
        both      <- run(TRUE, TRUE)
        part_only <- run(FALSE, TRUE)
        hier_only <- run(TRUE, FALSE)
        neither   <- run(FALSE, FALSE)

        # The order does not depend on the hierarchical step.
        expect_identical(both$keys$clust_partition_order, both$rows, info = omics)
        expect_identical(part_only$keys$clust_partition_order, part_only$rows, info = omics)
        expect_identical(both$rows, part_only$rows, info = omics)
        expect_identical(both$res$excel_order$partition_order, both$rows, info = omics)
        expect_identical(both$keys$clust_partition, part_only$keys$clust_partition, info = omics)

        # clust_partition then holds the cut hierarchical tree: no heatmap to order.
        expect_length(unique(hier_only$keys$clust_partition), 2)
        expect_null(hier_only$keys$clust_partition_order, info = omics)
        expect_null(neither$keys$clust_partition, info = omics)
        expect_null(neither$keys$clust_partition_order, info = omics)
    }
})

test_that("in every builder the order applies to de_expr_norm, also where its values are filled", {
    skip_if_not_installed("pheatmap")
    x <- pro_edge_case()
    # Missing cells in drawn rows. RNA-seq and proteomics matrices are complete.
    with_na <- x$m
    drawn <- setdiff(rownames(with_na), x$undrawable)
    with_na[drawn[1:4], "S5"] <- NA
    complete <- x$m
    complete[is.na(complete)] <- 5
    pro_fix_clusters(x$clusters)

    builders <- list(rna = build_shiny_payload_rnaseq,
                     proteomics = build_shiny_payload_proteomics,
                     metabolomics = build_shiny_payload_metabolomics,
                     lipidomics = build_shiny_payload_lipidomics)
    for (omics in names(builders)) {
        m <- if (omics %in% c("rna", "proteomics")) complete else with_na
        seen <- pro_capture_heatmaps()
        res <- pro_run_module(pro_modules()[[omics]], m, withr::local_tempdir())
        ids <- rownames(m)
        args <- list(
            pre = list(expr_raw = m, expr_filt = m, expr_work = m, expr_imp_single = m,
                       meta = pro_meta(),
                       row_data = data.frame(FeatureID = ids, feature_id = ids, gene_id = ids,
                                             row.names = ids)),
            de_res = list(
                method = "limma",
                summary_df = data.frame(FeatureID = ids, feature_id = ids,
                                        pass_any_contrast = 1L),
                tables = list(B_vs_A = data.frame(FeatureID = ids, log2FoldChange = 3,
                                                  pvalue = 1e-4, padj = 1e-3))),
            clustering_res = res, config = pro_cfg())
        if (omics != "lipidomics") args$inputs <- list(contrasts = NULL)
        p <- suppressWarnings(suppressMessages(do.call(builders[[omics]], args)))

        row_order <- p$clust_partition_order
        shown <- p$de_expr_norm
        expect_identical(row_order, drawn_rows(seen[[combined_name]]), info = omics)
        expect_identical(p$clust_partition, x$clusters, info = omics)
        expect_length(find_partition_order_problems(row_order, p$clust_partition), 0)
        expect_true(all(row_order %in% rownames(shown)), info = omics)
        expect_setequal(setdiff(rownames(shown), row_order), x$undrawable)

        # The display fill changes values, not IDs, and the order was computed
        # before it. Every ordered row can still be scaled for display.
        expect_false(anyNA(shown), info = omics)
        expect_true(all(heatmap_drawable_rows(shown[row_order, ])), info = omics)
        observed <- !is.na(m[row_order, ])
        expect_equal(unname(shown[row_order, ][observed]), unname(m[row_order, ][observed]),
                     info = omics)
    }
})
