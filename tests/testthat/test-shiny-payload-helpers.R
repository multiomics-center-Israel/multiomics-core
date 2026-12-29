# tests/testthat/test-shiny-payload-helpers.R
#
# The shared payload helpers of R/core/07_shiny_contract.R reproduce, on the
# same inputs, what build_shiny_payload_metabolomics() computes inline for
# de_final_table, the clust_* keys and the display fill of expr_norm. The
# metabolomics builder is the reference: it is not changed and does not call
# the helpers. All fixtures are synthetic and deterministic.

helper_fixture <- function(pass = c(1L, 1L, 0L, 0L, 1L)) {
    samples <- paste0("s", 1:6)
    feats   <- paste0("F", 1:5)
    mat <- matrix(as.numeric(1:30), nrow = 5, ncol = 6,
                  dimnames = list(feats, samples))
    meta <- data.frame(sample_id = samples, grp = rep(c("A", "B"), 3),
                       row.names = samples, stringsAsFactors = FALSE)
    row_data <- data.frame(feature_id = feats, original_id = paste0("orig", 1:5),
                           row.names = feats, stringsAsFactors = FALSE)
    pre <- list(expr_raw = mat, expr_filt = mat, expr_work = mat,
                meta = meta, row_data = row_data)
    summary_df <- data.frame(
        feature_id        = feats,
        linearFC.A_vs_B   = c(2, -2, 1.1, -1.2, 3),
        pvalue.A_vs_B     = c(0.001, 0.001, 0.5, 0.6, 0.002),
        padj.A_vs_B       = c(0.01, 0.01, 0.6, 0.7, 0.02),
        pass.A_vs_B       = pass,
        pass_any_contrast = pass,
        stringsAsFactors  = FALSE)
    de_res <- list(summary_df = summary_df,
                   de_tables  = list(A_vs_B = data.frame(feature_id = feats)))
    inputs <- list(contrasts = data.frame(Contrast_name = "A_vs_B",
                                          stringsAsFactors = FALSE))
    config <- list(modes = list(metabolomics = list(
        de            = list(padj_cutoff = 0.05, linear_fc_cutoff = 1.5),
        preprocessing = list(chosen_norm = "pqn", transform = "log2", scaling = "none"),
        effects       = list(samples = "sample_id", color = "grp"),
        excel         = list(group_cv = FALSE))))

    # Stand-ins for pheatmap objects: lists that carry a gtable.
    fake_heatmap <- function(tag) structure(list(gtable = paste0("gtable-", tag)),
                                            class = "pheatmap")
    clustering_res <- list(
        excel_order = list(
            ordered_ids = c("F5", "F1", "F2"),
            zscore_mat  = matrix(c(0.5, -0.5, 1), nrow = 3, ncol = 6,
                                 dimnames = list(c("F1", "F2", "F5"),
                                                 paste0(samples, ".zscore")))),
        objects = list(
            hm_hier_de          = list(pheatmap = fake_heatmap("hier"), mat = matrix(0)),
            patterns            = data.frame(pattern = "p1"),
            patterns_list       = c("010", "101"),
            heatmaps_by_pattern = list(`010` = fake_heatmap("010")),
            clusters            = c(F1 = 1L, F2 = 2L, F5 = 1L),
            partition_order     = c("F5", "F1", "F2")),
        plots = list(partition_heatmap = fake_heatmap("partition")))

    list(pre = pre, de_res = de_res, inputs = inputs, config = config,
         clustering_res = clustering_res)
}

metab_reference <- function(fx, clustering_res = fx$clustering_res) {
    suppressMessages(suppressWarnings(build_shiny_payload_metabolomics(
        pre = fx$pre, de_res = fx$de_res, inputs = fx$inputs, config = fx$config,
        clustering_res = clustering_res, include_legacy = FALSE)))
}

final_results_of <- function(fx) {
    build_final_results_metabolomics(
        pre = fx$pre, summary_df = fx$de_res$summary_df,
        contrast_labels = names(fx$de_res$de_tables), row_data = fx$pre$row_data,
        feature_id_col = "feature_id", cv_contrasts_df = fx$inputs$contrasts,
        config = fx$config)
}

clust_keys <- c("clust_partition", "clust_partition_order", "clust_patterns", "clust_patterns_list",
                "clust_heatmap_hier", "clust_heatmaps_by_pattern",
                "clust_heatmap_partition", "clust_heatmap_partition_fig",
                "clust_heatmap_hier_fig")


# --- build_shiny_de_final_table() ---------------------------------------------

test_that("de_final_table matches the metabolomics builder, with and without a clustering order", {
    fx <- helper_fixture()
    fr <- final_results_of(fx)
    expect_identical(build_shiny_de_final_table(fr, "feature_id", fx$clustering_res),
                     metab_reference(fx)$de_final_table)
    expect_identical(build_shiny_de_final_table(fr, "feature_id", NULL),
                     metab_reference(fx, clustering_res = NULL)$de_final_table)
})

test_that("de_final_table keeps DE rows only, drops helper columns, adds order and z-scores", {
    fx <- helper_fixture()
    de <- build_shiny_de_final_table(final_results_of(fx), "feature_id", fx$clustering_res)
    expect_identical(de$feature_id, c("F1", "F2", "F5"))
    expect_false("pass_any_contrast" %in% names(de))
    expect_false(any(startsWith(names(de), "manual_cutoffs")))
    expect_identical(setNames(de$order, de$feature_id), c(F1 = 2L, F2 = 3L, F5 = 1L))
    expect_true(all(paste0("s", 1:6, ".zscore") %in% names(de)))
})

test_that("de_final_table is zero rows when nothing passes and NULL without a pass flag", {
    fx <- helper_fixture(pass = rep(0L, 5))
    fr <- final_results_of(fx)
    de <- build_shiny_de_final_table(fr, "feature_id", fx$clustering_res)
    expect_s3_class(de, "data.frame")
    expect_identical(nrow(de), 0L)
    expect_identical(de, metab_reference(fx)$de_final_table)

    expect_null(build_shiny_de_final_table(NULL))
    expect_null(build_shiny_de_final_table(fr[, setdiff(names(fr), "pass_any_contrast")]))
})

test_that("de_final_table names the missing ID column instead of failing obscurely", {
    fr <- final_results_of(helper_fixture())
    expect_error(build_shiny_de_final_table(fr, id_col = "FeatureID"), "FeatureID")
})


# --- extract_shiny_clustering_keys() ------------------------------------------

test_that("the clust_* keys match the metabolomics builder", {
    fx <- helper_fixture()
    ref  <- metab_reference(fx)
    keys <- extract_shiny_clustering_keys(fx$clustering_res)
    expect_identical(names(keys), clust_keys)
    for (k in clust_keys) expect_identical(keys[[k]], ref[[k]], info = k)
    # The fixture fills every key, so the comparison is not between NULLs.
    expect_false(any(vapply(keys, is.null, logical(1))))
})

test_that("without clustering every clust_* key is present and NULL, as in the builder", {
    fx  <- helper_fixture()
    ref <- metab_reference(fx, clustering_res = NULL)
    keys <- extract_shiny_clustering_keys(NULL)
    expect_identical(names(keys), clust_keys)
    expect_true(all(vapply(keys, is.null, logical(1))))
    for (k in clust_keys) expect_null(ref[[k]], info = k)

    # A disabled clustering module returns empty objects: same answer.
    empty <- list(plots = list(), files = character(0), excel_order = NULL, objects = list())
    expect_true(all(vapply(extract_shiny_clustering_keys(empty), is.null, logical(1))))
})

test_that("the hierarchical heatmap falls back to plots, and patterns_list follows patterns", {
    fx <- helper_fixture()
    cl <- fx$clustering_res
    cl$plots$hm_hier_de <- cl$objects$hm_hier_de
    cl$objects$hm_hier_de <- NULL
    # The clustering modules keep the key with a NULL value when no pattern ran.
    cl$objects["patterns"] <- list(NULL)
    keys <- extract_shiny_clustering_keys(cl)
    ref  <- metab_reference(fx, clustering_res = cl)
    for (k in clust_keys) expect_identical(keys[[k]], ref[[k]], info = k)
    expect_identical(keys$clust_heatmap_hier_fig, "gtable-hier")
    expect_null(keys$clust_patterns_list)

    # A missing patterns element is not read from patterns_list.
    cl$objects$patterns <- NULL
    expect_null(extract_shiny_clustering_keys(cl)$clust_patterns)
    expect_null(extract_shiny_clustering_keys(cl)$clust_patterns_list)
})

test_that("keys assigned with [<- stay present in a payload when NULL", {
    payload <- list(a = 1)
    keys <- extract_shiny_clustering_keys(NULL)
    payload[names(keys)] <- keys
    expect_true(all(clust_keys %in% names(payload)))
})


# --- fill_shiny_display_na() ------------------------------------------------

test_that("the display fill matches the metabolomics expr_norm and records every filled cell", {
    fx  <- helper_fixture()
    mat <- fx$pre$expr_work
    mat["F2", c("s1", "s4")] <- NA
    mat["F4", ] <- NA                  # nothing observed: filled with 0
    fx$pre$expr_work <- mat
    res <- fill_shiny_display_na(mat)

    expect_false(anyNA(res$mat))
    expect_identical(res$mat, metab_reference(fx)$expr_norm)
    expect_identical(res$mat["F2", c("s1", "s4")],
                     rep(stats::median(mat["F2", ], na.rm = TRUE), 2) |>
                         stats::setNames(c("s1", "s4")))
    expect_true(all(res$mat["F4", ] == 0))

    filled <- paste(res$filled$feature_id, res$filled$sample_id)
    na_cells <- which(is.na(mat), arr.ind = TRUE)
    expect_setequal(filled, paste(rownames(mat)[na_cells[, 1]], colnames(mat)[na_cells[, 2]]))
    # Observed values are never touched.
    expect_identical(res$mat[!is.na(mat)], mat[!is.na(mat)])
})

test_that("a matrix without NA comes back unchanged, with no filled cell", {
    mat <- helper_fixture()$pre$expr_work
    res <- fill_shiny_display_na(mat)
    expect_identical(res$mat, mat)
    expect_identical(nrow(res$filled), 0L)
    expect_identical(names(res$filled), c("feature_id", "sample_id"))
    expect_null(fill_shiny_display_na(NULL)$mat)
})

test_that("the display fill refuses a matrix without names", {
    expect_error(fill_shiny_display_na(matrix(c(1, NA), 1)), "names")
})
