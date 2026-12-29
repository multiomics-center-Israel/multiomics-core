# The engines' result tables as the bundle-mode report shows them
# (08d_engine_results.R). All data are synthetic.

skip_if_not_installed("MultiAssayExperiment")
skip_if_not_installed("withr")

write_table <- function(x, dir, file, ...) utils::write.csv(x, file.path(dir, file), row.names = FALSE, ...)

test_that("only completed engines are read, whatever files are in the folders", {
    d <- withr::local_tempdir()
    dir.create(file.path(d, "snf"))
    write_table(data.frame(sample_id = "S1", cluster = 1), file.path(d, "snf"), "snf_clusters.csv")
    samples <- list(availability = data.frame(`Sample ID` = "S1", Condition = "A", check.names = FALSE))
    for (s in c("skipped", "failed", "not recorded")) {
        r <- data.frame(engine = "SNF", status = s, views = NA)
        expect_length(engine_result_tables(r, d, samples), 0)
    }
    r$status <- "ok"
    expect_identical(engine_result_tables(r, d, samples)$SNF$clusters$Condition, "A")
})

test_that("the tables hold the engines' own values, per canonical sample", {
    need_engines()
    x <- report_inputs(3)
    run <- run_engines(x)
    res <- facts_of(x, run)$results
    raw <- function(...) utils::read.csv(file.path(run, "integration", ...))

    v <- res$MOFA2$variance
    expect_identical(names(v), c("Factor", "Transcriptomics", "Proteomics", "Metabolomics"))
    expect_identical(v$Factor, paste0("Factor", 1:3))
    expect_equal(v$Proteomics, raw("mofa", "mofa_variance_explained.csv")$proteomics)
    expect_equal(res$MOFA2$scores$Factor2, raw("mofa", "mofa_factors.csv")$Factor2)
    expect_identical(res$MOFA2$scores$Condition, rep(c("Ctl", "Trt_x"), each = 5))

    s <- res$DIABLO$scores
    expect_identical(unique(s$`Omics layer`), c("Transcriptomics", "Proteomics", "Metabolomics"))
    expect_equal(s$comp1[s$`Omics layer` == "Proteomics"], raw("diablo", "diablo_scores_proteomics.csv")$comp1)
    # S01 and S06 each miss one layer.
    expect_identical(unique(s$`Sample ID`), sprintf("S%02d", c(2:5, 7:10)))
    # Rank is the row of the layer's file, as "#n" in the circos plot.
    l <- res$DIABLO$loadings
    l <- l[l$`Omics layer` == "Metabolomics" & l$Component == "comp1", ]
    top <- raw("diablo", "diablo_top_features_metabolomics.csv")
    expect_identical(l$`Feature ID`, top$feature[top$component == "comp1"])
    expect_identical(l$Rank, seq_len(nrow(l)))
    expect_false(is.unsorted(-abs(l$Loading)))

    cl <- res$SNF$clusters
    expect_equal(cl$`Silhouette width`, raw("snf", "snf_silhouette_scores.csv")$sil_width)
    expect_equal(sum(res$SNF$by_condition[-1]), nrow(cl))
    n <- res$SNF$by_condition
    expect_identical(n$`Cluster 1`[n$Condition == "Ctl"], sum(cl$Condition == "Ctl" & cl$Cluster == "1"))
})

test_that("silhouette widths belong to the sample they are shown for", {
    need_engines()
    # Recomputed from the fused network, by sample ID.
    run <- run_engines(report_inputs(2))
    dir <- file.path(run, "integration", "snf")
    cl <- snf_result_tables(dir, c(S02 = "Ctl"))$clusters
    net <- as.matrix(utils::read.csv(file.path(dir, "snf_fused_network.csv"), row.names = 1))
    ids <- rev(cl$`Sample ID`)
    sil <- cluster::silhouette(as.integer(cl$Cluster[match(ids, cl$`Sample ID`)]),
                               stats::as.dist(1 - net[ids, ids]))
    expect_equal(cl$`Silhouette width`[match(ids, cl$`Sample ID`)], unname(sil[, "sil_width"]),
                 tolerance = 1e-8)
})

test_that("widths that cannot be matched to samples are left out", {
    d <- withr::local_tempdir()
    write_table(data.frame(sample_id = c("007", "S2", "S3"), cluster = c(1, 2, 10)), d, "snf_clusters.csv")
    write_table(data.frame(cluster = c(2, 1, 10), sil_width = c(.1, .2, .3)), d, "snf_silhouette_scores.csv")
    r <- snf_result_tables(d, c("007" = "A", S2 = "B"))
    expect_identical(names(r$clusters), c("Sample ID", "Condition", "Cluster"))
    # IDs stay text; a sample without a condition is said to have none recorded.
    expect_identical(r$clusters$`Sample ID`[1], "007")
    expect_identical(r$clusters$Condition, c("A", "B", "Not recorded"))
    expect_identical(names(r$by_condition), c("Condition", "Cluster 1", "Cluster 2", "Cluster 10"))
})

test_that("long, repeated and missing names keep their full ID and name", {
    d <- withr::local_tempdir()
    long <- strrep("very long lipid name ", 5)
    write_table(data.frame(feature_id = c("a", "b", "c", "a"), weight = c(3, -2, 1, 5), abs_weight = 1,
                           factor = c("Factor1", "Factor1", "Factor1", "Factor2"), view = "lipidomics",
                           original_name = c(long, long, NA, long)), d, "mofa_top_features.csv")
    w <- mofa_result_tables(d, character(0))$weights
    expect_identical(w$`Feature ID`, c("a", "b", "c", "a"))
    expect_identical(w$Name, c(long, long, "c", long))
    expect_identical(w$Rank, c(1L, 2L, 3L, 1L))
    expect_identical(w$Weight, c(3, -2, 1, 5))
})

test_that("missing, empty and foreign files give no table instead of an error", {
    d <- withr::local_tempdir()
    expect_null(unlist(mofa_result_tables(d, character(0))))
    expect_null(unlist(diablo_result_tables(d, character(0), "proteomics")))
    file.create(file.path(d, "snf_clusters.csv"))
    writeLines("x,y\n1,2", file.path(d, "mofa_factors.csv"))
    expect_null(snf_result_tables(d, character(0))$clusters)
    expect_null(mofa_result_tables(d, character(0))$scores)
})

test_that("the comparison describes the methods and claims no result for an engine without one", {
    r <- data.frame(engine = c("MOFA2", "DIABLO", "SNF"), status = c("ok", "failed", "ok"),
                    sample_rule = c("union", "complete", "complete"), n_samples_used = c(10L, 8L, 8L))
    tab <- engine_comparison_table(r)
    expect_identical(tab$`Samples analysed`, c("Union (10)", "None (failed)", "Complete cases (8)"))
    expect_identical(tab$`Condition labels used in the fit`, c("No", "Yes", "No"))
})
