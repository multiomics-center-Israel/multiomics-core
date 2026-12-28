# tests/testthat/test-shiny-contract-keys.R
#
# Canonical payload keys must stay present (as NULL) in every omics builder
# even when the value to store is NULL: `payload$key <- NULL` would delete the
# key from the list, so the builders use `payload["key"] <- list(value)`.
# Also pins that contrasts, clust_patterns_list and clust_heatmap_partition_fig
# are registered in the contract. Fixtures are synthetic and deterministic.

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

build_min_payload <- function(omics, pca_res = NULL, clustering_res = NULL,
                              contrasts = NULL) {
    samples <- paste0("s", 1:4)
    feats   <- paste0("f", 1:6)
    mat <- matrix(as.numeric(1:24), nrow = 6, ncol = 4,
                  dimnames = list(feats, samples))
    meta <- data.frame(sample_id = samples, grp = c("A", "A", "B", "B"),
                       row.names = samples, stringsAsFactors = FALSE)
    inputs <- list(contrasts = contrasts)

    switch(omics,
        rnaseq = {
            pre <- list(expr_filt = mat, expr_work = mat, meta = meta,
                        row_data = data.frame(gene_id = feats,
                                              stringsAsFactors = FALSE))
            config <- list(modes = list(rna = list(
                de = list(padj_cutoff = 0.05, linear_fc_cutoff = 1.5),
                normalization = list(method = "TMMlogCPM"),
                effects = list(color = list("grp")),
                id_columns = list(gene_id = "gene_id"))))
            quiet(build_shiny_payload_rnaseq(
                pre = pre, inputs = inputs, config = config,
                pca_res = pca_res, clustering_res = clustering_res))
        },
        proteomics = {
            pre <- list(expr_filt = mat, expr_imp_single = mat, meta = meta,
                        row_data = data.frame(protein_id = feats,
                                              stringsAsFactors = FALSE))
            config <- list(modes = list(proteomics = list(
                de = list(padj_cutoff = 0.05, linear_fc_cutoff = 1.5),
                normalization = list(method = "none"),
                effects = list(color = list("grp")),
                id_columns = list(protein_id = "protein_id"))))
            quiet(build_shiny_payload_proteomics(
                pre = pre, inputs = inputs, config = config,
                pca_res = pca_res, clustering_res = clustering_res))
        },
        metabolomics = {
            rd <- data.frame(feature_id = feats, row.names = feats,
                             stringsAsFactors = FALSE)
            pre <- list(expr_raw = mat, expr_filt = mat, expr_work = mat,
                        meta = meta, row_data = rd)
            config <- list(modes = list(metabolomics = list(
                de = list(padj_cutoff = 0.05, linear_fc_cutoff = 1.5),
                preprocessing = list(chosen_norm = "pqn", transform = "log2",
                                     scaling = "none"),
                effects = list(samples = "sample_id", color = "grp"))))
            quiet(build_shiny_payload_metabolomics(
                pre = pre, inputs = inputs, config = config,
                pca_res = pca_res, clustering_res = clustering_res,
                include_legacy = FALSE))
        }
    )
}

omics_types <- c("rnaseq", "proteomics", "metabolomics")

# Lipidomics takes its contrasts from the config and its QC views from its own
# target, not from `inputs` and `pca_res`, so it is checked on its own here.
test_that("the lipidomics builder keeps every canonical key present when optional inputs are absent", {
    samples <- paste0("s", 1:4)
    feats   <- paste0("f", 1:6)
    mat <- matrix(as.numeric(1:24), nrow = 6, ncol = 4, dimnames = list(feats, samples))
    pre <- list(expr_filt = mat, expr_work = mat,
                meta = data.frame(sample_id = samples, grp = c("A", "A", "B", "B"),
                                  stringsAsFactors = FALSE),
                row_data = data.frame(feature_id = feats, stringsAsFactors = FALSE),
                info = list(normalization = list(sample_norm = "none", transform = "log2",
                                                 scaling = "none")))
    config <- list(modes = list(lipidomics = list(
        effects = list(samples = "sample_id", color = "grp"),
        de = list(p_cutoff = 0.05, linear_fc_cutoff = 1.5))))
    p <- quiet(build_shiny_payload_lipidomics(pre = pre, config = config))

    expect_identical(p$payload_source, "lipidomics")
    expect_true(all(get_canonical_keys() %in% names(p)))
    expect_null(p$contrasts)
    expect_null(p$clust_patterns_list)
    expect_error(init_shiny_payload("lipidomics"), NA)
})

test_that("contrasts, clust_patterns_list and clust_heatmap_partition_fig are registered and optional", {
    new_keys <- c("contrasts", "clust_patterns_list", "clust_heatmap_partition_fig")
    expect_true(all(new_keys %in% get_canonical_keys()))
    expect_false(any(new_keys %in% get_required_keys()))
    expect_true(all(new_keys %in% names(init_shiny_payload("rnaseq"))))
})

test_that("every builder keeps every canonical key present when optional inputs are absent", {
    for (omics in omics_types) {
        p <- build_min_payload(omics)
        expect_true(all(get_canonical_keys() %in% names(p)), info = omics)
        expect_null(p$contrasts)
    }
})

test_that("canonical keys stay present when pca/clustering results carry none of the optional objects", {
    pca_res        <- list(plots = list())
    clustering_res <- list(objects = list(patterns = data.frame(pattern = "p1")))

    for (omics in omics_types) {
        p <- build_min_payload(omics, pca_res = pca_res,
                               clustering_res = clustering_res)
        expect_true(all(get_canonical_keys() %in% names(p)), info = omics)
        expect_null(p$clust_patterns_list)
    }
})

test_that("contrasts, clust_patterns_list and clust_heatmap_partition_fig are carried through", {
    contrasts      <- data.frame(Contrast_name = "A_vs_B", stringsAsFactors = FALSE)
    clustering_res <- list(
        objects = list(patterns      = data.frame(pattern = "p1"),
                       patterns_list = c("010", "101")),
        plots   = list(partition_heatmap = list(gtable = "G"))
    )

    for (omics in omics_types) {
        p <- build_min_payload(omics, clustering_res = clustering_res,
                               contrasts = contrasts)
        expect_identical(p$contrasts, contrasts, info = omics)
        expect_identical(p$clust_patterns_list, c("010", "101"), info = omics)
        expect_identical(p$clust_heatmap_partition_fig, "G", info = omics)
    }
})

# --- clust_partition_order ------------------------------------------------------

test_that("clust_partition_order is optional and carried through beside clust_partition", {
    expect_true("clust_partition_order" %in% get_optional_keys())
    clusters <- c(f1 = 2L, f2 = 1L, f3 = 1L, f4 = 2L)
    # f4 was not drawn.
    cl <- list(objects = list(clusters = clusters, partition_order = c("f3", "f2", "f1")))
    for (omics in omics_types) {
        p <- build_min_payload(omics, clustering_res = cl)
        expect_identical(p$clust_partition_order, c("f3", "f2", "f1"), info = omics)
        expect_identical(p$clust_partition, clusters, info = omics)

        # A clustering result saved before the order existed: present and NULL.
        cl_old <- list(objects = list(clusters = clusters))
        p <- build_min_payload(omics, clustering_res = cl_old)
        expect_true("clust_partition_order" %in% names(p), info = omics)
        expect_null(p$clust_partition_order, info = omics)
        expect_identical(p$clust_partition, clusters, info = omics)
    }
})

# Warnings of the contract check that mention clust_partition_order.
order_warnings <- function(p) {
    warnings <- testthat::capture_warnings(assert_shiny_payload_contract(p))
    grep("clust_partition_order", warnings, value = TRUE)
}

test_that("a payload written before clust_partition_order existed is valid", {
    p <- build_min_payload("rnaseq")
    p["clust_partition"] <- list(c(f1 = 1L, f2 = 2L))
    p$clust_partition_order <- NULL # removes the key, as in an older payload
    expect_false("clust_partition_order" %in% names(p))
    expect_length(order_warnings(p), 0)
})

test_that("the contract check flags an invalid clust_partition_order", {
    p <- build_min_payload("rnaseq")
    # Two-digit numbers: compared as text, 10 would come before 2.
    p$clust_partition <- c(f1 = 10L, f2 = 2L, f3 = 2L, f4 = 1L)
    with_order <- function(x) {
        p["clust_partition_order"] <- list(x)
        p
    }
    expect_length(order_warnings(with_order(c("f4", "f3", "f2", "f1"))), 0)
    expect_length(order_warnings(with_order(c("f4", "f2"))), 0)

    expect_match(order_warnings(with_order(1:4)), "non-empty character vector")
    expect_match(order_warnings(with_order(character(0))), "non-empty character vector")
    expect_match(order_warnings(with_order(c("f4", NA))), "contains NA")
    expect_match(order_warnings(with_order(c("f4", "f4"))), "duplicated")
    expect_match(order_warnings(with_order(c("f4", "f9"))), "not in clust_partition")
    # A split cluster, and clusters in text order.
    expect_match(order_warnings(with_order(c("f2", "f4", "f3"))), "one after the other")
    expect_match(order_warnings(with_order(c("f4", "f1", "f2"))), "one after the other")

    p["clust_partition"] <- list(NULL)
    expect_match(order_warnings(with_order("f4")), "not in clust_partition")
    expect_error(assert_shiny_payload_contract(with_order("f4"), strict = TRUE),
                 "clust_partition_order")
})

# --- batch_qc -------------------------------------------------------------------

test_that("batch_qc is a registered optional key, present as NULL in every builder by default", {
    expect_true("batch_qc" %in% get_canonical_keys())
    expect_false("batch_qc" %in% get_required_keys())
    for (omics in omics_types) {
        p <- build_min_payload(omics)
        expect_true("batch_qc" %in% names(p), info = omics)
        expect_null(p$batch_qc, info = omics)
    }
})

test_that("a payload written before batch_qc existed gets no missing-key warning for it", {
    p <- build_min_payload("rnaseq")
    p$batch_qc <- NULL  # removes the key, as in an older payload
    warnings <- character(0)
    withCallingHandlers(
        assert_shiny_payload_contract(p, context = "older payload"),
        warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_false(any(grepl("batch_qc", warnings)))
})

# A ggplot carrying the attributes qc_pca_scatter() attaches.
bq_plot <- function(title) {
    p <- ggplot2::ggplot(data.frame(x = 1:3, y = c(2, 1, 3)), ggplot2::aes(x, y)) +
        ggplot2::geom_point() + ggplot2::ggtitle(title)
    attr(p, "pca_result") <- stats::prcomp(matrix(c(1, 2, 3, 4, 6, 5, 7, 9, 8), nrow = 3))
    attr(p, "scores") <- data.frame(PC1 = c(-1, 0, 1))
    p
}
bq_columns <- function() {
    data.frame(column = c("Condition", "Batch"),
               label = c("Condition (group kept by the correction)", "Batch (batch)"),
               stringsAsFactors = FALSE)
}
bq_de <- function() list(fitted = TRUE, input = "uncorrected", batch_covariate = FALSE)

test_that("new_batch_qc_payload pairs the PCA plots with their labels and drops the prcomp", {
    skip_if_not_installed("ggplot2")
    panels <- list(bq_plot("u1"), bq_plot("c1"), bq_plot("u2"), bq_plot("c2"))
    bq <- new_batch_qc_payload("limma", "Batch", "Condition", FALSE, bq_de(),
                               panels, bq_columns())

    expect_named(bq, c("method", "batch_cols", "group_col", "qc_keys_corrected", "de",
                       "figures", "corrected"))
    expect_named(bq$figures, c("pca", "samples_hm", "top_de_hm"))
    # Without corrected counterparts, each one is there as NULL.
    expect_identical(bq$corrected, list(pca_object = NULL, pca_3d = NULL, expr_norm = NULL))
    expect_length(bq$figures$pca, 2)
    expect_identical(bq$figures$pca[[2]]$column, "Batch")
    expect_identical(bq$figures$pca[[2]]$label, "Batch (batch)")

    without <- function(p) {
        attr(p, "pca_result") <- NULL
        p
    }
    expect_identical(bq$figures$pca[[1]]$uncorrected, without(panels[[1]]))
    expect_identical(bq$figures$pca[[1]]$corrected, without(panels[[2]]))
    expect_identical(bq$figures$pca[[2]]$uncorrected, without(panels[[3]]))
    expect_identical(bq$figures$pca[[2]]$corrected, without(panels[[4]]))
    expect_false(is.null(attr(bq$figures$pca[[1]]$corrected, "scores")))
})

test_that("new_batch_qc_payload keeps a heatmap pair only when both sides exist", {
    skip_if_not_installed("ggplot2")
    panels <- list(bq_plot("u1"), bq_plot("c1"), bq_plot("u2"), bq_plot("c2"))
    bq <- new_batch_qc_payload("limma", "Batch", "Condition", FALSE, bq_de(),
                               panels, bq_columns(),
                               samples_hm = list(uncorrected = "U", corrected = "C"),
                               top_de_hm = list(uncorrected = "U", corrected = NULL))
    expect_identical(bq$figures$samples_hm, list(uncorrected = "U", corrected = "C"))
    expect_true("top_de_hm" %in% names(bq$figures))
    expect_null(bq$figures$top_de_hm)
})

test_that("new_batch_qc_payload refuses panels that do not match their labels", {
    skip_if_not_installed("ggplot2")
    panels <- list(bq_plot("u1"), bq_plot("c1"), bq_plot("u2"))
    expect_error(new_batch_qc_payload("limma", "Batch", "Condition", FALSE, bq_de(),
                                      panels, bq_columns()),
                 "two PCA plots")
})

test_that("the RNA builder stores the batch_qc block it is given", {
    skip_if_not_installed("ggplot2")
    bq <- new_batch_qc_payload("limma", "Batch", "Condition", FALSE, bq_de(),
                               list(bq_plot("u"), bq_plot("c")), bq_columns()[2, ])
    samples <- paste0("s", 1:4)
    mat <- matrix(as.numeric(1:24), nrow = 6, dimnames = list(paste0("f", 1:6), samples))
    meta <- data.frame(sample_id = samples, grp = c("A", "A", "B", "B"),
                       row.names = samples, stringsAsFactors = FALSE)
    p <- quiet(build_shiny_payload_rnaseq(
        pre = list(expr_filt = mat, expr_work = mat, meta = meta,
                   row_data = data.frame(gene_id = rownames(mat), stringsAsFactors = FALSE)),
        inputs = list(contrasts = NULL),
        config = list(modes = list(rna = list(
            de = list(padj_cutoff = 0.05, linear_fc_cutoff = 1.5),
            normalization = list(method = "TMMlogCPM"),
            effects = list(color = list("grp")),
            id_columns = list(gene_id = "gene_id")))),
        batch_qc = bq))
    expect_identical(p$batch_qc, bq)
})

# --- batch_qc validation ---------------------------------------------------------

# Warning messages from assert_shiny_payload_contract() that mention batch_qc.
batch_qc_warnings <- function(p) {
    warnings <- character(0)
    withCallingHandlers(
        assert_shiny_payload_contract(p, strict = FALSE, context = "rnaseq"),
        warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    grep("batch_qc", warnings, value = TRUE)
}

valid_bq <- function() {
    new_batch_qc_payload("limma", "Batch", "Condition", FALSE, bq_de(),
                         list(bq_plot("u"), bq_plot("c")), bq_columns()[2, ],
                         samples_hm = list(uncorrected = "U", corrected = "C"))
}

test_that("validate_batch_qc_payload accepts NULL and a block from new_batch_qc_payload", {
    skip_if_not_installed("ggplot2")
    expect_true(validate_batch_qc_payload(NULL))
    expect_true(validate_batch_qc_payload(valid_bq()))
    # No group recorded, DE not fitted (pre-computed tables): still valid.
    bq <- new_batch_qc_payload("combat", c("Batch", "Lane"), NA, FALSE,
                               list(fitted = FALSE, input = NA_character_,
                                    batch_covariate = NA),
                               list(bq_plot("u"), bq_plot("c")), bq_columns()[2, ])
    expect_true(validate_batch_qc_payload(bq))
})

test_that("the payload contract flags a batch_qc that is not a list", {
    p <- build_min_payload("rnaseq")
    p["batch_qc"] <- list("limma")
    expect_true(any(grepl("batch_qc must be a list or NULL", batch_qc_warnings(p))))
})

test_that("the payload contract passes a valid batch_qc without a warning about it", {
    skip_if_not_installed("ggplot2")
    p <- build_min_payload("rnaseq")
    p["batch_qc"] <- list(valid_bq())
    expect_length(batch_qc_warnings(p), 0)
})

bq_corrected <- function() {
    m <- matrix(c(1, 2, 3, 4, 6, 5, 7, 9, 8), nrow = 3,
                dimnames = list(paste0("f", 1:3), paste0("S", 1:3)))
    list(pca_object = stats::prcomp(t(m)), pca_3d = NULL, expr_norm = m)
}

test_that("new_batch_qc_payload stores the corrected counterparts it is given", {
    skip_if_not_installed("ggplot2")
    corr <- bq_corrected()
    bq <- new_batch_qc_payload("limma", "Batch", "Condition", FALSE, bq_de(),
                               list(bq_plot("u"), bq_plot("c")), bq_columns()[2, ],
                               corrected = corr)
    expect_identical(bq$corrected, corr)
    expect_true(validate_batch_qc_payload(bq))
})

test_that("a batch_qc block written before `corrected` existed stays valid", {
    skip_if_not_installed("ggplot2")
    old <- valid_bq()
    old$corrected <- NULL
    expect_false("corrected" %in% names(old))
    expect_true(validate_batch_qc_payload(old))
})

test_that("validate_batch_qc_payload checks each corrected entry on its own", {
    skip_if_not_installed("ggplot2")
    with_corrected <- function(corr) {
        bq <- valid_bq()
        bq$corrected <- corr
        bq
    }
    expect_error(validate_batch_qc_payload(with_corrected("limma")), "\\$corrected must be")

    corr <- bq_corrected()
    corr$pca_object <- corr$pca_object$x
    expect_error(validate_batch_qc_payload(with_corrected(corr)), "\\$corrected\\$pca_object")

    corr <- bq_corrected()
    corr$pca_3d <- "not a widget"
    expect_error(validate_batch_qc_payload(with_corrected(corr)), "\\$corrected\\$pca_3d")

    corr <- bq_corrected()
    corr$expr_norm[1, 1] <- NA
    expect_error(validate_batch_qc_payload(with_corrected(corr)), "\\$corrected\\$expr_norm")

    corr <- bq_corrected()
    colnames(corr$expr_norm) <- NULL
    expect_error(validate_batch_qc_payload(with_corrected(corr)), "\\$corrected\\$expr_norm")

    # Any one entry may be missing (e.g. a 3D PCA skipped for too few samples).
    corr <- bq_corrected()
    corr$pca_object <- NULL
    expect_true(validate_batch_qc_payload(with_corrected(corr)))
})

test_that("new_batch_qc_payload adds `uncorrected` only when it is given", {
    skip_if_not_installed("ggplot2")
    # RNA-seq: the canonical keys are the uncorrected side, so no such entry.
    expect_false("uncorrected" %in% names(valid_bq()))

    # Proteomics: the canonical keys are corrected; the block adds the other side.
    unc <- bq_corrected()
    bq <- new_batch_qc_payload("combat", "Batch", NA_character_, TRUE, bq_de(),
                               list(bq_plot("u"), bq_plot("c")), bq_columns()[2, ],
                               uncorrected = unc)
    expect_identical(bq$uncorrected, unc)
    expect_true(all(vapply(bq$corrected, is.null, logical(1))))
    expect_true(validate_batch_qc_payload(bq))

    # Checked like `corrected`, under its own name.
    bq$uncorrected$expr_norm[1, 1] <- NA
    expect_error(validate_batch_qc_payload(bq), "\\$uncorrected\\$expr_norm")
    bq$uncorrected <- "raw"
    expect_error(validate_batch_qc_payload(bq), "\\$uncorrected must be")
})

test_that("the proteomics builder stores the batch_qc block it is given", {
    skip_if_not_installed("ggplot2")
    bq <- new_batch_qc_payload("combat", "Batch", NA_character_, TRUE, bq_de(),
                               list(bq_plot("u"), bq_plot("c")), bq_columns()[2, ],
                               uncorrected = bq_corrected())
    samples <- paste0("s", 1:4)
    mat <- matrix(as.numeric(1:24), nrow = 6, dimnames = list(paste0("f", 1:6), samples))
    pre <- list(expr_filt = mat, expr_imp_single = mat,
                meta = data.frame(sample_id = samples, grp = c("A", "A", "B", "B"),
                                  row.names = samples, stringsAsFactors = FALSE),
                row_data = data.frame(protein_id = rownames(mat), stringsAsFactors = FALSE))
    config <- list(modes = list(proteomics = list(
        effects = list(color = list("grp")),
        id_columns = list(protein_id = "protein_id"))))
    p <- quiet(build_shiny_payload_proteomics(
        pre = pre, inputs = list(contrasts = NULL), config = config, batch_qc = bq))
    expect_identical(p$batch_qc, bq)
    # The canonical matrix is untouched by the block.
    expect_identical(p$expr_norm, mat)
})

test_that("validate_batch_qc_payload names the field that is wrong", {
    skip_if_not_installed("ggplot2")
    no_figures <- valid_bq()
    no_figures$figures <- NULL
    expect_error(validate_batch_qc_payload(no_figures), "missing: figures")

    bad_method <- valid_bq()
    bad_method$method <- c("limma", "combat")
    expect_error(validate_batch_qc_payload(bad_method), "\\$method")

    bad_de <- valid_bq()
    bad_de$de <- list(fitted = TRUE)
    expect_error(validate_batch_qc_payload(bad_de), "\\$de")

    half_pca <- valid_bq()
    half_pca$figures$pca[[1]]$corrected <- NULL
    expect_error(validate_batch_qc_payload(half_pca), "pca\\[\\[1\\]\\] is missing: corrected")

    half_pair <- valid_bq()
    half_pair$figures$samples_hm <- list(uncorrected = "U")
    expect_error(validate_batch_qc_payload(half_pair), "samples_hm")
})

test_that("validate_batch_qc_payload warns about every problem when not strict", {
    skip_if_not_installed("ggplot2")
    bq <- valid_bq()
    bq$method <- NA_character_
    bq$qc_keys_corrected <- NA
    expect_false(suppressWarnings(validate_batch_qc_payload(bq, strict = FALSE)))
    warnings <- character(0)
    withCallingHandlers(
        validate_batch_qc_payload(bq, strict = FALSE),
        warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_length(warnings, 2)
})
