# tests/testthat/test-lipid-shiny-export.R
#
# The lipidomics Shiny payload (R/domain/lipidomics/15_shiny_export.R) on small
# synthetic objects: what each key holds, how the cutoffs and the axis flag
# follow the run's configuration, that the display fill is recorded, and that
# the QC views keep their rows in sample_meta order. The end-to-end payload of
# a full run is tested in test-lipidomics-pipeline.R. All data are synthetic.

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

.shiny_lipid_fixture <- function(de_cfg = list(), transform = "log2", method = "limma") {
    feats   <- c("PC 34:1", "PC 36:2", "PE 38:4", "TG 52:2")
    samples <- c("A1", "A2", "A3", "B1", "B2", "B3")
    work <- matrix(c(1.0, 1.2, 0.9, 2.1, 2.0, 2.2,
                     5.0, 5.1, 4.9, 5.0, 5.2, 4.8,
                     3.0, 3.1, NA,  1.0, 1.1, 0.9,
                     7.0, 7.2, 7.1, 7.0, 6.9, 7.1),
                   nrow = 4, byrow = TRUE, dimnames = list(feats, samples))
    meta <- data.frame(sample_id = samples, condition = rep(c("A", "B"), each = 3),
                       stringsAsFactors = FALSE)
    row_data <- data.frame(feature_id = feats, Name = feats, shorthand_name = feats,
                           lipid_class = c("PC", "PC", "PE", "TG"),
                           stringsAsFactors = FALSE)
    pre <- list(expr_raw = 2^work, expr_filt = 2^work, expr_log = work,
                expr_norm_lin = 2^work, expr_work = work, meta = meta, row_data = row_data,
                info = list(normalization = list(sample_norm = "sum", transform = transform,
                                                 scaling = "none", pseudocount = 1),
                            na_policy = "keep", input_already_normalized = FALSE,
                            feature_filter = list(enabled = TRUE), technical_samples = "Pool_1"))

    # DE tables in a different row order than the summary, to test matching by ID.
    tbl <- data.frame(feature_id = rev(feats),
                      logFC      = c(0.01, -1.3, 0.04, 1.0012),
                      AveExpr    = c(7, 2, 5, 1.6),
                      statistic  = c(0.1, -6, 0.2, 7),
                      P.Value    = c(0.9, 0.001, 0.8, 0.0005),
                      adj.P.Val  = c(0.9, 0.002, 0.9, 0.002),
                      stringsAsFactors = FALSE)
    de_cfg <- utils::modifyList(list(method = method, condition_column = "condition",
                                     contrasts = list("B - A")), de_cfg)
    thr <- lipid_de_thresholds(de_cfg)
    de_res <- list(summary_df = build_de_summary(list(B_vs_A = tbl[rev(seq_len(4)), ]),
                                                 thr$p_cutoff, thr$log2fc_cutoff,
                                                 use_adjusted_pval = thr$use_adjusted_p),
                   method = method, de_tables = list(B_vs_A = tbl), de_model = NULL,
                   fold_change_from = if (method == "limma" && transform == "log2")
                       "limma_model" else "expr_norm_lin")
    config <- list(modes = list(lipidomics = list(
        effects = list(samples = "sample_id", color = "condition"),
        de = de_cfg)))
    list(pre = pre, de_res = de_res, config = config)
}

.build <- function(fx, ...) {
    quiet(build_shiny_payload_lipidomics(pre = fx$pre, de_res = fx$de_res,
                                         config = fx$config, ...))
}


# --- DE keys --------------------------------------------------------------------

test_that("de_stats carries the exact log2 fold change of each contrast, matched by feature", {
    fx  <- .shiny_lipid_fixture()
    sdf <- lipid_shiny_de_stats(fx$de_res)
    tbl <- fx$de_res$de_tables$B_vs_A
    expect_identical(sdf[["log2FC.B_vs_A"]], tbl$logFC[match(sdf$feature_id, tbl$feature_id)])
    # The rounded linear fold change is derived from it.
    expect_equal(abs(sdf[["linearFC.B_vs_A"]]), signif(2^abs(sdf[["log2FC.B_vs_A"]]), 3))
    expect_identical(sign(sdf[["linearFC.B_vs_A"]]), sign(sdf[["log2FC.B_vs_A"]]))
})

test_that("cutoffs and the significance rule follow lipid_de_thresholds()", {
    fx <- .shiny_lipid_fixture(de_cfg = list(p_cutoff = 0.01, logfc_cutoff = 1,
                                             use_adjusted_pval = FALSE))
    p   <- .build(fx)
    thr <- lipid_de_thresholds(fx$config$modes$lipidomics$de)
    expect_identical(p$padj_cutoff, 0.01)
    expect_identical(p$log_fc_cutoff, 1)
    expect_identical(p$fc_cutoff, 2)
    expect_false(p$de_rule$use_adjusted_p)
    expect_identical(p$de_rule$label, lipid_de_rule_label(thr))
    # The payload's flags are the pipeline's, not a recomputation.
    expect_identical(p$de_stats[["pass.B_vs_A"]], fx$de_res$summary_df[["pass.B_vs_A"]])
    expect_identical(p$de_sig_stats$feature_id,
                     fx$de_res$summary_df$feature_id[fx$de_res$summary_df$pass_any_contrast == 1])
    expect_identical(p$de_summary, lipid_de_counts(fx$de_res)$per_contrast)
})

test_that("contrasts carry the DE table labels and the tested column", {
    fx <- .shiny_lipid_fixture()
    ct <- lipid_shiny_contrasts(fx$config$modes$lipidomics, fx$de_res, "condition")
    expect_identical(ct$Contrast_name, "B_vs_A")
    expect_identical(ct$Expression, "B - A")
    expect_identical(c(ct$Factor, ct$Numerator, ct$Denominator), c("condition", "B", "A"))
    expect_null(lipid_shiny_contrasts(fx$config$modes$lipidomics, list(), "condition"))
    expect_error(lipid_shiny_contrasts(list(de = list(contrasts = list("C - A"))),
                                       fx$de_res, "condition"), "C_vs_A")
})

test_that("the MA flag says whether AveExpr is a log2 intensity", {
    limma_log2  <- .build(.shiny_lipid_fixture())
    limma_log10 <- .build(.shiny_lipid_fixture(transform = "log10"))
    # The two-group tests report log2 of the mean normalized intensity.
    ttest_log10 <- .build(.shiny_lipid_fixture(transform = "log10", method = "t_test"))
    expect_true(limma_log2$analysis_info$ave_expr_is_log2)
    expect_false(limma_log10$analysis_info$ave_expr_is_log2)
    expect_true(ttest_log10$analysis_info$ave_expr_is_log2)
})


# --- expression and display fill ----------------------------------------------

test_that("expr_norm is filled for display only, and the filled cells are listed", {
    fx <- .shiny_lipid_fixture()
    p  <- .build(fx)
    expect_false(anyNA(p$expr_norm))
    expect_identical(p$analysis_info$display_fill,
                     data.frame(feature_id = "PE 38:4", sample_id = "A3", stringsAsFactors = FALSE))
    # expr_long keeps the analytical value: missing stays missing.
    cell <- p$expr_long$feature_id == "PE 38:4" & p$expr_long$sample_id == "A3"
    expect_true(is.na(p$expr_long$value[cell]))
    # Every observed value is the working matrix's own.
    obs <- !is.na(fx$pre$expr_work)
    expect_identical(p$expr_norm[obs], fx$pre$expr_work[obs])
    expect_warning(suppressMessages(build_shiny_payload_lipidomics(
        pre = fx$pre, de_res = fx$de_res, config = fx$config)), "display only")
})


# --- the payload as a whole ---------------------------------------------------

test_that("without DE, clustering or QC every canonical key is present and the DE keys are NULL", {
    fx <- .shiny_lipid_fixture()
    p  <- quiet(build_shiny_payload_lipidomics(pre = fx$pre, de_res = NULL,
                                               config = fx$config))
    expect_true(all(get_canonical_keys() %in% names(p)))
    for (k in c("de_stats", "de_sig_stats", "de_summary", "de_final_table", "contrasts",
                "de_model", "all_final_xlsx", "pca_object", "clust_partition")) {
        expect_null(p[[k]], info = k)
    }
    expect_true(all(c("de_rule", "analysis_info", "qc_all_samples", "lipid_class") %in% names(p)))
    expect_null(p$de_rule)
    expect_false(p$analysis_info$paired)
    expect_identical(p$analysis_info$preprocessing$na_policy, "keep")
    expect_identical(p$analysis_info$preprocessing$technical_samples, "Pool_1")
    expect_error(assert_shiny_payload_contract(p, strict = TRUE, context = "lipidomics"), NA)
})

test_that("the payload carries no file paths", {
    fx <- .shiny_lipid_fixture()
    class_res <- list(abundance = list(stats = data.frame()), files = c("/tmp/a.png"),
                      annotation = data.frame(), chains = data.frame(), pairing = NULL)
    p <- .build(fx, class_res = class_res, final_files = character(0))
    expect_false("files" %in% names(p$lipid_class))
    is_path <- function(x) is.character(x) && any(grepl("^/|\\.(png|tsv|xlsx|html)$", x))
    flat <- unlist(p[c("analysis_info", "de_rule", "contrasts")], use.names = FALSE)
    expect_false(is_path(flat))
})


# --- lipid_class block ----------------------------------------------------------

test_that("the class block keeps the module's results and adds the rule, test and notes", {
    stats <- data.frame(category = "PC", contrast = "B_vs_A", log2FC = 1, p_value = 0.01,
                        fdr = 0.02, stringsAsFactors = FALSE)
    class_res <- list(abundance = list(stats = stats), ora = NULL, files = "x.png",
                      annotation = data.frame(a = 1), chains = data.frame(b = 1),
                      coverage = list(per_lipid = data.frame(feature_id = "PC 34:1")))
    block <- lipid_shiny_class_block(class_res)
    expect_identical(block$abundance$stats, stats)
    expect_false(any(c("files", "annotation", "chains") %in% names(block)))
    expect_identical(block$fdr_cutoff, 0.05)
    expect_identical(block$test_phrase, lipid_class_test_phrase(NULL))
    expect_identical(names(block$notes),
                     c("class_abundance", "chain_saturation", "chain_length", "chain_profiles",
                       "class_correlation", "class_ora", "structure_map"))
    expect_true(all(vapply(block$notes, function(x) is.character(x) && nzchar(x), logical(1))))

    paired <- lipid_shiny_class_block(c(class_res,
                                        list(pairing = list(column = "subject", method = "wilcoxon"))))
    expect_identical(paired$test_phrase, lipid_class_test_phrase(list(method = "wilcoxon")))
    expect_null(lipid_shiny_class_block(NULL))
})


# --- QC views -----------------------------------------------------------------

test_that("each QC view keeps PCA rows in sample_meta order; all samples flag the analysed ones", {
    skip_if_not_installed("ggplot2")
    skip_if_not_installed("pheatmap")
    fx  <- .shiny_lipid_fixture()
    bio <- fx$pre
    bio$expr_work[is.na(bio$expr_work)] <- 3
    # Metadata rows in another order than the matrix columns.
    bio$meta <- bio$meta[c(4, 1, 5, 2, 6, 3), ]
    all_pre <- bio
    # An off-centre pool: a sample at the exact mean would leave the centre
    # and the principal directions, and so the biological scores, unchanged.
    all_pre$expr_work <- cbind(bio$expr_work,
                               Pool_1 = rowMeans(bio$expr_work) + c(4, -3, 2, -1))
    all_pre$meta <- rbind(bio$meta, data.frame(sample_id = "Pool_1", condition = "Pool"))

    views <- quiet(mod_lipidomics_shiny_qc(all_pre, bio, fx$config))
    a <- views$analysed
    expect_identical(rownames(a$sample_meta), bio$meta$sample_id)
    expect_identical(rownames(a$pca_object$x), rownames(a$sample_meta))
    expect_s3_class(a$samples_hm, "pheatmap")
    expect_null(a$pca_3d)            # 6 samples, below the default of 10

    s <- views$all_samples
    expect_identical(rownames(s$sample_meta), all_pre$meta$sample_id)
    expect_identical(rownames(s$pca_object$x), rownames(s$sample_meta))
    expect_identical(s$sample_meta$analysed, s$sample_meta$sample_id != "Pool_1")
    # A separate fit, on every sample: its own rows and its own centre.
    expect_identical(nrow(s$pca_object$x), nrow(a$pca_object$x) + 1L)
    expect_false(isTRUE(all.equal(unname(a$pca_object$center),
                                  unname(s$pca_object$center))))

    # Every sample biological: no second view.
    expect_null(quiet(mod_lipidomics_shiny_qc(bio, bio, fx$config))$all_samples)

    # The payload refuses a view whose samples or order differ from its own.
    expect_error(.build(.shiny_lipid_fixture(), qc_views = views), "QC view")
    p <- .build(list(pre = bio, de_res = fx$de_res, config = fx$config), qc_views = views)
    expect_identical(p$pca_object, a$pca_object)
    expect_identical(rownames(p$pca_object$x), rownames(p$sample_meta))
    expect_identical(p$qc_all_samples, s)
})
