# Tests for the fold-change provenance columns in Final_results_{ALL,DE}.
#
# Context: the per-sample columns are raw counts (RNA-seq) or unimputed log2
# intensities (proteomics), while the reported fold change is estimated on the
# normalized/imputed matrix. Readers who eyeball the sample columns therefore
# compute a different number. These tests pin the columns that close that gap:
# log2FC next to linearFC, a <sample>.norm block, and Mean.<group>.
#
# Base R and openxlsx-free throughout, except P9's last case, which needs
# DESeq2 and skips when it is unavailable — so the file still runs from
# RStudio on Windows before pushing:
#
#   testthat::test_file("tests/testthat/test-fc-provenance.R")
#
# Test map:
#   P1 compute_group_mean_columns: math, group resolution, absent group -> NA
#   P2 build_final_results_generic: block order and naming of the new columns
#   P3 log2FC <-> linearFC is an exact round trip (the signed-reciprocal rule)
#   P4 build_rnaseq_summary_df emits log2FC.<contrast> from log2FoldChange
#   P5 metabolomics/lipidomics are untouched (no log2FC column, no norm block)
#   P8 linearFC vs log2FC, each derived independently of the production code
#   P9 log2FC_from_means: model-free estimate, and DESeq2 shrinkage detection
#   P7 proteomics: log2FC.imputs and the imputed .norm block
#   P10 the analyst-facing shrinkage alert (heavy shrinkage, x = 0 stripe)
#   P6 build_provenance_notes documents every column family a mode emits

`%||%` <- function(a, b) if (is.null(a)) b else a

find_repo_file <- function(rel) {
    dir <- normalizePath(".", mustWork = FALSE)
    for (i in 1:8) {
        cand <- file.path(dir, rel)
        if (file.exists(cand)) return(cand)
        dir <- dirname(dir)
    }
    stop("Could not locate ", rel, " from working dir ", getwd())
}

source(find_repo_file("R/core/01_io.R"))                        # normalize_contrast_name
source(find_repo_file("R/core/05_export_excel.R"))
source(find_repo_file("R/core/de_shrinkage_check.R"))
source(find_repo_file("R/domain/rnaseq/00a_deseq_factory.R"))   # create_deseq_dataset
source(find_repo_file("R/domain/rnaseq/01_expression.R"))       # compute_cpm
source(find_repo_file("R/domain/rnaseq/04_de_summary.R"))
source(find_repo_file("R/domain/rnaseq/05_outputs_legacy.R"))   # build_final_results_rnaseq
source(find_repo_file("R/domain/proteomics/05_de_summary.R"))
source(find_repo_file("R/domain/proteomics/06_outputs_legacy.R"))


# ---- Shared fixtures --------------------------------------------------------

prov_meta <- function() {
    data.frame(
        SampleID  = c("S_1", "S_2", "NS_1", "NS_2"),
        condition = c("S", "S", "NS", "NS"),
        stringsAsFactors = FALSE
    )
}

prov_contrasts <- function() {
    data.frame(
        Contrast_name = "S_vs_NS",
        Factor        = "condition",
        Numerator     = "S",
        Denominator   = "NS",
        stringsAsFactors = FALSE
    )
}

# Raw counts with a deliberate depth imbalance: the S libraries are twice as
# deep, so the raw ratio and the normalized ratio disagree by exactly 1 in log2.
prov_raw <- function() {
    matrix(
        c(200, 200, 100, 100,
          400, 400, 800, 800),
        nrow = 2, byrow = TRUE,
        dimnames = list(c("g1", "g2"), c("S_1", "S_2", "NS_1", "NS_2"))
    )
}

prov_norm <- function() {
    m <- prov_raw()
    sweep(m, 2, c(2, 2, 1, 1), "/")   # size factors: S deep, NS shallow
}


# =============================================================================
# P1 — compute_group_mean_columns
# =============================================================================
test_that("P1 group means are the arithmetic mean over that group's replicates", {
    means <- compute_group_mean_columns(
        expr          = prov_norm(),
        sample_meta   = prov_meta(),
        sample_id_col = "SampleID",
        contrasts_df  = prov_contrasts()
    )

    expect_equal(sort(colnames(means)), c("Mean.NS", "Mean.S"))
    expect_equal(rownames(means), c("g1", "g2"))
    # g1 normalized: S = 100,100 ; NS = 100,100
    expect_equal(means["g1", "Mean.S"], 100)
    expect_equal(means["g1", "Mean.NS"], 100)
    # g2 normalized: S = 200,200 ; NS = 800,800
    expect_equal(means["g2", "Mean.S"], 200)
    expect_equal(means["g2", "Mean.NS"], 800)
})

test_that("P1 a group with no samples in the matrix yields NA, not an error", {
    meta <- prov_meta()
    contrasts_df <- prov_contrasts()
    contrasts_df$Denominator <- "MISSING_GROUP"

    means <- compute_group_mean_columns(prov_norm(), meta, "SampleID", contrasts_df)
    expect_true(all(is.na(means[["Mean.MISSING_GROUP"]])))
    expect_false(any(is.na(means[["Mean.S"]])))
})

test_that("P1 means and CV resolve group membership identically", {
    # Both go through compute_group_stat_columns, so the two blocks can never
    # disagree about which samples make up a group.
    args <- list(prov_norm(), prov_meta(), "SampleID", prov_contrasts())
    means <- do.call(compute_group_mean_columns, args)
    cvs   <- do.call(compute_group_cv_columns, args)

    expect_equal(sub("^Mean\\.", "", colnames(means)),
                 sub("^CV\\.", "", colnames(cvs)))
})

test_that("P1 an ambiguous grouping column warns and returns NULL", {
    meta <- prov_meta()
    meta$genotype <- c("ko", "ko", "wt", "wt")
    contrasts_df <- rbind(
        prov_contrasts(),
        data.frame(Contrast_name = "ko_vs_wt", Factor = "genotype",
                   Numerator = "ko", Denominator = "wt", stringsAsFactors = FALSE)
    )

    expect_warning(
        res <- compute_group_mean_columns(prov_norm(), meta, "SampleID", contrasts_df),
        "single grouping column"
    )
    expect_null(res)
})


# =============================================================================
# P2 — block order and naming in build_final_results_generic
# =============================================================================
prov_summary_df <- function() {
    data.frame(
        Gene                = c("g1", "g2"),
        log2FC.S_vs_NS      = c(0, -2),
        linearFC.S_vs_NS    = c(1, -4),
        pvalue.S_vs_NS      = c(0.9, 0.001),
        padj.S_vs_NS        = c(0.95, 0.01),
        S_vs_NS_pass        = c(NA, 1),
        pass_any_contrast   = c(NA, 1),
        stringsAsFactors    = FALSE,
        check.names         = FALSE
    )
}

test_that("P2 final results carry raw, .norm, Mean and CV blocks in that order", {
    means <- compute_group_mean_columns(prov_norm(), prov_meta(), "SampleID", prov_contrasts())
    cvs   <- compute_group_cv_columns(prov_norm(), prov_meta(), "SampleID", prov_contrasts())

    fr <- build_final_results_generic(
        summary_df     = prov_summary_df(),
        expr_df        = prov_raw(),
        contrasts_df   = prov_contrasts(),
        feature_id_col = "Gene",
        mode           = "rna",
        cv_cols        = cvs,
        norm_expr      = prov_norm(),
        mean_cols      = means
    )

    nm <- names(fr)
    expect_equal(nm[1], "Gene")
    expect_equal(nm[2:5], c("S_1", "S_2", "NS_1", "NS_2"))
    expect_equal(nm[6:9], c("S_1.norm", "S_2.norm", "NS_1.norm", "NS_2.norm"))
    # Mean before CV, both before the DE statistics
    expect_true(all(which(grepl("^Mean\\.", nm)) < min(which(grepl("^CV\\.", nm)))))
    expect_true(max(which(grepl("^CV\\.", nm))) < which(nm == "log2FC.S_vs_NS"))
    # log2FC immediately precedes linearFC: the estimate, then its presentation
    expect_equal(which(nm == "linearFC.S_vs_NS"), which(nm == "log2FC.S_vs_NS") + 1L)
})

test_that("P2 the .norm block holds normalized values, not the raw ones", {
    fr <- build_final_results_generic(
        summary_df     = prov_summary_df(),
        expr_df        = prov_raw(),
        contrasts_df   = prov_contrasts(),
        feature_id_col = "Gene",
        mode           = "rna",
        norm_expr      = prov_norm()
    )

    g2 <- fr[fr$Gene == "g2", ]
    expect_equal(g2$S_1, 400)          # raw
    expect_equal(g2$S_1.norm, 200)     # raw / size factor 2
    expect_equal(g2$NS_1, 800)
    expect_equal(g2$NS_1.norm, 800)    # size factor 1
})

test_that("P2 the raw columns alone do NOT reproduce log2FC; the .norm ones do", {
    # This is the reported symptom, pinned as a test: with unequal library
    # sizes the raw ratio is off by exactly the depth ratio (1 in log2 here).
    raw <- prov_raw()
    nrm <- prov_norm()

    raw_lfc  <- log2(mean(raw["g2", c("S_1", "S_2")]) / mean(raw["g2", c("NS_1", "NS_2")]))
    norm_lfc <- log2(mean(nrm["g2", c("S_1", "S_2")]) / mean(nrm["g2", c("NS_1", "NS_2")]))

    expect_equal(raw_lfc, -1)
    expect_equal(norm_lfc, -2)
    expect_equal(norm_lfc, prov_summary_df()$log2FC.S_vs_NS[2])
    expect_false(isTRUE(all.equal(raw_lfc, norm_lfc)))
})

test_that("P2 omitting the new arguments reproduces the previous column set", {
    fr_old <- build_final_results_generic(
        summary_df     = prov_summary_df()[, setdiff(names(prov_summary_df()), "log2FC.S_vs_NS")],
        expr_df        = prov_raw(),
        contrasts_df   = prov_contrasts(),
        feature_id_col = "Gene",
        mode           = "rna"
    )
    expect_false(any(grepl("^log2FC\\.|\\.norm$|^Mean\\.", names(fr_old))))
})


# =============================================================================
# P3 — log2FC <-> linearFC round trip
# =============================================================================
test_that("P3 linearFC is the signed reciprocal of 2^log2FC, exactly", {
    lfc <- c(-2, -0.6833, -0.0001, 0, 0.0001, 0.5, 3)
    linear <- ifelse(lfc >= 0, 2^lfc, -1 * (2^-lfc))

    # Recovering log2FC from linearFC: the sign carries the direction
    back <- sign(linear) * log2(abs(linear))
    expect_equal(back, lfc)

    # A reader reading -1.61 as "log2FC = -1.61" is off by more than a factor 2
    expect_equal(round(linear[2], 2), -1.61)
    expect_false(isTRUE(all.equal(linear[2], lfc[2], tolerance = 1e-3)))
})

test_that("P3 extract_contrast_table recovers log2FC from linearFC, silently", {
    # Sourced into its own environment: the metabolomics DE file defines
    # helpers whose names other modes' files also use.
    metab <- new.env()
    sys.source(find_repo_file("R/domain/metabolomics/03_differential.R"), envir = metab)

    lfc    <- c(-2, -0.5, 0, 0.5, 3, NA)
    linear <- ifelse(lfc >= 0, 2^lfc, -1 * (2^-lfc))
    sdf <- data.frame(
        feature_id      = paste0("F", seq_along(lfc)),
        linearFC.T_vs_C = linear,
        AveExpr.T_vs_C  = 10,
        pvalue.T_vs_C   = 0.01,
        padj.T_vs_C     = 0.05,
        check.names     = FALSE
    )

    # The negative linearFC values used to trigger "NaNs produced" from ifelse().
    expect_no_warning(out <- metab$extract_contrast_table(sdf, "T_vs_C"))
    expect_equal(out$logFC, lfc)
    expect_identical(out$feature_id, sdf$feature_id)
})


# =============================================================================
# P4 — build_rnaseq_summary_df emits log2FC
# =============================================================================
test_that("P4 rnaseq summary carries log2FC.<contrast> alongside linearFC", {
    de_tables <- list(S_vs_NS = data.frame(
        FeatureID      = c("g1", "g2"),
        log2FoldChange = c(-0.6833, 2),
        pvalue         = c(0.028, 1e-6),
        padj           = c(0.54, 1e-4),
        stringsAsFactors = FALSE
    ))

    sdf <- build_rnaseq_summary_df(de_tables, list(p_cutoff = 0.05, linear_fc_cutoff = 1.5))

    expect_true("log2FC.S_vs_NS" %in% names(sdf))
    # Unrounded: the column must be the model estimate itself, so that the
    # documented rule reproduces linearFC exactly rather than nearly.
    expect_equal(sdf$log2FC.S_vs_NS, c(-0.6833, 2))
    lfc <- sdf$log2FC.S_vs_NS
    expect_equal(sdf$linearFC.S_vs_NS,
                 signif(ifelse(lfc >= 0, 2^lfc, -1 * (2^-lfc)), 3))
})

test_that("P4 the log2FC -> linearFC round trip holds for every feature", {
    # Regression guard: rounding log2FC before storing it made signif(2^x, 3)
    # disagree with the reported linearFC for ~1% of features.
    lfc <- seq(-5, 5, by = 0.0007)
    de_tables <- list(A_vs_B = data.frame(
        FeatureID      = paste0("g", seq_along(lfc)),
        log2FoldChange = lfc,
        pvalue         = 0.5,
        padj           = 0.5,
        stringsAsFactors = FALSE
    ))

    sdf <- build_rnaseq_summary_df(de_tables, list(p_cutoff = 0.05, linear_fc_cutoff = 1.5))
    l <- sdf$log2FC.A_vs_B
    expect_equal(sdf$linearFC.A_vs_B, signif(ifelse(l >= 0, 2^l, -1 * (2^-l)), 3))
})

test_that("P4 the pass flag is gated on log2FC, not on the rounded linearFC", {
    # linearFC is signif(2^log2FC, 3), a display value. Everything in
    # [1.495, 1.5) rounds up to 1.50, and 1.50 >= 1.5 is TRUE, so gating on it
    # flagged genes that moved less than 1.5-fold. This is the pipeline's own
    # pass column, so those genes reached the exports, the Shiny payload, the
    # clustering heatmap and the enrichment gene lists.
    #
    # The five log2FC values below all sit in the rounding window
    # [0.58015, 0.58496) and all have a passing padj, so only the gate decides.
    borderline <- c(0.58085, 0.58202, 0.58300, 0.58329, 0.58461)

    de_tables <- list(S_vs_NS = data.frame(
        FeatureID      = paste0("g", seq_along(borderline)),
        log2FoldChange = borderline,
        pvalue         = rep(1e-4, length(borderline)),
        padj           = rep(1e-3, length(borderline)),
        stringsAsFactors = FALSE
    ))

    sdf <- build_rnaseq_summary_df(de_tables, list(p_cutoff = 0.05, linear_fc_cutoff = 1.5))

    # Every one of them really is below 1.5-fold...
    expect_true(all(2^abs(sdf$log2FC.S_vs_NS) < 1.5))
    # ...and the displayed linearFC really does round to 1.50, which is what
    # made the old gate accept them. Pin that, so the hazard cannot quietly go
    # away and leave this test passing for the wrong reason.
    expect_true(all(abs(sdf$linearFC.S_vs_NS) >= 1.5))
    # ...so none may be flagged.
    expect_true(all(is.na(sdf$S_vs_NS_pass)))
    expect_true(all(is.na(sdf$pass_any_contrast)))
})

test_that("P4 genes past the cutoff still pass, and NA log2FC never does", {
    de_tables <- list(S_vs_NS = data.frame(
        FeatureID      = c("clear_up", "clear_down", "just_over", "no_estimate"),
        log2FoldChange = c(2, -2, 0.5850, NA_real_),
        pvalue         = c(1e-6, 1e-6, 1e-6, 1e-6),
        padj           = c(1e-4, 1e-4, 1e-4, 1e-4),
        stringsAsFactors = FALSE
    ))

    sdf <- build_rnaseq_summary_df(de_tables, list(p_cutoff = 0.05, linear_fc_cutoff = 1.5))
    names(sdf$S_vs_NS_pass) <- sdf$FeatureID

    expect_equal(unname(sdf$S_vs_NS_pass[1:3]), c(1, 1, 1))   # 0.5850 > log2(1.5)
    expect_true(is.na(sdf$S_vs_NS_pass[4]))                   # NA estimate, not a pass
})

test_that("P4 a non-default cutoff moves the gate with it", {
    # The threshold is log2(linear_fc_cutoff), not a hard-coded log2(1.5).
    de_tables <- list(S_vs_NS = data.frame(
        FeatureID      = c("two_fold", "one_point_five"),
        log2FoldChange = c(1, log2(1.5)),
        pvalue         = c(1e-6, 1e-6),
        padj           = c(1e-4, 1e-4),
        stringsAsFactors = FALSE
    ))

    sdf <- build_rnaseq_summary_df(de_tables, list(p_cutoff = 0.05, linear_fc_cutoff = 2))
    expect_equal(sdf$S_vs_NS_pass[1], 1)          # exactly 2-fold passes
    expect_true(is.na(sdf$S_vs_NS_pass[2]))       # 1.5-fold no longer does
})

test_that("P4 get_contrast_cols exposes log2fc for rna and proteomics only", {
    expect_equal(get_contrast_cols("A_vs_B", mode = "rna")$log2fc, "log2FC.A_vs_B")
    expect_equal(get_contrast_cols("A_vs_B", mode = "proteomics")$log2fc,
                 "log2FC.imputs.A_vs_B")
    expect_null(get_contrast_cols("A_vs_B", mode = "metabolomics")$log2fc)
    expect_null(get_contrast_cols("A_vs_B", mode = "lipidomics")$log2fc)
})


# =============================================================================
# P5 — metabolomics / lipidomics are untouched
# =============================================================================
test_that("P5 a metabolomics summary_df with a log2FC column still emits none", {
    sdf <- prov_summary_df()
    names(sdf)[names(sdf) == "S_vs_NS_pass"] <- "pass.S_vs_NS"

    fr <- build_final_results_generic(
        summary_df     = sdf,
        expr_df        = prov_raw(),
        contrasts_df   = prov_contrasts(),
        feature_id_col = "Gene",
        mode           = "metabolomics"
    )

    # log2FC.S_vs_NS exists in the input but metabolomics does not declare it,
    # so it must not leak into the exported table.
    expect_false("log2FC.S_vs_NS" %in% names(fr))
    expect_true("linearFC.S_vs_NS" %in% names(fr))
})


# =============================================================================
# P7 — proteomics: log2FC.imputs and the imputed .norm block
# =============================================================================
prot_runs <- function(n_runs = 3) {
    lapply(seq_len(n_runs), function(i) {
        list(S_vs_NS = data.frame(
            FeatureID     = c("p1", "p2"),
            Protein.Names = c("PROT1_TEST", "PROT2_TEST"),
            Genes         = c("gene1", "gene2"),
            First.Protein.Description = c("test protein 1", "test protein 2"),
            # Slightly different per run, so the consensus is a genuine average
            logFC      = c(-0.7 + 0.01 * i, 2 - 0.01 * i),
            P.Value    = c(0.02, 1e-5),
            adj.P.Val  = c(0.3, 1e-3),
            stringsAsFactors = FALSE
        ))
    })
}

prot_config <- function() {
    list(modes = list(proteomics = list(
        de = list(p_cutoff = 0.05, linear_fc_cutoff = 1.5, use_adj_for_pass1 = TRUE),
        imputation = list(multi_imputation = TRUE, no_repetitions = 3, min_no_passed = 2),
        de_table = list(id_col = "FeatureID"),
        effects = list(samples = "SampleID")
    )))
}

test_that("P7 proteomics summary emits log2FC.imputs consistent with linearFC.imputs", {
    sdf <- summarize_limma_mult_imputation(prot_runs(), prot_config())

    expect_true("log2FC.imputs.S_vs_NS" %in% names(sdf))
    # It is the log2 of the consensus linear ratio, not the mean of per-run logFCs
    expect_equal(sdf$log2FC.imputs.S_vs_NS, log2(sdf$linearRatio.imputs.S_vs_NS))

    l <- sdf$log2FC.imputs.S_vs_NS
    ratio <- 2^l
    expect_equal(sdf$linearFC.imputs.S_vs_NS,
                 signif(ifelse(ratio >= 1, ratio, -1 / ratio), 3))
})

test_that("P7 proteomics final results carry the imputed block and group means", {
    meta <- prov_meta()
    observed <- matrix(c(10, 10, 12, 12,
                         8, NA, 9, 9),
                       nrow = 2, byrow = TRUE,
                       dimnames = list(c("p1", "p2"), meta$SampleID))
    imputed <- observed
    imputed["p2", "S_2"] <- 7.5   # the value limma actually saw

    pre <- list(expr_filt = observed, expr_imp_single = imputed, meta = meta,
                row_data = NULL)
    sdf <- summarize_limma_mult_imputation(prot_runs(), prot_config())
    sdf <- sdf[match(c("p1", "p2"), sdf$FeatureID), , drop = FALSE]

    fr <- build_final_results_proteomics(
        pre = pre, summary_df = sdf, contrasts_df = prov_contrasts(),
        feature_id_col = "FeatureID", config = prot_config()
    )

    expect_true(all(paste0(meta$SampleID, ".norm") %in% names(fr)))
    expect_true(all(c("Mean.S", "Mean.NS") %in% names(fr)))
    # The unimputed column keeps the gap; the .norm column carries the fill-in
    p2 <- fr[fr$FeatureID == "p2", ]
    expect_true(is.na(p2$S_2))
    expect_equal(p2$S_2.norm, 7.5)
    # Means come from the imputed matrix, so the gap does not skew the group
    expect_equal(p2$Mean.S, mean(c(8, 7.5)))
    # Stat block order: the model estimate, then its linear presentation.
    nm <- names(fr)
    expect_equal(nm[which(nm == "log2FC.imputs.S_vs_NS") + 1L],
                 "linearFC.imputs.S_vs_NS")
    # The fixture runs multi_imputation: TRUE, so log2FC.imputs is the consensus
    # across runs while the Mean. columns come from the first one. The two do not
    # reconcile on a partially measured feature, and log2FC_from_means is what
    # makes that visible.
    expect_true("log2FC_from_means.S_vs_NS" %in% nm)
    expect_true("log2FC_from_raw.S_vs_NS" %in% nm)
})

test_that("P7 single imputation omits log2FC_from_means, multi keeps it", {
    meta <- prov_meta()
    observed <- matrix(c(10, 10, 12, 12,
                         8, NA, 9, 9),
                       nrow = 2, byrow = TRUE,
                       dimnames = list(c("p1", "p2"), meta$SampleID))
    imputed <- observed
    imputed["p2", "S_2"] <- 7.5
    pre <- list(expr_filt = observed, expr_imp_single = imputed, meta = meta,
                row_data = NULL)
    sdf <- summarize_limma_mult_imputation(prot_runs(), prot_config())
    sdf <- sdf[match(c("p1", "p2"), sdf$FeatureID), , drop = FALSE]

    single_cfg <- prot_config()
    single_cfg$modes$proteomics$imputation$multi_imputation <- FALSE

    fr_single <- build_final_results_proteomics(
        pre = pre, summary_df = sdf, contrasts_df = prov_contrasts(),
        feature_id_col = "FeatureID", config = single_cfg
    )
    # One draw: log2FC.imputs IS the difference of the Mean. columns, so a
    # separate column would repeat it.
    expect_false("log2FC_from_means.S_vs_NS" %in% names(fr_single))
    # The measured-only estimate is unconditional — it is the shrinkage
    # comparison in both modes.
    expect_true("log2FC_from_raw.S_vs_NS" %in% names(fr_single))

    fr_multi <- build_final_results_proteomics(
        pre = pre, summary_df = sdf, contrasts_df = prov_contrasts(),
        feature_id_col = "FeatureID", config = prot_config()
    )
    expect_true("log2FC_from_means.S_vs_NS" %in% names(fr_multi))
    # And it really is the difference of the two Mean cells, not a copy of the
    # consensus coefficient.
    expect_equal(fr_multi$log2FC_from_means.S_vs_NS,
                 fr_multi$Mean.S - fr_multi$Mean.NS)

    # Placement: log2FC.imputs stays adjacent to linearFC.imputs, and the two
    # model-free estimates sit together after it. Restoring log2FC_from_means
    # between them would break the P7 adjacency, which is how this regressed
    # the first time.
    nm <- names(fr_multi)
    i_lfc <- which(nm == "log2FC.imputs.S_vs_NS")
    expect_equal(nm[i_lfc + 1L], "linearFC.imputs.S_vs_NS")
    expect_true(which(nm == "log2FC_from_means.S_vs_NS") > i_lfc + 1L)
    expect_true(which(nm == "log2FC_from_raw.S_vs_NS") > i_lfc + 1L)
})


# -----------------------------------------------------------------------------
# P7 — linearFC_from_raw: the measured-only estimate on the linear scale
# -----------------------------------------------------------------------------

# The P7 final-results fixture, with two knobs. `unmeasured_arm` blanks the
# whole numerator group for p2, so the contrast has an arm that was never
# measured rather than merely one missing replicate. `observed` replaces the
# measured matrix outright, for cases that need particular group means.
raw_fc_fixture <- function(unmeasured_arm = FALSE, observed = NULL) {
    meta <- prov_meta()
    if (is.null(observed)) {
        observed <- matrix(c(10, 10, 12, 12,
                             8, NA, 9, 9),
                           nrow = 2, byrow = TRUE,
                           dimnames = list(c("p1", "p2"), meta$SampleID))
    }
    if (unmeasured_arm) observed["p2", c("S_1", "S_2")] <- NA
    imputed <- observed
    imputed["p2", "S_2"] <- 7.5
    if (unmeasured_arm) imputed["p2", "S_1"] <- 7.9

    sdf <- summarize_limma_mult_imputation(prot_runs(), prot_config())
    sdf <- sdf[match(c("p1", "p2"), sdf$FeatureID), , drop = FALSE]

    build_final_results_proteomics(
        pre = list(expr_filt = observed, expr_imp_single = imputed,
                   meta = meta, row_data = NULL),
        summary_df = sdf, contrasts_df = prov_contrasts(),
        feature_id_col = "FeatureID", config = prot_config()
    )
}

test_that("P7 linearFC_from_raw is the signed linear form of log2FC_from_raw", {
    fr <- raw_fc_fixture()
    expect_true("linearFC_from_raw.S_vs_NS" %in% names(fr))

    lfc <- fr$log2FC_from_raw.S_vs_NS
    # Hand-computed from the fixture, and written a second way (exp/log rather
    # than 2^ and ifelse) so the production formula cannot make this agree with
    # itself by construction.
    expected <- ifelse(lfc < 0, -exp(log(2) * abs(lfc)), exp(log(2) * lfc))
    expect_equal(fr$linearFC_from_raw.S_vs_NS, expected)

    # p1: S mean 10, NS mean 12 -> log2FC -2, i.e. 4-fold DOWN. The signed
    # convention writes that as -4, never as 0.25.
    expect_equal(lfc[1], -2)
    expect_equal(fr$linearFC_from_raw.S_vs_NS[1], -4)
})

test_that("P7 linearFC_from_raw is unrounded, unlike the modelled linearFC", {
    # linearFC.imputs goes through signif(x, 3); that rounding is what put
    # borderline features on the wrong side of the 1.5-fold cutoff (see
    # test-report-log2fc-rounding.R). The measured-only pair must not repeat it,
    # so p1 is given group means whose ratio does NOT survive 3 significant
    # figures: 2^0.1234 is 1.0893..., which would be stored as 1.09.
    meta <- prov_meta()
    awkward <- matrix(c(10.1234, 10.1234, 10, 10,
                        8, NA, 9, 9),
                      nrow = 2, byrow = TRUE,
                      dimnames = list(c("p1", "p2"), meta$SampleID))
    lin <- raw_fc_fixture(observed = awkward)$linearFC_from_raw.S_vs_NS[1]

    expect_false(isTRUE(all.equal(lin, signif(lin, 3))))
    expect_true(abs(lin - 1.09) > 1e-4)
})

test_that("P7 linearFC_from_raw sits immediately after log2FC_from_raw", {
    nm <- names(raw_fc_fixture())
    expect_equal(nm[which(nm == "log2FC_from_raw.S_vs_NS") + 1L],
                 "linearFC_from_raw.S_vs_NS")
})

test_that("P7 an arm with nothing measured is NA in both raw columns", {
    fr <- raw_fc_fixture(unmeasured_arm = TRUE)
    p2 <- fr[fr$FeatureID == "p2", ]

    expect_true(is.na(p2$log2FC_from_raw.S_vs_NS))
    expect_true(is.na(p2$linearFC_from_raw.S_vs_NS))
    # NA, not NaN: the group was never measured, the arithmetic did not fail.
    expect_false(is.nan(p2$log2FC_from_raw.S_vs_NS))
    # The modelled estimate is unaffected — it ran on the imputed matrix.
    expect_false(is.na(p2$log2FC.imputs.S_vs_NS))
    # And the fully measured feature still carries a number.
    expect_false(is.na(fr$linearFC_from_raw.S_vs_NS[fr$FeatureID == "p1"]))
})

test_that("P7 linearFC_from_raw is classified and ordered as a DE statistic", {
    skip_if_not_installed("openxlsx")
    # Columns the writer does not recognise as DE stats are treated as
    # annotations and land next to the ID at the front of the sheet. Two
    # observable consequences are pinned here: the DE header row carries the
    # SHORT stat name (only matched columns are rewritten that way), and the
    # column keeps its place beside log2FC_from_raw after the reorder.
    fr <- raw_fc_fixture()
    meta <- prov_meta()
    expr_de <- matrix(c(10, 10, 12, 12, 8, 7.5, 9, 9),
                      nrow = 2, byrow = TRUE,
                      dimnames = list(c("p1", "p2"), meta$SampleID))

    out_dir <- withr::local_tempdir()
    files <- write_final_results_excels_legacy_generic(
        final_results = fr, config = prot_config(), out_dir = out_dir,
        mode = "proteomics", id_col = "FeatureID", expr_for_de = expr_de,
        with_cutoffs = FALSE
    )
    f_de <- files[length(files)]
    skip_if(is.na(f_de) || !file.exists(f_de), "DE workbook was not written")

    # No annotation rows are requested, so the header sits just below the merged
    # contrast row. Locate it by its first cell rather than assuming a row
    # number, so a change to the banner rows does not silently read the wrong
    # line and pass.
    top <- openxlsx::readWorkbook(f_de, sheet = "Results", colNames = FALSE,
                                  rows = 1:3, skipEmptyRows = FALSE)
    hdr_row <- which(apply(top, 1, function(r) identical(as.character(r[[1]]), "FeatureID")))
    expect_length(hdr_row, 1L)
    hdr <- unlist(top[hdr_row, ], use.names = FALSE)

    expect_true("linearFC_from_raw" %in% hdr)
    expect_false(any(grepl("^linearFC_from_raw\\.", hdr)))
    expect_equal(hdr[which(hdr == "log2FC_from_raw") + 1L], "linearFC_from_raw")
})


# =============================================================================
# P8 — linearFC vs log2FC, each derived independently of the production code
#      These deliberately do NOT reuse the pipeline's own expression. The
#      expected values below are hand-computed constants, and the round trip is
#      written a second, different way (exp/log rather than 2^ and ifelse), so a
#      change to the production formula cannot make these tests agree with it by
#      construction.
# =============================================================================
test_that("P8 linearFC matches hand-computed constants for known log2FC values", {
    # Hand-computed, not derived from any formula in R/:
    #   log2FC  0      -> ratio 1        -> linearFC  1
    #   log2FC  1      -> ratio 2        -> linearFC  2
    #   log2FC  2      -> ratio 4        -> linearFC  4
    #   log2FC -1      -> ratio 0.5      -> 1/0.5 = 2   -> linearFC -2
    #   log2FC -2      -> ratio 0.25     -> 1/0.25 = 4  -> linearFC -4
    #   log2FC  0.585  -> ratio 1.5      -> linearFC  1.5   (log2(1.5)=0.5849625)
    #   log2FC -0.585  -> ratio 0.6667   -> linearFC -1.5
    #   log2FC -0.6833 -> ratio 0.62114  -> 1/0.62114 = 1.61 -> linearFC -1.61
    cases <- data.frame(
        log2FC   = c(0, 1, 2, -1, -2, 0.5849625, -0.5849625, -0.6833),
        expected = c(1, 2, 4, -2, -4, 1.5,       -1.5,       -1.61),
        stringsAsFactors = FALSE
    )

    de_tables <- list(A_vs_B = data.frame(
        FeatureID      = paste0("g", seq_len(nrow(cases))),
        log2FoldChange = cases$log2FC,
        pvalue         = 0.5,
        padj           = 0.5,
        stringsAsFactors = FALSE
    ))
    sdf <- build_rnaseq_summary_df(de_tables, list(p_cutoff = 0.05, linear_fc_cutoff = 1.5))

    expect_equal(sdf$log2FC.A_vs_B, cases$log2FC)
    expect_equal(sdf$linearFC.A_vs_B, cases$expected, tolerance = 1e-3)
})

test_that("P8 the two columns agree when each is derived on its own", {
    lfc <- seq(-6, 6, by = 0.013)
    de_tables <- list(A_vs_B = data.frame(
        FeatureID      = paste0("g", seq_along(lfc)),
        log2FoldChange = lfc,
        pvalue         = 0.5,
        padj           = 0.5,
        stringsAsFactors = FALSE
    ))
    sdf <- build_rnaseq_summary_df(de_tables, list(p_cutoff = 0.05, linear_fc_cutoff = 1.5))

    written_log2 <- sdf$log2FC.A_vs_B
    written_lin  <- sdf$linearFC.A_vs_B

    # Derivation A: log2FC -> linearFC, via exp/log rather than 2^ and ifelse
    ratio <- exp(written_log2 * log(2))
    derived_lin <- ratio
    below <- ratio < 1
    derived_lin[below] <- -1 / ratio[below]
    expect_equal(written_lin, signif(derived_lin, 3))

    # Derivation B: linearFC -> log2FC, independently of derivation A
    magnitude <- abs(written_lin)
    magnitude[magnitude < 1] <- 1 / magnitude[magnitude < 1]   # no-op guard
    derived_log2 <- log(magnitude, base = 2) * sign(written_lin)
    # signif(, 3) on linearFC caps the recoverable precision
    expect_equal(derived_log2, written_log2, tolerance = 1e-2)

    # And the signs must never disagree between the two columns
    expect_true(all(sign(written_lin) == sign(written_log2) |
                    written_log2 == 0))
})

test_that("P8 proteomics linearFC.imputs agrees with its own log2FC.imputs", {
    sdf <- summarize_limma_mult_imputation(prot_runs(), prot_config())

    written_log2 <- sdf$log2FC.imputs.S_vs_NS
    written_lin  <- sdf$linearFC.imputs.S_vs_NS

    ratio <- exp(written_log2 * log(2))
    derived_lin <- ratio
    below <- ratio < 1
    derived_lin[below] <- -1 / ratio[below]
    expect_equal(written_lin, signif(derived_lin, 3))
})


# =============================================================================
# P9 — log2FC_from_means: the model-free estimate, and shrinkage detection
# =============================================================================
test_that("P9 the naive log2FC is exactly the log ratio of the Mean columns", {
    means <- compute_group_mean_columns(prov_norm(), prov_meta(), "SampleID", prov_contrasts())
    naive <- compute_naive_log2fc_columns(means, prov_contrasts(), scale = "linear")

    expect_equal(colnames(naive), "S_vs_NS")
    # g1 normalized: S mean 100, NS mean 100 -> 0.  g2: 200 vs 800 -> -2.
    expect_equal(naive[["S_vs_NS"]], c(0, -2))
    # Recomputed by hand from the exported cells, which is the point of it
    expect_equal(naive[["S_vs_NS"]], log2(means$Mean.S / means$Mean.NS))
})

test_that("P9 on a log2 scale the naive log2FC is a difference, not a ratio", {
    log_means <- data.frame(Mean.S = c(10, 3), Mean.NS = c(8, 5),
                            row.names = c("p1", "p2"), check.names = FALSE)
    naive <- compute_naive_log2fc_columns(log_means, prov_contrasts(), scale = "log2")
    expect_equal(naive[["S_vs_NS"]], c(2, -2))
})

test_that("P9 a non-positive group mean gives NA, not -Inf", {
    lin_means <- data.frame(Mean.S = c(100, 0), Mean.NS = c(50, 50),
                            row.names = c("g1", "g2"), check.names = FALSE)
    naive <- compute_naive_log2fc_columns(lin_means, prov_contrasts(), scale = "linear")
    expect_equal(naive[["S_vs_NS"]][1], 1)
    expect_true(is.na(naive[["S_vs_NS"]][2]))
})

test_that("P9 a contrast with no matching Mean columns warns and is skipped", {
    means <- compute_group_mean_columns(prov_norm(), prov_meta(), "SampleID", prov_contrasts())
    other <- data.frame(Contrast_name = "X_vs_Y", Factor = "condition",
                        Numerator = "X", Denominator = "Y", stringsAsFactors = FALSE)
    expect_warning(res <- compute_naive_log2fc_columns(means, other, scale = "linear"),
                   "no group means for contrast")
    expect_null(res)
})

test_that("P9 the naive column lands next to log2FC in the exported table", {
    means <- compute_group_mean_columns(prov_norm(), prov_meta(), "SampleID", prov_contrasts())
    naive <- compute_naive_log2fc_columns(means, prov_contrasts(), scale = "linear")

    fr <- build_final_results_generic(
        summary_df     = prov_summary_df(),
        expr_df        = prov_raw(),
        contrasts_df   = prov_contrasts(),
        feature_id_col = "Gene",
        mode           = "rna",
        norm_expr      = prov_norm(),
        mean_cols      = means,
        naive_log2fc   = naive
    )

    nm <- names(fr)
    expect_equal(nm[which(nm == "log2FC.S_vs_NS") + 1L], "log2FC_from_means.S_vs_NS")
    expect_equal(nm[which(nm == "log2FC.S_vs_NS") + 2L], "linearFC.S_vs_NS")
    # Recomputable from the neighbouring Mean cells
    expect_equal(fr$log2FC_from_means.S_vs_NS, log2(fr$Mean.S / fr$Mean.NS))
})

test_that("P9 DESeq2 shrinkage is visible as a gap against log2FC_from_means", {
    skip_if_not_installed("DESeq2")

    meta <- data.frame(
        SampleID  = c("A1", "A2", "A3", "B1", "B2", "B3"),
        condition = c("A", "A", "A", "B", "B", "B"),
        stringsAsFactors = FALSE
    )
    contrasts_df <- data.frame(
        Contrast_name = "A_vs_B", Factor = "condition",
        Numerator = "A", Denominator = "B", stringsAsFactors = FALSE
    )

    # Deterministic fixture: half the genes well expressed, half at low counts.
    # Within each half, a third are unchanged and the rest move symmetrically up
    # and down, so median-of-ratios normalization has a stable baseline to sit
    # on (if every gene moved the same way, the size factors would absorb the
    # effect and nothing would be left to shrink).
    n_gene   <- 600L
    base     <- c(rep(2000, n_gene / 2), rep(8, n_gene / 2))
    true_lfc <- rep(rep(c(0, 1.5, -1.5), each = 100L), times = 2L)

    counts <- withr::with_seed(42, {
        m <- vapply(seq_len(6), function(j) {
            direction <- if (j <= 3) 0.5 else -0.5
            stats::rnbinom(n_gene, mu = base * 2^(true_lfc * direction), size = 20)
        }, numeric(n_gene))
        dimnames(m) <- list(paste0("g", seq_len(n_gene)), meta$SampleID)
        m
    })

    fit <- function(deseq_mode) {
        de_cfg <- list(method = "deseq2", deseq_mode = deseq_mode, p_cutoff = 0.05,
                       linear_fc_cutoff = 1.5, sample_col = "SampleID")
        de_res <- run_deseq2_de(counts, meta, contrasts_df, de_cfg)
        sdf <- build_rnaseq_summary_df(de_res$tables, de_cfg)
        names(sdf)[names(sdf) == "FeatureID"] <- "Gene"

        norm_counts <- deseq2_normalized_counts(de_res$dds)
        means <- compute_group_mean_columns(norm_counts, meta, "SampleID", contrasts_df)
        naive <- compute_naive_log2fc_columns(means, contrasts_df, scale = "linear")

        pre <- list(expr_filt = counts, meta = meta, row_data = NULL,
                    info = list(source_type = "matrix"))
        config <- list(modes = list(rna = list(
            de = de_cfg, excel = list(group_cv = TRUE)
        )))
        build_final_results_rnaseq(pre, sdf, contrasts_df, config = config,
                                   norm_counts = norm_counts)
    }

    fr_default <- suppressWarnings(fit("default"))
    fr_legacy  <- suppressWarnings(fit("legacy"))

    expect_true("log2FC_from_means.A_vs_B" %in% names(fr_default))

    # Only the genes that were actually made to move; unchanged genes have a
    # naive log2FC near zero, so the ratio below would be pure noise for them.
    moved <- true_lfc != 0
    high  <- which(moved & seq_len(n_gene) <= n_gene / 2)
    low   <- which(moved & seq_len(n_gene) >  n_gene / 2)

    shrink_ratio <- function(fr, idx) {
        median(abs(fr$log2FC.A_vs_B[idx]) /
               abs(fr$log2FC_from_means.A_vs_B[idx]), na.rm = TRUE)
    }

    # The naive column must recover the effect that was put in, on both halves
    expect_equal(median(abs(fr_default$log2FC_from_means.A_vs_B[high])), 1.5,
                 tolerance = 0.1)
    expect_equal(median(abs(fr_default$log2FC_from_means.A_vs_B[low])), 1.5,
                 tolerance = 0.2)

    # Default mode does not shrink: the model estimate tracks the naive one
    expect_gt(shrink_ratio(fr_default, high), 0.95)
    expect_gt(shrink_ratio(fr_default, low),  0.95)

    # betaPrior pulls estimates towards zero. The naive column is model-free and
    # does not move, so the ratio drops — and it drops further where the counts
    # are low, which is where the prior has the most say.
    expect_lt(shrink_ratio(fr_legacy, low), 0.90)
    expect_lt(shrink_ratio(fr_legacy, low), shrink_ratio(fr_legacy, high))
    expect_gt(shrink_ratio(fr_legacy, high), 0.90)
})


# =============================================================================
# P10 — the analyst-facing shrinkage alert
# =============================================================================
shrink_table <- function(model_lfc, naive_lfc, padj) {
    data.frame(
        Gene                       = paste0("g", seq_along(model_lfc)),
        log2FC.S_vs_NS             = model_lfc,
        log2FC_from_means.S_vs_NS  = naive_lfc,
        linearFC.S_vs_NS           = signif(ifelse(model_lfc >= 0, 2^model_lfc,
                                                   -1 * (2^-model_lfc)), 3),
        pvalue.S_vs_NS             = padj,
        padj.S_vs_NS               = padj,
        stringsAsFactors           = FALSE,
        check.names                = FALSE
    )
}

# 100 features with a real effect, 100 null ones. The null half exists to prove
# it cannot drag the verdict either way (its ratio is 0/0-ish by construction).
shrink_fixture <- function(factor_applied = 1) {
    naive <- c(rep(c(2, -2), each = 50L), rep(c(0.002, -0.002), each = 50L))
    model <- naive * factor_applied
    padj  <- c(rep(1e-6, 100L), rep(0.9, 100L))
    shrink_table(model, naive, padj)
}

test_that("P10 a healthy fit is not flagged", {
    chk <- check_log2fc_shrinkage(shrink_fixture(1), "S_vs_NS", mode = "rna")
    expect_equal(chk$flag, "ok")
    expect_equal(chk$median_ratio, 1)
    expect_equal(chk$n_considered, 100)   # the null half is excluded by the floor
    expect_equal(chk$frac_flat, 0)
})

test_that("P10 ordinary betaPrior-scale shrinkage is not flagged", {
    # ~0.85 is what DESeq2 betaPrior produced in the P9 fixture; that is normal
    # behaviour and must not fire the alert.
    chk <- check_log2fc_shrinkage(shrink_fixture(0.85), "S_vs_NS", mode = "rna")
    expect_equal(chk$flag, "ok")
    expect_equal(chk$median_ratio, 0.85)
})

test_that("P10 heavy shrinkage is flagged as 'shrunk'", {
    chk <- check_log2fc_shrinkage(shrink_fixture(0.3), "S_vs_NS", mode = "rna")
    expect_equal(chk$flag, "shrunk")
    expect_equal(chk$median_ratio, 0.3)
    expect_equal(chk$frac_flat, 0)        # shrunk, but not flattened to zero
})

test_that("P10 a collapse to zero is flagged as 'collapsed'", {
    chk <- check_log2fc_shrinkage(shrink_fixture(1e-5), "S_vs_NS", mode = "rna")
    expect_equal(chk$flag, "collapsed")
    expect_equal(chk$frac_flat, 1)
    # Every significant feature sits at log2FC ~ 0: the x = 0 volcano stripe
    expect_equal(chk$frac_sig_flat, 1)
    expect_equal(chk$n_significant, 100)
})

test_that("P10 the x = 0 stripe is detected even when the median ratio looks fine", {
    # Most features are estimated correctly, so the median ratio is 1, but a
    # block of significant features has been flattened. The median would miss
    # this; the stripe check must not.
    naive <- rep(c(2, -2), each = 100L)
    model <- naive
    model[1:30] <- 0                       # flattened, and significant below
    padj  <- c(rep(1e-6, 100L), rep(1e-6, 100L))

    chk <- check_log2fc_shrinkage(shrink_table(model, naive, padj), "S_vs_NS", mode = "rna")
    expect_equal(chk$median_ratio, 1)      # the median is blind to it
    expect_equal(chk$frac_sig_flat, 0.15)  # 30 of 200 significant features
    expect_equal(chk$flag, "collapsed")
})

test_that("P10 null features cannot trigger the alert on their own", {
    # This is the evm.TU.ptg000675l_np1212.2 situation: both estimates ~0, so
    # their ratio is unstable and meaningless. The floor must exclude them.
    naive <- rep(c(0.005, -0.005), each = 100L)
    model <- naive / 4.6                   # a ratio of ~0.22, from noise alone
    chk <- check_log2fc_shrinkage(shrink_table(model, naive, rep(0.99, 200L)),
                                  "S_vs_NS", mode = "rna")
    expect_equal(chk$n_considered, 0)
    expect_true(is.na(chk$median_ratio))
    expect_equal(chk$flag, "ok")
})

test_that("P10 the check is skipped, not errored, when the columns are absent", {
    df <- prov_summary_df()                # has log2FC but no log2FC_from_means
    expect_null(check_log2fc_shrinkage(df, "S_vs_NS", mode = "rna"))
    expect_null(check_log2fc_shrinkage(df, "S_vs_NS", mode = "metabolomics"))
})

test_that("P10 the alert names the contrast, the symptom and the volcano stripe", {
    chk <- check_log2fc_shrinkage(shrink_fixture(1e-5), "S_vs_NS", mode = "rna")
    expect_warning(warn_log2fc_shrinkage(chk, mode = "rna"), "S_vs_NS")
    expect_warning(warn_log2fc_shrinkage(chk, mode = "rna"), "COLLAPSED")
    expect_warning(warn_log2fc_shrinkage(chk, mode = "rna"), "x = 0")
    expect_warning(warn_log2fc_shrinkage(chk, mode = "rna"), "log2fc_shrinkage_check.tsv")

    # A healthy run reports, but does not warn
    ok <- check_log2fc_shrinkage(shrink_fixture(1), "S_vs_NS", mode = "rna")
    expect_silent(suppressMessages(warn_log2fc_shrinkage(ok, mode = "rna")))
})

test_that("P10 proteomics column naming resolves too", {
    df <- data.frame(
        FeatureID                      = paste0("p", 1:4),
        `log2FC.imputs.S_vs_NS`        = c(2, -2, 2, -2),
        # The proteomics shrinkage check compares the model estimate against
        # the measured-values estimate, not against a difference of the
        # model's own means (which would be the same number by construction).
        `log2FC_from_raw.S_vs_NS`      = c(2, -2, 2, -2),
        `padj.imputs.S_vs_NS`          = 1e-6,
        stringsAsFactors = FALSE, check.names = FALSE
    )
    chk <- check_log2fc_shrinkage(df, "S_vs_NS", mode = "proteomics")
    expect_equal(chk$median_ratio, 1)
    expect_equal(chk$flag, "ok")
})


# =============================================================================
# P6 — the "How to read" sheet documents what each mode actually emits
# =============================================================================
test_that("P6 provenance notes cover every column family the mode emits", {
    rna <- build_provenance_notes("rna")
    expect_true(all(c("<sample>", "<sample>.norm", "Mean.<group>", "CV.<group>",
                      "log2FC.<contrast>", "log2FC_from_means.<contrast>",
                      "linearFC.<contrast>") %in% rna$glossary$Column))

    prot <- build_provenance_notes("proteomics")
    expect_true(all(c("<sample>", "<sample>.norm", "Mean.<group>", "CV.<group>",
                      "log2FC.imputs.<contrast>", "log2FC_from_raw.<contrast>",
                      "linearFC_from_raw.<contrast>",
                      "Mean.raw.<group>", "N.observed.<group>",
                      "linearFC.imputs.<contrast>") %in% prot$glossary$Column))
    # Under single imputation too: the measured-only pair does not depend on how
    # many times the pipeline imputed.
    expect_true("linearFC_from_raw.<contrast>" %in%
                    build_provenance_notes("proteomics",
                                           multi_imputation = FALSE)$glossary$Column)

    # The glossary must describe the workbook it is bound into, and the two
    # imputation modes produce different workbooks.
    expect_true("log2FC_from_means.<contrast>" %in% prot$glossary$Column)
    prot_single <- build_provenance_notes("proteomics", multi_imputation = FALSE)
    expect_false("log2FC_from_means.<contrast>" %in% prot_single$glossary$Column)

    # Under multi-imputation the notes must say the Mean. columns are one run
    # and log2FC.imputs is the consensus — the whole point of the distinction.
    expect_true(any(grepl("consensus across every imputation run", prot$notes)))
    expect_true(any(grepl("multi_imputation", prot$notes)))
    # Under single imputation they must say step 1 reproduces it exactly.
    expect_true(any(grepl("reproduces it exactly", prot_single$notes)))
    expect_false(any(grepl("consensus across every imputation run", prot_single$notes)))

    # Both must name the shrinkage comparison the naive column exists for
    expect_true(any(grepl("shrinkage", rna$notes)))
    expect_true(any(grepl("shrinkage", prot$notes)))

    # Both must state the signed-reciprocal rule and say the two log2FC columns
    # are not expected to agree to the last digit
    expect_true(any(grepl("signed linear fold change", rna$glossary$Meaning)))
    expect_true(any(grepl("agree closely|can differ", rna$notes)))
    expect_true(any(grepl("differ for two reasons", prot$notes)))

    # Unknown modes still get a usable glossary rather than an error
    expect_s3_class(build_provenance_notes("something_else")$glossary, "data.frame")
})

test_that("P6 a vsn run gets one note on the scale, first, and nothing else changes", {
    # The glossary calls the values log2 intensities and the fold changes log2;
    # in a vsn run they are generalized-log2. One paragraph says so, ahead of
    # the numbered steps that use those words. Everything else on the sheet has
    # to stay exactly as it is for the other normalization methods.
    for (mi in c(TRUE, FALSE)) {
        plain <- build_provenance_notes("proteomics", multi_imputation = mi)
        label <- paste("multi_imputation =", mi)

        expect_identical(build_provenance_notes("proteomics", multi_imputation = mi,
                                                vsn = FALSE), plain, info = label)

        with_vsn <- build_provenance_notes("proteomics", multi_imputation = mi, vsn = TRUE)
        expect_identical(with_vsn$glossary, plain$glossary, info = label)
        expect_identical(with_vsn$notes[-1], plain$notes, info = label)
        expect_match(with_vsn$notes[1], "generalized-log2", fixed = TRUE, info = label)
        expect_match(with_vsn$notes[1], "cutoff is applied to fold changes on this scale",
                     fixed = TRUE, info = label)
        expect_match(with_vsn$notes[1], "CV.<group> columns are not written",
                     fixed = TRUE, info = label)

        # The pipeline's call and the workbook's formula are two comparisons.
        # Under multi-imputation only the formula uses the value in the row.
        pooled <- grepl("was not decided on the pooled linearFC.imputs shown here",
                        with_vsn$notes[1], fixed = TRUE)
        expect_identical(pooled, mi, info = label)
        # The Final_results_DE workbook has this sheet but no manual_cutoffs
        # column, so the note may only say what such a column does where it exists.
        expect_match(with_vsn$notes[1], "workbook with a manual_cutoffs column",
                     fixed = TRUE, info = label)
        expect_false(grepl("the manual_cutoffs formulas", with_vsn$notes[1], fixed = TRUE),
                     info = label)

        # log2FC.imputs is pooled across runs on the linear scale. Calling every
        # log2FC column a difference of glog2 values is wrong under
        # multi-imputation, and log2FC_from_means exists only there.
        expect_false(grepl("Every log2FC column", with_vsn$notes[1], fixed = TRUE), info = label)
        expect_identical(grepl("log2FC.imputs is log2 of the mean, over the runs",
                               with_vsn$notes[1], fixed = TRUE), mi, info = label)
        expect_identical(grepl("_from_means", with_vsn$notes[1], fixed = TRUE), mi, info = label)
        expect_match(with_vsn$notes[1], "signed form of its log2FC", fixed = TRUE, info = label)

        # Imported statistics were computed upstream, on a scale this pipeline
        # does not know. The note must say that: neither that they are on the
        # vsn scale, nor that they are not.
        imported <- build_provenance_notes("proteomics", multi_imputation = mi, vsn = TRUE,
                                           precomputed_de = TRUE)
        expect_identical(imported$notes[-1], plain$notes, info = label)
        expect_match(imported$notes[1],
                     "Their scale was decided upstream and is not known to this pipeline",
                     fixed = TRUE, info = label)
        expect_false(grepl("not on the vsn scale", imported$notes[1], fixed = TRUE),
                     info = label)
        # ...and no statement about how log2FC.imputs was computed.
        expect_false(grepl("log2FC.imputs is", imported$notes[1], fixed = TRUE), info = label)
        expect_identical(grepl("_from_means", imported$notes[1], fixed = TRUE), mi, info = label)
        # Without vsn the flag changes nothing.
        expect_identical(build_provenance_notes("proteomics", multi_imputation = mi,
                                                precomputed_de = TRUE), plain, info = label)
    }

    # The flag describes a proteomics setting; another mode's sheet ignores it.
    expect_identical(build_provenance_notes("rna", vsn = TRUE), build_provenance_notes("rna"))
})

test_that("P6 the proteomics glossary separates measured from model-input values", {
    mean_of <- function(notes, col) notes$glossary$Meaning[notes$glossary$Column == col]

    for (mi in c(TRUE, FALSE)) {
        p <- build_provenance_notes("proteomics", multi_imputation = mi)
        label <- paste("multi_imputation =", mi)

        # <sample> is what was measured, and a blank means not observed.
        expect_match(mean_of(p, "<sample>"), "before imputation", label = label)
        expect_match(mean_of(p, "<sample>"), "not measured", label = label)

        # .norm is the model input, and must say plainly that a value there may
        # have been generated rather than measured. Reading it as a second
        # measured block is the misreading this wording exists to prevent.
        expect_match(mean_of(p, "<sample>.norm"), "filled in", label = label)
        expect_match(mean_of(p, "<sample>.norm"), "measured or generated", label = label)

        # Mean.<group> summarises the exported .norm block, not the measured one.
        expect_match(mean_of(p, "Mean.<group>"), "\\.norm", label = label)
        expect_match(mean_of(p, "Mean.<group>"), "includes imputed values", label = label)

        # Mean.raw./N.observed. are the measured-only counterparts.
        expect_match(mean_of(p, "Mean.raw.<group>"), "Pre-imputation", label = label)
        expect_match(mean_of(p, "N.observed.<group>"), "actually measured", label = label)

        # And the measured-only fold change names its source column, so the
        # linear and log2 forms cannot be read as independent estimates.
        expect_match(mean_of(p, "linearFC_from_raw.<contrast>"), "log2FC_from_raw",
                     label = label)
    }
})

# ---------------------------------------------------------------------------
# P9 — a contrast name with spaces must not silently skip the shrinkage check
#
# Proteomics strips spaces from contrast names (normalize_contrast_name), so
# every reader looks for "log2FC_from_raw.AvsB". The builder used to write the
# column with the raw name, "log2FC_from_raw.A vs B". The two never met: the
# membership test in check_log2fc_shrinkage() failed, the contrast was dropped,
# and no warning and no log2fc_shrinkage_check.tsv were produced for it — with
# nothing in the run log to say the check had not run.
# ---------------------------------------------------------------------------

spaced_contrasts <- function() {
    data.frame(
        Contrast_name = "S vs NS",
        Factor        = "condition",
        Numerator     = "S",
        Denominator   = "NS",
        stringsAsFactors = FALSE
    )
}

# The DE step keys its own tables on the contrast name as the user wrote it, and
# summarize_limma_mult_imputation() normalizes it on the way into summary_df. To
# exercise the spaced-name path end to end the runs have to carry the spaced
# name too, otherwise summary_df comes back keyed on S_vs_NS and nothing lines up.
spaced_prot_runs <- function(n_runs = 3) {
    lapply(prot_runs(n_runs), function(run) {
        names(run) <- "S vs NS"
        run
    })
}

test_that("P9 the raw column is keyed the way get_contrast_cols reads it", {
    cols <- get_contrast_cols("S vs NS", mode = "proteomics")
    expect_equal(cols$log2fc_raw, "log2FC_from_raw.SvsNS")
    # For proteomics the raw column IS the shrinkage comparison — the means
    # column is a different column with a different job.
    expect_equal(cols$log2fc_check, cols$log2fc_raw)
    expect_equal(cols$log2fc_means, "log2FC_from_means.SvsNS")
    expect_false(identical(cols$log2fc_check, cols$log2fc_means))

    # RNA has no measured-only estimate, so the two coincide there.
    rna_cols <- get_contrast_cols("S_vs_NS", mode = "rna")
    expect_equal(rna_cols$log2fc_check, rna_cols$log2fc_means)

    # RNA keeps spaces, so its key is the contrast name unchanged.
    expect_equal(get_contrast_cols("S vs NS", mode = "rna")$log2fc_raw,
                 "log2FC_from_raw.S vs NS")
})

test_that("P9 a spaced proteomics contrast still produces the raw column", {
    meta <- prov_meta()
    observed <- matrix(c(10, 10, 12, 12,
                         8, NA, 9, 9),
                       nrow = 2, byrow = TRUE,
                       dimnames = list(c("p1", "p2"), meta$SampleID))
    imputed <- observed
    imputed["p2", "S_2"] <- 7.5

    pre <- list(expr_filt = observed, expr_imp_single = imputed, meta = meta,
                row_data = NULL)
    sdf <- summarize_limma_mult_imputation(spaced_prot_runs(), prot_config())
    sdf <- sdf[match(c("p1", "p2"), sdf$FeatureID), , drop = FALSE]

    # The DE step normalized the name on the way in, so the stat columns are
    # already keyed on SvsNS.
    expect_true("log2FC.imputs.SvsNS" %in% names(sdf))

    fr <- build_final_results_proteomics(
        pre = pre, summary_df = sdf, contrasts_df = spaced_contrasts(),
        feature_id_col = "FeatureID", config = prot_config()
    )

    nm <- names(fr)
    # Written under the normalized key...
    expect_true("log2FC_from_raw.SvsNS" %in% nm)
    # ...and never under the raw one, which no reader looks for.
    expect_false("log2FC_from_raw.S vs NS" %in% nm)

    # And the check can now actually reach it end to end.
    chk <- check_log2fc_shrinkage(de_stats = fr, contrasts = "S vs NS",
                                  mode = "proteomics")
    expect_false(is.null(chk))
})

test_that("P9 the shrinkage check reaches a spaced contrast instead of skipping it", {
    # Model estimates flattened to a tenth of the measured ones: the check must
    # see the pair and flag it. Before the fix it returned NULL for this
    # contrast because the raw column name did not match.
    de_stats <- data.frame(
        FeatureID                  = paste0("p", 1:6),
        `log2FC.imputs.SvsNS`      = c(0.2, -0.2, 0.3, -0.3, 0.25, -0.25),
        `log2FC_from_raw.SvsNS`    = c(2, -2, 3, -3, 2.5, -2.5),
        `padj.imputs.SvsNS`        = rep(0.01, 6),
        check.names = FALSE, stringsAsFactors = FALSE
    )

    check <- check_log2fc_shrinkage(
        de_stats = de_stats, contrasts = "S vs NS", mode = "proteomics"
    )

    expect_false(is.null(check))
    expect_equal(nrow(check), 1L)
    expect_equal(check$contrast, "S vs NS")   # reported as the user wrote it
    expect_true(check$flag %in% c("shrunk", "collapsed"))
})

test_that("P9 the warning names the columns the mode actually writes", {
    check <- data.frame(
        contrast = "S vs NS", n_considered = 6L, median_ratio = 0.1,
        frac_flat = 0, n_significant = 6L, frac_sig_flat = 0,
        flag = "shrunk", stringsAsFactors = FALSE
    )

    msg <- tryCatch({
        warn_log2fc_shrinkage(check, mode = "proteomics")
        NA_character_
    }, warning = function(w) conditionMessage(w))

    expect_false(is.na(msg))
    # Points at columns that exist in a proteomics workbook...
    expect_true(grepl("log2FC.imputs.SvsNS", msg, fixed = TRUE))
    expect_true(grepl("log2FC_from_raw.SvsNS", msg, fixed = TRUE))
    # ...and never at log2FC_from_means, which proteomics no longer emits.
    expect_false(grepl("log2FC_from_means", msg, fixed = TRUE))
})
