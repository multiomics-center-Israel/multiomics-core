# Tests for de$block_col / duplicateCorrelation blocking in the limma path
# test-proteomics-de-blocking.R

make_block_meta <- function() {
    data.frame(
        SampleName = c("L1_ctl", "L1_trt", "L2_ctl", "L2_trt", "L3_ctl", "L3_trt"),
        Group      = rep(c("ctl", "trt"), times = 3),
        Line       = rep(c("L1", "L2", "L3"), each = 2),
        stringsAsFactors = FALSE
    )
}

block_cfg <- function(block_col = "Line") {
    list(de = list(block_col = block_col))
}

test_that("resolve_de_block returns NULL when no block_col is configured", {
    expect_null(resolve_de_block(make_block_meta(), list(de = list()), "SampleName"))
    expect_null(resolve_de_block(make_block_meta(), block_cfg(""), "SampleName"))
})

test_that("resolve_de_block returns a factor aligned to sample order", {
    blk <- resolve_de_block(make_block_meta(), block_cfg(), "SampleName")
    expect_s3_class(blk, "factor")
    expect_length(blk, 6)
    expect_equal(nlevels(blk), 3)
    # order must follow the metadata rows, not the sorted level order
    expect_equal(as.character(blk), rep(c("L1", "L2", "L3"), each = 2))
})

test_that("resolve_de_block rejects a missing column", {
    expect_error(
        resolve_de_block(make_block_meta(), block_cfg("Donor"), "SampleName"),
        "not in the sample metadata"
    )
})

test_that("resolve_de_block rejects NA block labels", {
    meta <- make_block_meta()
    meta$Line[2] <- NA
    expect_error(
        resolve_de_block(meta, block_cfg(), "SampleName"),
        "missing values"
    )
})

test_that("resolve_de_block rejects a single-level block", {
    meta <- make_block_meta()
    meta$Line <- "only_one"
    expect_error(
        resolve_de_block(meta, block_cfg(), "SampleName"),
        "single level"
    )
})

test_that("resolve_de_block rejects a block with one sample per level", {
    expect_error(
        resolve_de_block(make_block_meta(), block_cfg("SampleName"), "SampleName"),
        "no two samples share a block"
    )
})

test_that("blocking recovers a paired effect that the unpaired fit misses", {
    skip_if_not_installed("limma")

    # Six samples, three blocks. A large per-block offset swamps a small but
    # perfectly consistent treatment effect, which is what blocking is for.
    withr::with_seed(42, {
        n_feat <- 300
        meta <- make_block_meta()
        block_offset <- rep(c(0, 4, 8), each = 2)
        treat_effect <- rep(c(0, 1), times = 3)

        expr <- matrix(rnorm(n_feat * 6, sd = 0.2), nrow = n_feat)
        expr <- sweep(expr, 2, block_offset, "+")
        expr[1:50, ] <- expr[1:50, ] + matrix(rep(treat_effect, each = 50), nrow = 50)
        rownames(expr) <- paste0("PROT", seq_len(n_feat))
        colnames(expr) <- meta$SampleName
    })

    design <- stats::model.matrix(~ 0 + factor(meta$Group))
    colnames(design) <- c("ctl", "trt")
    cm <- limma::makeContrasts(trt - ctl, levels = design)

    unpaired <- limma::eBayes(limma::contrasts.fit(limma::lmFit(expr, design), cm))
    blk <- resolve_de_block(meta, block_cfg(), "SampleName")
    dup <- limma::duplicateCorrelation(expr, design, block = blk)
    blocked <- limma::eBayes(limma::contrasts.fit(
        limma::lmFit(expr, design, block = blk, correlation = dup$consensus), cm))

    n_sig <- function(fit) sum(limma::topTable(fit, number = Inf)$adj.P.Val <= 0.05)

    expect_gt(dup$consensus, 0.5)
    expect_gt(n_sig(blocked), n_sig(unpaired))
    expect_equal(unique(unpaired$df.residual), unique(blocked$df.residual))
})

# --- assert_block_not_in_design(): blocks the design already separates ------

group_design <- function(group) {
    stats::model.matrix(~ 0 + factor(group))
}

test_that("assert_block_not_in_design passes a block crossed with condition", {
    meta <- make_block_meta()
    blk <- factor(meta$Line)
    expect_identical(
        assert_block_not_in_design(group_design(meta$Group), blk, "Line"), blk)
})

test_that("assert_block_not_in_design refuses one block per condition", {
    # One subject per condition: the condition already tells the blocks apart.
    group <- rep(c("ctl", "trt"), each = 3)
    blk <- factor(rep(c("S1", "S2"), each = 3))
    expect_error(
        assert_block_not_in_design(group_design(group), blk, "Subject"),
        "already encoded in the design")
})

test_that("the refused case is exactly the one limma zeroes", {
    skip_if_not_installed("limma")
    group <- rep(c("ctl", "trt"), each = 3)
    blk <- factor(rep(c("S1", "S2"), each = 3))
    expr <- withr::with_seed(1, matrix(rnorm(20 * 6), nrow = 20))
    expect_warning(
        dc <- limma::duplicateCorrelation(expr, group_design(group), block = blk),
        "already encoded")
    expect_equal(dc$consensus.correlation, 0)
})

test_that("assert_block_not_in_design passes several blocks nested per condition", {
    # Technical replicates of two lines per condition: limma estimates a
    # correlation here, so the check must not refuse it.
    group <- rep(c("ctl", "trt"), each = 4)
    blk <- factor(rep(c("L1", "L2", "L3", "L4"), each = 2))
    expect_identical(
        assert_block_not_in_design(group_design(group), blk, "Line"), blk)
})

test_that("assert_block_not_in_design passes when only some blocks cross", {
    # L1 and L2 seen under both conditions; L3 and L4 under one each.
    group <- c("ctl", "trt", "ctl", "trt", "ctl", "ctl", "trt", "trt")
    blk <- factor(c("L1", "L1", "L2", "L2", "L3", "L3", "L4", "L4"))
    expect_identical(
        assert_block_not_in_design(group_design(group), blk, "Line"), blk)
})

test_that("assert_block_not_in_design checks the full design, batch included", {
    # Each block is exactly one batch, so with batch in the design the
    # design already tells the blocks apart.
    group <- rep(c("ctl", "trt"), times = 4)
    batch <- rep(c("B1", "B2", "B3", "B4"), each = 2)
    design <- stats::model.matrix(~ 0 + factor(group) + factor(batch))
    expect_error(
        assert_block_not_in_design(design, factor(batch), "Line"),
        "already encoded in the design")
    # The same blocks without batch in the design are fine.
    expect_silent(assert_block_not_in_design(group_design(group), factor(batch), "Line"))
})

# --- run_limma_proteomics(): the encoded block reaches the fit -------------
# Regression for the silent unblocked fit: before assert_block_not_in_design()
# was wired in, the encoded case below ran to completion, limma warned and set
# the correlation to zero, and the run still reported blocking.

make_fit_fixture <- function(subject) {
    samples <- sprintf("S%02d", 1:6)
    expr <- withr::with_seed(11, matrix(rnorm(40 * 6, mean = 20, sd = 0.3), nrow = 40))
    rownames(expr) <- paste0("P", seq_len(40))
    colnames(expr) <- samples
    list(
        expr = expr,
        meta = data.frame(SampleName = samples,
                          Group = rep(c("Ctrl", "Trt"), each = 3),
                          Subject = subject, stringsAsFactors = FALSE),
        prot_tbl = data.frame(Protein.Group = rownames(expr),
                              Protein.Names = rownames(expr), Genes = rownames(expr),
                              First.Protein.Description = rownames(expr),
                              stringsAsFactors = FALSE),
        contrasts_df = data.frame(Contrast_name = "Trt_vs_Ctrl", Factor = "Group",
                                  Numerator = "Trt", Denominator = "Ctrl",
                                  stringsAsFactors = FALSE)
    )
}

fit_cfg <- function() {
    list(modes = list(proteomics = list(
        effects    = list(samples = "SampleName", color = "Group"),
        id_columns = list(protein_id = "Protein.Group", sample_col = "SampleName",
                          protein_annot = c("Protein.Group", "Protein.Names", "Genes",
                                            "First.Protein.Description")),
        de_table   = list(id_col = "FeatureID"),
        de         = list(method = "limma", p_adjust_method = "BH",
                          block_col = "Subject")
    )))
}

run_fit_fixture <- function(fx) {
    run_limma_proteomics(expr_imp = fx$expr, meta = fx$meta,
                         contrasts_df = fx$contrasts_df, prot_tbl = fx$prot_tbl,
                         cfg = fit_cfg())
}

test_that("run_limma_proteomics stops on a block the design already encodes", {
    skip_if_not_installed("limma")
    # One subject per condition: the condition tells the subjects apart.
    fx <- make_fit_fixture(rep(c("A", "B"), each = 3))
    expect_error(run_fit_fixture(fx), "already encoded in the design")
})

test_that("run_limma_proteomics still blocks on a valid crossed design", {
    skip_if_not_installed("limma")
    # Control: each subject seen under both conditions.
    fx <- make_fit_fixture(c("A", "B", "C", "A", "B", "C"))
    design <- stats::model.matrix(~ 0 + factor(fx$meta$Group))
    expected <- limma::duplicateCorrelation(fx$expr, design,
                                            block = fx$meta$Subject)$consensus
    if (!is.finite(expected)) skip("duplicateCorrelation consensus not finite on this fixture")
    expect_message(res <- run_fit_fixture(fx),
                   sprintf("consensus within-block correlation = %.3f", expected),
                   fixed = TRUE)
    expect_named(res$de_tables, "Trt_vs_Ctrl")
})
