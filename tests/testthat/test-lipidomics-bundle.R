# Lipidomics omics bundle (R/domain/lipidomics/16_bundle.R) and the DE record
# it relies on (run_lipidomics_de(): contrasts and de_input).
#
# All data are synthetic and seeded. DE values are compared with references
# computed here, independently of the pipeline: limma on a design written out
# by hand, stats::t.test() on vectors taken by hand. Plot objects are stand-ins
# with a ggplot class.

# Four subjects measured in A and in B, plus two pooled QC samples that
# lipid_biological_pre() sets aside. The first 4 of 12 lipids are doubled in
# B. expr_raw has one more lipid than the filtered matrices, as the pre
# contract allows.
lipid_bundle_fixture <- function() {
    ids     <- c(sprintf("S%d", 1:8), "Pool1", "Pool2")
    cond    <- c(rep(c("A", "B"), each = 4), "Pool", "Pool")
    subject <- c(rep(sprintf("P%d", 1:4), 2), NA, NA)
    feats   <- sprintf("L%02d", 1:12)
    lg <- withr::with_seed(41, {
        m <- matrix(stats::rnorm(12 * 10, mean = 12, sd = 0.4), nrow = 12)
        m[1:4, cond == "B"] <- m[1:4, cond == "B"] + 1
        m
    })
    dimnames(lg) <- list(feats, ids)
    lin <- 2^lg
    raw <- rbind(lin, L99 = rep(0, 10))
    work <- t(scale(t(lg)))
    attributes(work)[c("scaled:center", "scaled:scale")] <- NULL
    eval_tbl <- data.frame(method = "none", median_rsd = 0.1, stringsAsFactors = FALSE)
    attr(eval_tbl, "matrices") <- list(none = lin)
    list(
        expr_raw = raw, expr_filt = lin, expr_log = lg, expr_norm_lin = lin,
        expr_work = work,
        meta = data.frame(sample_id = ids, condition = cond, subject = subject,
                          stringsAsFactors = FALSE),
        row_data = data.frame(feature_id = feats, lipid_class = rep(c("PC", "TG"), 6),
                              shorthand_name = paste0("PC ", 30 + seq_along(feats), ":1"),
                              stringsAsFactors = FALSE),
        pool_matrix = lin[, c("Pool1", "Pool2")],
        info = list(mode = "lipidomics",
                    normalization = list(sample_norm = "none", transform = "log2",
                                         scaling = "auto", pseudocount = 1)),
        normalization_eval = eval_tbl
    )
}

lipid_bundle_config <- function(method = "limma", contrasts = list("B - A"), ...) {
    de <- utils::modifyList(
        list(method = method, condition_column = "condition", contrasts = contrasts,
             p_cutoff = 0.05, linear_fc_cutoff = 1.5),
        list(...))
    list(
        project = list(dir = tempdir(), name = "Demo", analysis_round = "R1"),
        modes = list(lipidomics = list(
            effects = list(samples = "sample_id", color = "condition"),
            normalization = list(transform = "log2", scaling = "auto"),
            de = de)),
        .config_path = "/home/someone/config.yaml",
        .config_mtime = 0
    )
}

# The biological-samples view, as the pipeline's lipid_pre_bio target builds it.
lipid_bio <- function(cfg = lipid_bundle_config()) {
    suppressMessages(lipid_biological_pre(lipid_bundle_fixture(), cfg))
}

run_lipid_de <- function(pre, cfg) suppressMessages(run_lipidomics_de(pre, cfg))

gg_stub <- function() structure(list(), class = c("gg", "ggplot"))

without_fit <- function(tbl) {
    attr(tbl, "fit") <- NULL
    tbl
}

bio_ids <- sprintf("S%d", 1:8)


# --- the DE record ----------------------------------------------------------

test_that("unpaired limma records what it tested, and its values are limma's own", {
    skip_if_not_installed("limma")
    cfg <- lipid_bundle_config("limma")
    pre <- lipid_bio(cfg)
    res <- run_lipid_de(pre, cfg)

    expect_identical(res$contrasts,
                     data.frame(label = "B_vs_A", expression = "B - A",
                                condition_column = "condition", stringsAsFactors = FALSE))
    # The same labels and expressions as the resolver the class analysis and
    # the Shiny payload read, and the keys of the tables.
    expect_identical(res$contrasts[c("label", "expression")],
                     lipid_contrast_table(cfg$modes$lipidomics)[c("label", "expression")])
    expect_named(res$de_tables, res$contrasts$label)
    expect_identical(res$de_input, list(matrix = "expr_log", samples = bio_ids))
    expect_identical(res$fold_change_from, "limma_model")

    # Baseline: limma on a design written out by hand, biological samples only.
    condition <- factor(pre$meta$condition)
    design <- stats::model.matrix(~ 0 + condition)
    colnames(design) <- levels(condition)
    fit <- limma::eBayes(limma::contrasts.fit(
        limma::lmFit(pre$expr_log, design), limma::makeContrasts(B - A, levels = design)))
    ref <- limma::topTable(fit, coef = 1, number = Inf, sort.by = "none")
    tbl <- res$de_tables$B_vs_A
    expect_identical(tbl$feature_id, rownames(pre$expr_log))
    expect_equal(tbl$logFC, ref$logFC)
    expect_equal(tbl$P.Value, ref$P.Value)
    expect_equal(tbl$adj.P.Val, ref$adj.P.Val)
})

test_that("an unpaired t-test records the same, and its values are stats::t.test()'s", {
    cfg <- lipid_bundle_config("t_test")
    pre <- lipid_bio(cfg)
    res <- run_lipid_de(pre, cfg)
    expect_identical(res$de_input, list(matrix = "expr_log", samples = bio_ids))
    expect_identical(res$fold_change_from, "expr_norm_lin")

    tbl <- res$de_tables$B_vs_A
    is_b <- pre$meta$condition == "B"
    for (i in seq_len(nrow(pre$expr_log))) {
        ref <- stats::t.test(pre$expr_log[i, is_b], pre$expr_log[i, !is_b])
        expect_equal(tbl$P.Value[i], ref$p.value, info = i)
        # Fold change: log2 ratio of the group means of normalized intensities.
        expect_equal(tbl$logFC[i], log2(mean(pre$expr_norm_lin[i, is_b]) /
                                          mean(pre$expr_norm_lin[i, !is_b])), info = i)
    }
})

test_that("a reversed contrast is recorded as written and its tables point the other way", {
    for (method in c("limma", "t_test")) {
        if (method == "limma") skip_if_not_installed("limma")
        cfg <- lipid_bundle_config(method, contrasts = list("B - A", "A - B"))
        res <- run_lipid_de(lipid_bio(cfg), cfg)

        expect_identical(res$contrasts$label, c("B_vs_A", "A_vs_B"), info = method)
        expect_identical(res$contrasts$expression, c("B - A", "A - B"), info = method)
        expect_named(res$de_tables, res$contrasts$label)

        fwd <- res$de_tables$B_vs_A
        bwd <- res$de_tables$A_vs_B
        expect_equal(bwd$logFC, -fwd$logFC, info = method)
        expect_equal(bwd$P.Value, fwd$P.Value, info = method)
        # The numerator comes first: the lipids raised in B are up in "B - A".
        expect_true(all(fwd$logFC[1:4] > 0), info = method)
        expect_true(all(bwd$logFC[1:4] < 0), info = method)
    }
})

test_that("a paired run records its input samples apart from each lipid's complete pairs", {
    cfg <- lipid_bundle_config("t_test", paired = TRUE, pairing_col = "subject")
    pre <- lipid_bio(cfg)
    # One missing value: subject P1 leaves the test of L05 only.
    miss <- which(pre$meta$sample_id == "S1")
    pre$expr_log[5, miss] <- NA
    pre$expr_norm_lin[5, miss] <- NA
    res <- run_lipid_de(pre, cfg)

    expect_identical(names(res),
                     c("summary_df", "method", "de_tables", "de_model", "fold_change_from",
                       "contrasts", "de_input", "paired", "pairing"))
    # The model input is every sample handed to the test...
    expect_identical(res$de_input, list(matrix = "expr_log", samples = bio_ids))
    # ...the pairing record keeps the subjects per contrast, unchanged...
    expect_identical(res$pairing$per_contrast,
                     data.frame(contrast = "B_vs_A", subjects_in_both = 4L,
                                features_tested = 12L, stringsAsFactors = FALSE))
    expect_identical(res$fold_change_from, "paired_expr_norm_lin")
    # ...and L05 is tested on its three complete pairs.
    by_subject <- function(group, row) {
        cols <- which(pre$meta$condition == group)
        pre$expr_log[row, cols[order(pre$meta$subject[cols])]]
    }
    keep <- c(FALSE, TRUE, TRUE, TRUE)
    ref <- stats::t.test(by_subject("B", 5)[keep], by_subject("A", 5)[keep], paired = TRUE)
    expect_equal(res$de_tables$B_vs_A$P.Value[5], ref$p.value)
})


# --- the bundle -------------------------------------------------------------

test_that("the bundle keeps preprocessing, DE and config, and drops pools, plots and models", {
    skip_if_not_installed("limma")
    cfg <- lipid_bundle_config("limma")
    pre <- lipid_bio(cfg)
    de  <- run_lipid_de(pre, cfg)
    de$plots <- list(volcano_B_vs_A = gg_stub())
    de$files <- "/home/someone/run/de_B_vs_A.tsv"

    parts <- build_lipidomics_bundle_parts(pre = pre, de_res = de, config = cfg)

    expect_named(parts, c("pre", "de", "config"))
    # Biological samples only; the pools are named, not carried.
    expect_identical(colnames(parts$pre$expr_work), bio_ids)
    expect_identical(parts$pre$info$technical_samples, c("Pool1", "Pool2"))
    expect_false(any(c("pool_matrix", "normalization_eval") %in% names(parts$pre)))
    for (m in c("expr_raw", "expr_filt", "expr_log", "expr_norm_lin", "expr_work",
                "meta", "row_data", "info")) {
        expect_identical(parts$pre[[m]], pre[[m]], info = m)
    }
    # The raw matrix keeps the lipids filtering removed.
    expect_gt(nrow(parts$pre$expr_raw), nrow(parts$pre$expr_filt))

    # The limma fit leaves the bundle copy only; every value stays.
    expect_false(any(c("de_model", "plots", "files") %in% names(parts$de)))
    expect_null(attr(parts$de$de_tables$B_vs_A, "fit"))
    expect_true(inherits(attr(de$de_tables$B_vs_A, "fit"), "MArrayLM"))
    expect_identical(parts$de$de_tables, lapply(de$de_tables, without_fit))
    for (f in c("summary_df", "method", "fold_change_from", "contrasts", "de_input")) {
        expect_identical(parts$de[[f]], de[[f]], info = f)
    }
    expect_named(parts$config, c("project", "modes"))
})

test_that("a paired bundle keeps the pairing record and the tables' pairing attribute", {
    cfg <- lipid_bundle_config("t_test", paired = TRUE, pairing_col = "subject")
    pre <- lipid_bio(cfg)
    de  <- run_lipid_de(pre, cfg)
    parts <- build_lipidomics_bundle_parts(pre = pre, de_res = de, config = cfg)
    expect_true(parts$de$paired)
    expect_identical(parts$de$pairing, de$pairing)
    expect_identical(attr(parts$de$de_tables$B_vs_A, "pairing"),
                     attr(de$de_tables$B_vs_A, "pairing"))
    expect_identical(parts$de$de_tables, de$de_tables)
})

test_that("only pre, DE and config go in: no class analysis or pathway input", {
    expect_identical(names(formals(build_lipidomics_bundle_parts)),
                     c("pre", "de_res", "config"))
})

test_that("a DE result without usable contrast results or a record is refused", {
    cfg <- lipid_bundle_config("t_test")
    pre <- lipid_bio(cfg)
    refused <- function(de, pattern) {
        expect_error(build_lipidomics_bundle_parts(pre = pre, de_res = de, config = cfg),
                     pattern)
    }
    refused(list(summary_df = NULL, method = NULL), "no usable contrast results")  # DE off
    refused(list(de_tables = list()), "no usable contrast results")
    refused(list(de_tables = list(B_vs_A = data.frame(feature_id = "L01", logFC = NA_real_))),
            "no usable contrast results")
    de <- run_lipid_de(pre, cfg)
    de$contrasts <- NULL                                    # built before the record
    refused(de, "records no contrasts or DE input")
})

test_that("misaligned samples, features or tables stop instead of being repaired", {
    cfg <- lipid_bundle_config("t_test")
    pre <- lipid_bio(cfg)
    de  <- run_lipid_de(pre, cfg)
    refused <- function(p, d, pattern) {
        expect_error(build_lipidomics_bundle_parts(pre = p, de_res = d, config = cfg),
                     pattern)
    }
    # The view with the pools is not what the DE tested.
    refused(lipid_bundle_fixture(), de, "recorded DE samples are not the columns")

    shuffled <- pre
    shuffled$meta <- pre$meta[rev(seq_len(nrow(pre$meta))), ]
    refused(shuffled, de, "columns of expr_raw are not the metadata's samples")

    reordered <- pre
    reordered$row_data <- pre$row_data[rev(seq_len(nrow(pre$row_data))), ]
    refused(reordered, de, "rows of expr_filt are not row_data\\$feature_id")

    relabelled <- de
    names(relabelled$de_tables) <- "A_vs_B"
    refused(pre, relabelled, "not keyed by the recorded contrast labels")

    foreign <- de
    foreign$de_tables$B_vs_A$feature_id[1] <- "L99"
    refused(pre, foreign, "holds lipids that are not rows")
})

test_that("a lipidomics bundle reads back unchanged", {
    skip_if_not_installed("limma")
    cfg <- lipid_bundle_config("limma")
    pre <- lipid_bio(cfg)
    parts <- build_lipidomics_bundle_parts(pre = pre, de_res = run_lipid_de(pre, cfg),
                                           config = cfg)
    root <- withr::local_tempdir()
    prov <- list(created_at_utc = "2026-01-31T09:30:00Z", git_commit = "abc",
                 git_dirty = FALSE, r_version = "4.5.1", renv_lock_sha256 = "x",
                 packages = list(base = "4.5.1"))

    path <- write_omics_bundle(parts, omics_bundle_info(cfg, "lipidomics"), root, prov)

    norm <- function(p) normalizePath(p, winslash = "/", mustWork = TRUE)
    expect_identical(norm(dirname(path)), norm(file.path(root, "bundles", "lipidomics")))
    b <- read_omics_bundle(path)
    expect_identical(b$parts, parts)
    expect_identical(b$manifest$omics, "lipidomics")
    expect_identical(nrow(list_omics_bundles(root, omics = "lipidomics")), 1L)
})
