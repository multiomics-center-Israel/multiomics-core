# Tests for the before/after QC of the RNA batch correction
# (R/modules/rnaseq/01b_mod_batch_qc.R, rna_batch_correction_sentence(),
# draw_rna_sample_structure_plots(), draw_rna_top_de_heatmap())
# test-rna-batch-qc.R
#
# All data here is synthetic; the fixtures are in helper-rna-batch.R.

# The established QC file names for this fixture (200 genes, so no top-N PCA;
# the 3D PCA is switched off in bc_config()).
bc_structure_files <- function(suffix = "") {
    paste0(c("PCA_PC1.vs.PC2", "PCA_PC1.vs.PC3", "sample_distance_heatmap",
             "sample_correlation_heatmap", "samples_rna_heatmap",
             "samples_rna_heatmap_wo_col", "samples_rna_heatmap_unclustered"),
           suffix, ".png")
}

bc_de <- function(pre) {
    suppressMessages(mod_rnaseq_de(pre, list(contrasts = pre$contrasts),
                                   bc_config(enabled = FALSE)))
}

# --- Methods sentence ---------------------------------------------------------

test_that("rna_batch_correction_sentence describes the correction that was recorded", {
    expect_null(rna_batch_correction_sentence(NULL))

    pre <- make_bc_pre()
    limma_rec <- compute_rna_batch_correction(pre, bc_config(cols = c("Batch", "Run")))$record
    txt <- rna_batch_correction_sentence(limma_rec)
    expect_match(txt, "limma::removeBatchEffect", fixed = TRUE)
    expect_match(txt, "batch columns Batch and Run", fixed = TRUE)
    expect_match(txt, "group column Condition kept in the design", fixed = TRUE)
    expect_match(txt, "variance-stabilized (VST)", fixed = TRUE)
    # Clustering is off in the fixture, so the corrected values are canonical.
    expect_true(limma_rec$canonical)
    expect_match(txt, "replaced the uncorrected ones for the clustering", fixed = TRUE)
    expect_match(txt, "Differential expression, the normalized counts", fixed = TRUE)
    expect_no_match(txt, "only for the outputs labelled", fixed = TRUE)
    expect_match(txt, "do not show that the remaining variation is biological", fixed = TRUE)
    not_canonical <- limma_rec
    not_canonical$canonical <- FALSE
    expect_match(rna_batch_correction_sentence(not_canonical),
                 "only for the outputs labelled batch-corrected", fixed = TRUE)
    expect_no_match(txt, "left uncorrected", fixed = TRUE)
    expect_no_match(txt, "ComBat", fixed = TRUE)

    # ComBat records are built by hand, so this needs no sva.
    combat_rec <- limma_rec
    combat_rec$method <- "combat"
    combat_rec$batch_cols <- "Batch"
    combat_rec$mean_only <- TRUE
    combat_rec$input_matrix <- "TMMlogCPM"
    combat_rec$n_features_unadjusted_qc <- 3L
    txt <- rna_batch_correction_sentence(combat_rec)
    expect_match(txt, "sva::ComBat (parametric empirical Bayes, batch means only)", fixed = TRUE)
    expect_match(txt, "batch column Batch)", fixed = TRUE)
    expect_match(txt, "TMM log-CPM", fixed = TRUE)
    expect_match(txt, "Up to 3 gene(s)", fixed = TRUE)
    combat_rec$mean_only <- FALSE
    expect_no_match(rna_batch_correction_sentence(combat_rec), "batch means only", fixed = TRUE)
})

test_that("the Methods sentence follows the record file, not the config", {
    dir <- withr::local_tempdir()
    record <- file.path(dir, "batch_correction.tsv")
    # What report_template.Rmd does.
    methods_text <- function() {
        rna_batch_correction_sentence(
            if (file.exists(record)) read.delim(record, stringsAsFactors = FALSE))
    }
    expect_null(methods_text())
    write_rna_batch_correction(compute_rna_batch_correction(make_bc_pre(), bc_config()), dir)
    expect_match(methods_text(), "batch column Batch)", fixed = TRUE)
    write_rna_batch_correction(list(ran = FALSE), dir)
    expect_null(methods_text())
})

# --- Plots --------------------------------------------------------------------

test_that("the established QC plots keep their names; the corrected set is suffixed", {
    skip_if_not_installed("pheatmap")
    skip_if_not_installed("patchwork")
    out_dir <- withr::local_tempdir()
    diag <- file.path(out_dir, "Diagnostic_plots")
    pre <- make_bc_pre()
    cfg <- bc_config()
    de_res <- bc_de(pre)

    qc_pre <- suppressMessages(mod_rnaseq_qc_pre(pre, cfg, out_dir))
    expect_setequal(basename(qc_pre$files),
                    c(bc_structure_files(), "rna_histograms_summary.png",
                      "raw_boxplot.png", "norm_boxplot.png"))
    expect_s3_class(qc_pre$pca_scores, "data.frame")
    top_de <- file.path(diag, "heatmap_top_DE.png")
    sumdf <- build_rnaseq_summary_df(de_res$tables, cfg$modes$rna$de)
    expect_identical(
        suppressMessages(draw_rna_top_de_heatmap(pre$expr_work, pre$meta, sumdf,
                                                 cfg$modes$rna, top_de)),
        top_de)

    originals <- list.files(diag, full.names = TRUE, recursive = TRUE)
    originals <- originals[!dir.exists(originals)]
    before <- tools::md5sum(originals)

    corrected <- compute_rna_batch_correction(pre, cfg)
    files <- suppressMessages(mod_rnaseq_batch_qc(pre, corrected, de_res, cfg, out_dir))
    expect_setequal(basename(files),
                    c(bc_structure_files("_batch_corr_limma"),
                      "heatmap_top_DE_batch_corr_limma.png",
                      "PCA_batch_before_after.png"))
    expect_true(all(file.exists(files)))
    # The uncorrected plots are not redrawn or replaced.
    expect_identical(tools::md5sum(originals), before)

    # Correction off in the same directory: only the corrected set goes.
    expect_identical(
        suppressMessages(mod_rnaseq_batch_qc(pre, list(ran = FALSE), de_res, cfg, out_dir)),
        character(0))
    expect_false(any(file.exists(files)))
    expect_identical(tools::md5sum(originals), before)
})

test_that("a change of method does not leave the other method's plots behind", {
    skip_if_not_installed("pheatmap")
    skip_if_not_installed("patchwork")
    out_dir <- withr::local_tempdir()
    diag <- file.path(out_dir, "Diagnostic_plots")
    pre <- make_bc_pre()
    cfg <- bc_config()
    corrected <- compute_rna_batch_correction(pre, cfg)

    dir.create(diag, recursive = TRUE)
    leftover <- file.path(diag, "PCA_PC1.vs.PC2_batch_corr_combat.png")
    file.create(leftover)
    suppressMessages(mod_rnaseq_batch_qc(pre, corrected, list(tables = list()), cfg, out_dir))
    expect_false(file.exists(leftover))
    expect_true(file.exists(file.path(diag, "PCA_PC1.vs.PC2_batch_corr_limma.png")))
})

test_that("draw_rna_top_de_heatmap writes nothing without DE genes", {
    pre <- make_bc_pre()
    out_file <- file.path(withr::local_tempdir(), "heatmap_top_DE.png")
    no_de <- data.frame(FeatureID = bc_ids(), pass_any_contrast = 0)
    expect_identical(
        draw_rna_top_de_heatmap(pre$expr_work, pre$meta, no_de,
                                bc_config()$modes$rna, out_file),
        character(0))
    expect_false(file.exists(out_file))
})

# --- Target tracking ----------------------------------------------------------

test_that("the pipeline tracks the batch-corrected QC plots as files", {
    skip_if_not_installed("targets")
    withr::local_package("targets")
    formats <- vapply(pipe_rnaseq(), function(t) t$settings$format, character(1))
    names(formats) <- vapply(pipe_rnaseq(), function(t) t$settings$name, character(1))
    expect_identical(formats[["rna_batch_qc_files"]], "file")
    expect_identical(formats[["rna_batch_corr_files"]], "file")
})

test_that("a deleted batch-corrected plot is redrawn, and a disabled run tracks no files", {
    skip_if_not_installed("targets")
    skip_if_not_installed("pheatmap")
    skip_if_not_installed("patchwork")
    sandbox <- withr::local_tempdir()
    withr::local_dir(sandbox)
    out_dir <- file.path(sandbox, "rna")
    input <- file.path(sandbox, "bc_qc_input.rds")
    pre <- make_bc_pre()
    cfg <- bc_config()
    args <- list(pre = pre, corrected = compute_rna_batch_correction(pre, cfg),
                 de_res = bc_de(pre), config = cfg)
    saveRDS(args, input)

    # The functions come from the session (helper.R sourced R/), as tar_make()
    # is run in this process.
    writeLines(c(
        "library(targets)",
        "list(",
        sprintf("  tar_target(input_file, %s, format = \"file\"),", deparse(input)),
        "  tar_target(x, readRDS(input_file)),",
        "  tar_target(",
        "    qc_files,",
        sprintf("    mod_rnaseq_batch_qc(x$pre, x$corrected, x$de_res, x$config, %s),",
                deparse(out_dir)),
        "    format = \"file\"",
        "  )",
        ")"
    ), "_targets.R")
    make <- function() {
        suppressMessages(targets::tar_make(callr_function = NULL, reporter = "silent"))
    }
    outdated <- function() {
        suppressMessages(targets::tar_outdated(callr_function = NULL, reporter = "silent"))
    }

    make()
    files <- targets::tar_read(qc_files)
    expect_true("PCA_batch_before_after.png" %in% basename(files))
    expect_true(all(file.exists(files)))
    expect_length(outdated(), 0)

    file.remove(files[basename(files) == "PCA_batch_before_after.png"])
    expect_true("qc_files" %in% outdated())
    make()
    expect_true(all(file.exists(files)))

    # Correction off: the target still succeeds, with nothing to track.
    args$corrected <- list(ran = FALSE)
    saveRDS(args, input)
    make()
    expect_identical(targets::tar_read(qc_files), character(0))
    expect_false(any(file.exists(files)))
})

# --- Before/after PCA panel ---------------------------------------------------

test_that("the PCA panel shows the group the correction kept, labelled as such", {
    # effects$color is the group: one row for it, then the batch.
    same <- rna_batch_pca_panel_columns(bc_config()$modes$rna, "Condition", "Batch")
    expect_identical(same$column, c("Condition", "Batch"))
    expect_identical(same$label, c("Condition (group kept by the correction)", "Batch (batch)"))

    # effects$color is another column: the kept group still comes first, and
    # the colour column is shown under its own name, not as the kept group.
    cfg <- bc_config(cols = c("Batch", "Run"))$modes$rna
    cfg$effects$color <- c("Pair", "Condition")
    other <- rna_batch_pca_panel_columns(cfg, "Condition", c("Batch", "Run"))
    expect_identical(other$column, c("Condition", "Pair", "Batch", "Run"))
    expect_identical(other$label, c("Condition (group kept by the correction)", "Pair",
                                    "Batch (batch)", "Run (batch)"))
    expect_identical(sum(grepl("kept by the correction", other$label)), 1L)
})

test_that("the panel is drawn when the kept group differs from effects$color", {
    skip_if_not_installed("pheatmap")
    skip_if_not_installed("patchwork")
    out_dir <- withr::local_tempdir()
    pre <- make_bc_pre()
    cfg <- bc_config()
    cfg$modes$rna$effects$color <- "Run"
    corrected <- compute_rna_batch_correction(pre, cfg)
    # The correction follows the contrasts, not the colour column.
    expect_identical(corrected$record$group_col, "Condition")
    files <- suppressMessages(mod_rnaseq_batch_qc(pre, corrected, bc_de(pre), cfg, out_dir))
    expect_true("PCA_batch_before_after.png" %in% basename(files))
})

test_that("rna_shared_pca_features keeps genes usable on both sides", {
    samples <- paste0("S", 1:4)
    before <- rbind(
        ok           = c(1, 2, 3, 4),
        flat_before  = c(5, 5, 5, 5),
        flat_after   = c(1, 2, 3, 4),
        one_finite   = c(1, NA, NA, Inf),
        only_before  = c(4, 3, 2, 1)
    )
    colnames(before) <- samples
    after <- before[c("ok", "flat_before", "flat_after", "one_finite"), ]
    after["flat_before", ] <- c(1, 2, 3, 4)
    after["flat_after", ] <- 7
    after <- rbind(after, only_after = c(1, 2, 3, 4))

    expect_identical(rna_shared_pca_features(before, after), "ok")
    # A gene that lost a value on one side still counts while two remain.
    after["ok", 1] <- NA
    expect_identical(rna_shared_pca_features(before, after), "ok")
})

test_that("both sides of the panel are fitted on the same genes", {
    skip_if_not_installed("patchwork")
    pre <- make_bc_pre()
    cfg <- bc_config()
    corrected <- compute_rna_batch_correction(pre, cfg)
    before <- bc_plain(pre$expr_work)
    after <- corrected$qc_expr
    # A gene that varies before and is constant after would be dropped from
    # one PCA only.
    after["G200", ] <- 0
    fitted <- list()
    # Stand in for the PCA plot to record the genes each fit receives. The
    # panel function looks it up where helper.R sourced R/ (its own
    # environment), so that is where it is replaced, and restored afterwards.
    fn_env <- environment(draw_rna_batch_pca_panel)
    original <- get("qc_pca_scatter", envir = fn_env)
    withr::defer(assign("qc_pca_scatter", original, envir = fn_env))
    assign("qc_pca_scatter", function(expr_mat, ...) {
        fitted[[length(fitted) + 1]] <<- rownames(expr_mat)
        ggplot2::ggplot()
    }, envir = fn_env)
    out_file <- file.path(withr::local_tempdir(), "panel.png")
    draw_rna_batch_pca_panel(before, after, pre$meta, cfg$modes$rna, "Condition", "Batch",
                             "limma", out_file)
    expect_length(fitted, 4)
    expect_true(all(vapply(fitted, identical, logical(1), fitted[[1]])))
    expect_false("G200" %in% fitted[[1]])
    expect_identical(length(fitted[[1]]), 199L)
})

test_that("rna_batch_pca_gene_label states the number of genes", {
    expect_identical(rna_batch_pca_gene_label(199L), "PCA on 199 genes")
    expect_identical(rna_batch_pca_gene_label(12345L), "PCA on 12,345 genes")
    expect_identical(rna_batch_pca_gene_label(1L), "PCA on 1 gene")
})

test_that("every plot of the panel names the genes its PCA was fitted on", {
    pre <- make_bc_pre()
    cfg <- bc_config()
    cfg$modes$rna$effects$color <- "Run"   # three colour rows: kept group, Run, batch
    corrected <- compute_rna_batch_correction(pre, cfg)
    before <- bc_plain(pre$expr_work)
    after <- corrected$qc_expr
    # Constant after correction: dropped from both sides, so 199 of 200 genes.
    after["G200", ] <- 0

    fn_env <- environment(build_rna_batch_pca_panels)
    original <- get("qc_pca_scatter", envir = fn_env)
    withr::defer(assign("qc_pca_scatter", original, envir = fn_env))
    assign("qc_pca_scatter", function(expr_mat, ...) ggplot2::ggplot(), envir = fn_env)

    panels <- build_rna_batch_pca_panels(before, after, pre$meta, cfg$modes$rna,
                                         "Condition", "Batch", "limma")
    expect_length(panels, 6)
    subtitles <- vapply(panels, function(p) p$labels$subtitle %||% NA_character_, character(1))
    # The actual count of shared genes, not a fixed top-N such as 5,000.
    expect_identical(subtitles, rep("PCA on 199 genes", 6))
})

# --- Same gene subsets before and after ---------------------------------------

# 2,100 genes, so the expression heatmaps (2,000 most variable genes) and the
# top-variable-gene PCAs each show a subset. Genes 1-400 carry a large batch
# shift: they are the most variable genes before correction and ordinary ones
# after it, so a ranking made in each matrix separately picks different genes.
make_bc_ranked <- function(seed = 5) {
    meta <- bc_meta()
    n <- 2100
    expr <- withr::with_seed(seed, {
        sds <- stats::runif(n, min = 0.1, max = 1)
        m <- matrix(stats::rnorm(n * nrow(meta)), nrow = n) * sds + 8
        m[1:400, ] <- m[1:400, ] +
            outer(rep(c(3, -3), length.out = 400), as.numeric(meta$Batch == "B2"))
        m
    })
    dimnames(expr) <- list(sprintf("G%04d", seq_len(n)), meta$SampleID)
    list(
        meta   = meta,
        before = expr,
        after  = correct_batch_limma(expr, batch_var = factor(meta$Batch),
                                     group_var = factor(meta$Condition))
    )
}

# Replace qc_pca_scatter(), where the plotting helpers look it up, by a stand-in
# that records the genes of each fit. Restored when the calling test ends.
local_pca_recorder <- function(env = parent.frame()) {
    rec <- new.env()
    rec$genes <- list()
    fn_env <- environment(draw_rna_sample_structure_plots)
    original <- get("qc_pca_scatter", envir = fn_env)
    withr::defer(assign("qc_pca_scatter", original, envir = fn_env), envir = env)
    assign("qc_pca_scatter", function(expr_mat, ...) {
        rec$genes[[length(rec$genes) + 1]] <- rownames(expr_mat)
        ggplot2::ggplot()
    }, envir = fn_env)
    rec
}

test_that("rna_heatmap_rows applies the heatmap's own row rule", {
    m <- rbind(a = c(1, 2, 3), b = c(5, 5, 5), c = c(1, 5, 9), d = c(1, 1, 2),
               e = c(NA, NA, 4))
    expect_identical(rna_heatmap_rows(m, max_rows = 10), c("a", "c", "d"))
    expect_identical(rna_heatmap_rows(m, max_rows = 2), c("a", "c"))
})

test_that("before/after plots of a gene subset show the same genes on both sides", {
    skip_if_not_installed("pheatmap")
    fx <- make_bc_ranked()
    cfg <- bc_config()$modes$rna
    out <- withr::local_tempdir()
    rec <- local_pca_recorder()
    draw <- function(mat, ...) {
        rec$genes <- list()
        res <- suppressMessages(draw_rna_sample_structure_plots(mat, fx$meta, cfg, out, ...))
        list(pca = rec$genes, plots = res$plots)
    }

    before <- draw(fx$before)
    after <- draw(fx$after, suffix = "_batch_corr_limma",
                  title_tag = "batch-corrected (limma)", reference = fx$before)
    # The corrected matrix ranked by itself, as it was before the reference.
    own <- draw(fx$after, suffix = "_own", title_tag = "own ranking")

    # PCA fits per call: PC1/2, PC1/3 on all genes, then top 500, 1000, 2000.
    expect_identical(lengths(before$pca), c(2100L, 2100L, 500L, 1000L, 2000L))
    expect_identical(after$pca, before$pca)
    expect_false(setequal(own$pca[[3]], before$pca[[3]]))

    heatmap_genes <- function(run, name) sort(run$plots[[name]]$tree_row$labels)
    for (name in c("heatmap_clusters", "heatmap_nocol")) {
        expect_length(heatmap_genes(before, name), 2000)
        expect_identical(heatmap_genes(after, name), heatmap_genes(before, name))
        expect_false(setequal(heatmap_genes(own, name), heatmap_genes(before, name)))
    }
})

test_that("a reference that does not match the plotted matrix is an error", {
    fx <- make_bc_ranked()
    cfg <- bc_config()$modes$rna
    out <- withr::local_tempdir()
    draw <- function(mat, reference) {
        draw_rna_sample_structure_plots(mat, fx$meta, cfg, out, suffix = "_x",
                                        title_tag = "x", reference = reference)
    }
    expect_error(draw(fx$after[-1, ], fx$before), "same genes and samples")
    expect_error(draw(fx$after, fx$before[-1, ]), "same genes and samples")
    expect_error(draw(fx$after[, -1], fx$before), "same genes and samples")
    expect_length(list.files(out), 0)
})

# --- Report structure ---------------------------------------------------------

test_that("the report's before/after PCA is the shared-gene panel only", {
    rmd <- file.path(root_dir, "R", "domain", "rnaseq", "report_template.Rmd")
    skip_if_not(file.exists(rmd), "report_template.Rmd not found")
    src <- readLines(rmd, warn = FALSE)
    code <- function(label) {
        lines <- find_rmd_chunk_lines(rmd, label)
        expect_false(is.null(lines))
        chunk <- src[seq(lines[1], lines[2])]
        chunk[!grepl("^\\s*#", chunk)]
    }
    qc <- code("batch-correction-qc")

    # The dedicated panel is shown.
    expect_true(any(grepl("PCA_batch_before_after.png", qc, fixed = TRUE)))

    # The pairs put side by side are the distance and the top-DE heatmaps. A
    # standalone PCA file is fitted on the genes usable in its own matrix, so
    # pairing two of them could compare different genes.
    pair_calls <- grep("bc_pair_tab\\(", qc, value = TRUE)
    bases <- sub('^.*bc_pair_tab\\("[^"]*",\\s*"([^"]*)".*$', "\\1", pair_calls)
    expect_setequal(bases, c("sample_distance_heatmap", "heatmap_top_DE"))
    expect_false(any(grepl("PCA_PC1|PCA_top|PCA_3D", qc)))

    # Nothing else in the report reads a batch-corrected plot: the suffix is
    # built in the setup chunk and used only by the pair helper there.
    setup <- code("batch-correction-setup")
    outside <- setdiff(src[!grepl("^\\s*#", src)], c(qc, setup))
    expect_false(any(grepl("_batch_corr_|bc_suffix|bc_pair_tab", outside)))
})

test_that("the batch-correction section follows the PCA section in the pre-DE QC", {
    rmd <- file.path(root_dir, "R", "domain", "rnaseq", "report_template.Rmd")
    skip_if_not(file.exists(rmd), "report_template.Rmd not found")
    src <- readLines(rmd, warn = FALSE)
    heading <- function(text) {
        at <- which(src == text)
        expect_length(at, 1)
        at
    }
    qc_start <- heading("# Quality Control — Pre-DE")
    pca      <- heading("## Principal Component Analysis (PCA) {.tabset}")
    setup    <- find_rmd_chunk_lines(rmd, "batch-correction-setup")
    qc       <- find_rmd_chunk_lines(rmd, "batch-correction-qc")
    # The first "## " heading after the PCA section is the next QC section.
    next_section <- which(seq_along(src) > pca & grepl("^## ", src))[1]

    expect_gt(pca, qc_start)
    expect_gt(setup[1], pca)
    expect_gt(qc[1], setup[2])
    expect_lt(qc[2], next_section)
    expect_identical(src[next_section], "## Sample Similarity")
    expect_lt(qc[2], heading("# Differential Expression Analysis"))
    # The panel legend names where the gene count is shown.
    legend <- src[seq(qc[1], qc[2])]
    expect_true(any(grepl("Their number is given under each panel title", legend, fixed = TRUE)))
})

test_that("a chosen gene that correction makes constant is reported once, not replaced", {
    skip_if_not_installed("pheatmap")
    fx <- make_bc_ranked()
    # G0001 carries the batch shift: among the most variable genes before
    # correction, so it is chosen for every top-N PCA and for the heatmaps.
    # Make it exactly constant after correction.
    flat <- "G0001"
    fx$after[flat, ] <- 5
    cfg <- bc_config()$modes$rna
    out <- withr::local_tempdir()
    rec <- local_pca_recorder()
    draw <- function(mat, ...) {
        rec$genes <- list()
        res <- suppressMessages(draw_rna_sample_structure_plots(mat, fx$meta, cfg, out, ...))
        list(pca = rec$genes, plots = res$plots, excluded = res$excluded)
    }

    before <- draw(fx$before)
    expect_identical(before$excluded, list(pca_top = integer(0), heatmap = 0L))

    warned <- character(0)
    after <- withCallingHandlers(
        draw(fx$after, suffix = "_batch_corr_limma",
             title_tag = "batch-corrected (limma)", reference = fx$before),
        warning = function(w) {
            warned <<- c(warned, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    # One warning for the whole call, with the numbers per kind of plot.
    expect_length(warned, 1)
    expect_match(warned, "batch-corrected (limma)", fixed = TRUE)
    expect_match(warned, "1 of the top 500, 1 of the top 1000, 1 of the top 2000", fixed = TRUE)
    expect_match(warned, "expression heatmaps: 1 of 2000", fixed = TRUE)
    expect_match(warned, "not replaced by other genes", fixed = TRUE)
    expect_identical(after$excluded,
                     list(pca_top = c(`500` = 1L, `1000` = 1L, `2000` = 1L), heatmap = 1L))

    # The selection is still the uncorrected one: the PCA fits are handed the
    # same genes, and the heatmap shows them minus the constant gene only.
    expect_identical(after$pca, before$pca)
    expect_true(flat %in% after$pca[[3]])
    heatmap_genes <- function(run, name) sort(run$plots[[name]]$tree_row$labels)
    for (name in c("heatmap_clusters", "heatmap_nocol")) {
        expect_true(flat %in% heatmap_genes(before, name))
        expect_identical(heatmap_genes(after, name),
                         setdiff(heatmap_genes(before, name), flat))
    }
})

test_that("rna_pca_usable_rows applies the PCA's own rule", {
    m <- rbind(ok = c(1, 2, 3), flat = c(5, 5, 5), one = c(1, NA, Inf), two = c(1, NA, 2))
    expect_identical(rna_pca_usable_rows(m), c(TRUE, FALSE, FALSE, TRUE))
})

# --- QC heatmap sample IDs: effects$samples is optional -----------------------
# The QC plots (PCA, heatmaps) read effects$samples directly and aborted when
# it was unset, although the loader and DE fall back to id_columns$sample_col
# and "SampleID".

qc_cfg_without_effects_samples <- function(sample_col = "SampleID") {
    cfg <- bc_config(enabled = FALSE)$modes$rna
    cfg$effects$samples <- NULL
    cfg$id_columns$sample_col <- sample_col
    cfg
}

# The metadata with its sample column renamed and plain row names, so the
# heatmaps only line up if the configured column is the one used.
qc_meta_renamed <- function(meta, to = "Sample") {
    names(meta)[names(meta) == "SampleID"] <- to
    rownames(meta) <- NULL
    meta
}

test_that("with_rna_sample_col follows the sample-column contract", {
    col <- function(cfg) with_rna_sample_col(cfg)$effects$samples
    # Neither set: the loader's default.
    expect_identical(col(list()), "SampleID")
    expect_identical(col(list(id_columns = list(sample_col = "Lib"))), "Lib")
    # effects$samples wins over id_columns$sample_col, as in get_sample_col().
    expect_identical(col(list(effects = list(samples = "Lib"),
                              id_columns = list(sample_col = "SampleID"))), "Lib")
    # An empty effects$samples counts as unset, so id_columns$sample_col is used.
    expect_identical(col(list(effects = list(samples = ""),
                              id_columns = list(sample_col = "Lib"))), "Lib")
    # The rest of effects is left alone.
    expect_identical(with_rna_sample_col(list(effects = list(color = "Group")))$effects$color,
                     "Group")
    # A malformed value stops with a message rather than falling back silently.
    expect_error(with_rna_sample_col(list(effects = list(samples = c("A", "B")))),
                 "must be one column name")
    expect_error(with_rna_sample_col(list(id_columns = list(sample_col = 1))),
                 "must be one column name")
})

test_that("pre-DE QC heatmaps are drawn when effects$samples is unset", {
    skip_if_not_installed("pheatmap")
    pre <- make_bc_pre()
    heatmaps <- c("samples_rna_heatmap.png", "samples_rna_heatmap_wo_col.png",
                  "samples_rna_heatmap_unclustered.png")

    for (case in list(list(meta = pre$meta, cfg = qc_cfg_without_effects_samples()),
                      list(meta = qc_meta_renamed(pre$meta),
                           cfg = qc_cfg_without_effects_samples("Sample")))) {
        out <- withr::local_tempdir()
        res <- NULL
        expect_no_error(res <- suppressMessages(
            draw_rna_sample_structure_plots(pre$expr_work, case$meta, case$cfg, out)))
        expect_true(all(heatmaps %in% basename(res$files)))
    }
})

test_that("the post-DE top-DE heatmap is drawn when effects$samples is unset", {
    skip_if_not_installed("pheatmap")
    pre <- make_bc_pre()
    sumdf <- build_rnaseq_summary_df(bc_de(pre)$tables, bc_config()$modes$rna$de)

    for (case in list(list(meta = pre$meta, cfg = qc_cfg_without_effects_samples()),
                      list(meta = qc_meta_renamed(pre$meta),
                           cfg = qc_cfg_without_effects_samples("Sample")))) {
        out_file <- file.path(withr::local_tempdir(), "heatmap_top_DE.png")
        # A sample-ID mismatch would skip the heatmap and return character(0).
        res <- suppressMessages(
            draw_rna_top_de_heatmap(pre$expr_work, case$meta, sumdf, case$cfg, out_file))
        expect_identical(res, out_file)
        expect_true(file.exists(out_file))
    }
})

test_that("the QC modules run end to end when effects$samples is unset", {
    skip_if_not_installed("pheatmap")
    skip_if_not_installed("patchwork")
    out_dir <- withr::local_tempdir()
    pre <- make_bc_pre()
    cfg <- bc_config()
    cfg$modes$rna$effects$samples <- NULL
    de_res <- bc_de(pre)

    # Pre-DE QC: density and boxplots read effects$samples too, not just the
    # sample-structure plots, so this goes through the module.
    qc_pre <- suppressMessages(mod_rnaseq_qc_pre(pre, cfg, out_dir))
    expect_setequal(basename(qc_pre$files),
                    c(bc_structure_files(), "rna_histograms_summary.png",
                      "raw_boxplot.png", "norm_boxplot.png"))

    qc_post <- suppressMessages(mod_rnaseq_qc_post(pre, de_res, cfg, out_dir))
    expect_true("heatmap_top_DE.png" %in% basename(qc_post$files))

    corrected <- compute_rna_batch_correction(pre, cfg)
    files <- suppressMessages(mod_rnaseq_batch_qc(pre, corrected, de_res, cfg, out_dir))
    expect_setequal(basename(files),
                    c(bc_structure_files("_batch_corr_limma"),
                      "heatmap_top_DE_batch_corr_limma.png",
                      "PCA_batch_before_after.png"))

    # The Shiny payload's batch-QC objects are built from the same config.
    qc_corr <- suppressMessages(mod_rnaseq_qc_corrected(pre, corrected, cfg, qc_pre))
    bq <- suppressMessages(
        mod_rnaseq_batch_qc_payload(pre, corrected, de_res, cfg, qc_pre, qc_post, qc_corr))
    expect_true(inherits(bq$figures$samples_hm$corrected, "pheatmap"))
    expect_true(inherits(bq$figures$top_de_hm$corrected, "pheatmap"))
})

# --- Shiny payload: batch_qc --------------------------------------------------

test_that("build_rna_top_de_heatmap builds nothing without DE genes", {
    pre <- make_bc_pre()
    no_de <- data.frame(FeatureID = bc_ids(), pass_any_contrast = 0)
    expect_null(build_rna_top_de_heatmap(pre$expr_work, pre$meta, no_de,
                                         bc_config()$modes$rna))
})

test_that("a prebuilt top-DE heatmap is written exactly as one built in place", {
    skip_if_not_installed("pheatmap")
    pre <- make_bc_pre()
    cfg <- bc_config()
    de_res <- bc_de(pre)
    sumdf <- build_rnaseq_summary_df(de_res$tables, cfg$modes$rna$de)
    dir <- withr::local_tempdir()

    hm <- suppressMessages(build_rna_top_de_heatmap(pre$expr_work, pre$meta, sumdf,
                                                    cfg$modes$rna))
    expect_true(inherits(hm, "pheatmap"))

    in_place <- file.path(dir, "in_place.png")
    prebuilt <- file.path(dir, "prebuilt.png")
    expect_identical(
        suppressMessages(draw_rna_top_de_heatmap(pre$expr_work, pre$meta, sumdf,
                                                 cfg$modes$rna, in_place)),
        in_place)
    expect_identical(
        draw_rna_top_de_heatmap(pre$expr_work, pre$meta, sumdf, cfg$modes$rna,
                                prebuilt, hm = hm),
        prebuilt)
    expect_identical(unname(tools::md5sum(in_place)), unname(tools::md5sum(prebuilt)))
})

test_that("mod_rnaseq_qc_post keeps the top-DE heatmap it wrote", {
    skip_if_not_installed("pheatmap")
    out_dir <- withr::local_tempdir()
    pre <- make_bc_pre()
    cfg <- bc_config()
    qc_post <- suppressWarnings(suppressMessages(
        mod_rnaseq_qc_post(pre, bc_de(pre), cfg, out_dir)))
    expect_true(inherits(qc_post$plots$top_de_heatmap, "pheatmap"))
    expect_true(file.path(out_dir, "Diagnostic_plots", "heatmap_top_DE.png") %in% qc_post$files)
})

test_that("build_rna_dist_heatmap writes only when given a file", {
    skip_if_not_installed("pheatmap")
    pre <- make_bc_pre()
    cfg <- bc_config()$modes$rna
    dir <- withr::local_tempdir()
    hm <- suppressMessages(build_rna_dist_heatmap(pre$expr_work, pre$meta, cfg))
    expect_true(inherits(hm, "pheatmap"))
    expect_length(list.files(dir), 0)

    out_file <- file.path(dir, "dist.png")
    suppressMessages(build_rna_dist_heatmap(pre$expr_work, pre$meta, cfg,
                                            title_tag = "batch-corrected (limma)",
                                            out_file = out_file))
    expect_true(file.exists(out_file))
})

test_that("rna_qc_heatmap_settings applies the established defaults", {
    s <- rna_qc_heatmap_settings(list())
    expect_null(s$annot_cols)
    expect_true(s$show_labels)
    expect_true(s$cluster_samples)
    expect_true(s$adjust_scale)
    s <- rna_qc_heatmap_settings(list(
        effects = list(heatmap_annotations = c("Condition", "Batch")),
        qc = list(heatmap_viz = list(cluster_samples = FALSE))))
    expect_identical(s$annot_cols, c("Condition", "Batch"))
    expect_false(s$cluster_samples)
})

test_that("rna_de_batch_treatment reads the fitted design, not the config", {
    with_batch <- list(fitted = TRUE, input = "uncorrected", batch_covariate = TRUE)
    expect_identical(rna_de_batch_treatment(list(design = data.frame(batch_cols = "Batch"))),
                     with_batch)
    expect_identical(rna_de_batch_treatment(list(design = data.frame(batch_cols = ""))),
                     modifyList(with_batch, list(batch_covariate = FALSE)))
    # Pre-computed DE tables: no model was fitted.
    expect_identical(rna_de_batch_treatment(list(dds = NULL, tables = list())),
                     list(fitted = FALSE, input = NA_character_, batch_covariate = NA))
    # The fixture's DE runs without batch_in_model.
    expect_false(rna_de_batch_treatment(bc_de(make_bc_pre()))$batch_covariate)
})

test_that("no correction: no batch_qc and no corrected QC objects", {
    pre <- make_bc_pre()
    cfg <- bc_config(enabled = FALSE)
    corrected <- compute_rna_batch_correction(pre, cfg)
    expect_null(mod_rnaseq_qc_corrected(pre, corrected, cfg, NULL))
    expect_null(mod_rnaseq_batch_qc_payload(pre, corrected, NULL, cfg, NULL, NULL, NULL))
    # The canonical inputs are the uncorrected ones, unchanged.
    expect_identical(select_rna_canonical(pre, rna_corrected_pre(pre, corrected), corrected), pre)
})

# A correction that does not protect the clustering group (clustering by Run,
# crossed with Batch, while the correction kept Condition): not canonical.
bc_unprotected <- function(pre) {
    cfg <- bc_config()
    cfg$modes$rna$clustering <- list(enabled = TRUE, group_col = "Run")
    expect_warning(corrected <- compute_rna_batch_correction(pre, cfg),
                   "not used as the canonical expression")
    list(cfg = cfg, corrected = corrected)
}

test_that("the canonical decision follows the clustering group, and clustering off", {
    pre <- make_bc_pre()
    # Clustering disabled: a correction that ran is canonical.
    off <- compute_rna_batch_correction(pre, bc_config())
    expect_true(off$canonical)
    expect_true(off$record$canonical)
    expect_true(is.na(off$record$clustering_relation))

    # Clustering by the kept group: protected.
    cfg <- bc_config()
    cfg$modes$rna$clustering <- list(enabled = TRUE, group_col = "Condition")
    same <- compute_rna_batch_correction(pre, cfg)
    expect_true(same$canonical)
    expect_identical(same$record$clustering_relation, "same")

    # Not protected: not canonical, with a warning that says why.
    un <- bc_unprotected(pre)$corrected
    expect_false(un$canonical)
    expect_identical(un$record$clustering_relation, "not_protected")
    expect_identical(select_rna_canonical(pre, rna_corrected_pre(pre, un), un), pre)
})

test_that("the canonical pre swaps only the analysis matrix", {
    pre <- make_bc_pre()
    corrected <- compute_rna_batch_correction(pre, bc_config())
    canonical <- select_rna_canonical(pre, rna_corrected_pre(pre, corrected), corrected)
    # The corrected values and their dimnames; only the attributes differ.
    expect_identical(dimnames(canonical$expr_work), dimnames(corrected$expr_work))
    expect_equal(as.vector(canonical$expr_work), as.vector(corrected$expr_work))
    # Same scale label as the matrix it corrects.
    expect_identical(attr(canonical$expr_work, "method"), attr(pre$expr_work, "method"))
    for (k in setdiff(names(pre), "expr_work")) {
        expect_identical(canonical[[k]], pre[[k]], info = k)
    }
})

bc_qc_objects <- function(pre, cfg, corrected, out_dir) {
    de_res <- bc_de(pre)
    qc_pre <- suppressMessages(mod_rnaseq_qc_pre(pre, cfg, out_dir))
    qc_post <- suppressWarnings(suppressMessages(mod_rnaseq_qc_post(pre, de_res, cfg, out_dir)))
    qc_corr <- suppressMessages(mod_rnaseq_qc_corrected(pre, corrected, cfg, qc_pre))
    bq <- suppressMessages(mod_rnaseq_batch_qc_payload(pre, corrected, de_res, cfg,
                                                       qc_pre, qc_post, qc_corr))
    list(qc_pre = qc_pre, qc_post = qc_post, qc_corr = qc_corr, bq = bq)
}

test_that("canonical correction: batch_qc holds the uncorrected side, as in proteomics", {
    skip_if_not_installed("pheatmap")
    pre <- make_bc_pre()
    cfg <- bc_config()
    corrected <- compute_rna_batch_correction(pre, cfg)
    expect_true(corrected$canonical)
    x <- bc_qc_objects(pre, cfg, corrected, withr::local_tempdir())
    bq <- x$bq

    expect_named(bq, c("method", "batch_cols", "group_col", "qc_keys_corrected", "de",
                       "figures", "corrected", "uncorrected"))
    expect_identical(bq$method, "limma")
    expect_identical(bq$batch_cols, "Batch")
    expect_identical(bq$group_col, "Condition")
    expect_true(bq$qc_keys_corrected)
    expect_identical(bq$de, list(fitted = TRUE, input = "uncorrected", batch_covariate = FALSE))

    # One pair per row of the report panel, with the panel's labels.
    cols <- rna_batch_pca_panel_columns(cfg$modes$rna, "Condition", "Batch")
    expect_identical(vapply(bq$figures$pca, `[[`, character(1), "column"), cols$column)
    expect_identical(vapply(bq$figures$pca, `[[`, character(1), "label"), cols$label)
    for (e in bq$figures$pca) {
        expect_true(inherits(e$uncorrected, "ggplot"))
        expect_true(inherits(e$corrected, "ggplot"))
        expect_null(attr(e$uncorrected, "pca_result"))
        expect_null(attr(e$corrected, "pca_result"))
    }

    # Each side of a pair is the object its own QC step built.
    expect_identical(bq$figures$samples_hm$uncorrected, x$qc_pre$plots$dist_heatmap)
    expect_identical(bq$figures$samples_hm$corrected, x$qc_corr$plots$dist_heatmap)
    expect_true(inherits(bq$figures$samples_hm$corrected, "pheatmap"))
    expect_identical(bq$figures$top_de_hm$uncorrected, x$qc_post$plots$top_de_heatmap)
    expect_true(inherits(bq$figures$top_de_hm$corrected, "pheatmap"))

    # The uncorrected side, once; the corrected side is the canonical keys.
    expect_identical(bq$uncorrected$expr_norm, pre$expr_work)
    expect_identical(bq$uncorrected$pca_object, x$qc_pre$norm_log_counts_pca)
    expect_identical(bq$corrected, list(pca_object = NULL, pca_3d = NULL, expr_norm = NULL))
    expect_true(validate_batch_qc_payload(bq))

    # The canonical QC objects: the corrected QC matrix, same samples and order.
    expect_identical(select_rna_canonical(x$qc_pre, x$qc_corr, corrected), x$qc_corr)
    pr <- x$qc_corr$norm_log_counts_pca
    expect_true(inherits(pr, "prcomp"))
    expect_identical(rownames(pr$x), rownames(x$qc_pre$norm_log_counts_pca$x))
    expect_false(isTRUE(all.equal(pr$x, x$qc_pre$norm_log_counts_pca$x)))
    expect_identical(rownames(x$qc_corr$pca_scores), rownames(x$qc_pre$pca_scores))
    # The fixture skips the 3D PCA, so its corrected side is not built either.
    expect_null(x$qc_corr$plots$pca_3d)
})

test_that("unprotected clustering group: canonical keys stay uncorrected", {
    skip_if_not_installed("pheatmap")
    pre <- make_bc_pre()
    un <- bc_unprotected(pre)
    x <- bc_qc_objects(pre, un$cfg, un$corrected, withr::local_tempdir())
    bq <- x$bq

    expect_false(bq$qc_keys_corrected)
    expect_false("uncorrected" %in% names(bq))
    expect_identical(bq$corrected$expr_norm, un$corrected$expr_work)
    expect_identical(bq$corrected$pca_object, x$qc_corr$norm_log_counts_pca)
    expect_true(validate_batch_qc_payload(bq))
    expect_identical(select_rna_canonical(x$qc_pre, x$qc_corr, un$corrected), x$qc_pre)
})

test_that("the corrected 3D PCA is built when its uncorrected side was", {
    skip_if_not_installed("plotly")
    pre <- make_bc_pre()
    cfg <- bc_config()
    corrected <- compute_rna_batch_correction(pre, cfg)
    # Any non-NULL uncorrected 3D PCA: only its presence matters here.
    qc_corr <- suppressMessages(mod_rnaseq_qc_corrected(
        pre, corrected, cfg, qc_pre_obj = list(plots = list(pca_3d = "built"))))
    expect_true(inherits(qc_corr$plots$pca_3d, "plotly"))
})

test_that("a heatmap pair is NULL when its uncorrected side was not drawn", {
    pre <- make_bc_pre()
    cfg <- bc_config()
    corrected <- compute_rna_batch_correction(pre, cfg)
    # E.g. the distance heatmap skipped above the sample-count limit, and no
    # top-DE heatmap for lack of DE genes.
    qc_corr <- suppressMessages(mod_rnaseq_qc_corrected(
        pre, corrected, cfg, qc_pre_obj = list(plots = list())))
    expect_null(qc_corr$plots$dist_heatmap)
    expect_null(qc_corr$plots$pca_3d)
    expect_true(inherits(qc_corr$norm_log_counts_pca, "prcomp"))
    bq <- suppressMessages(mod_rnaseq_batch_qc_payload(
        pre, corrected, list(tables = list()), cfg,
        qc_pre_obj = list(plots = list()), qc_post_obj = list(plots = list()),
        qc_corrected_obj = qc_corr))
    expect_true(all(c("samples_hm", "top_de_hm") %in% names(bq$figures)))
    expect_null(bq$figures$samples_hm)
    expect_null(bq$figures$top_de_hm)
    expect_length(bq$figures$pca, 2)
})

test_that("the Shiny payload waits for the batch-QC objects", {
    skip_if_not_installed("targets")
    withr::local_package("targets")
    targets_list <- pipe_rnaseq()
    names(targets_list) <- vapply(targets_list, function(t) t$settings$name, character(1))
    # $command$deps is internal; fall back to the symbols of the command.
    deps_of <- function(tgt) {
        deps <- tgt$command$deps
        if (length(deps) > 0) return(deps)
        unlist(lapply(as.list(tgt$command$expr), all.vars))
    }
    expect_true("rna_batch_qc_obj" %in% deps_of(targets_list$rna_shiny_payload))
    expect_true(all(c("rna_pre", "rna_batch_corrected", "rna_de_res", "rna_qc_pre_obj",
                      "rna_qc_post_obj", "rna_qc_corrected_obj") %in%
                    deps_of(targets_list$rna_batch_qc_obj)))

    # The payload and the clustering read the canonical inputs, through the
    # one selector; DE, the Excel outputs and GSEA keep rna_pre.
    expect_true(all(c("rna_pre_canonical", "rna_qc_corrected_obj", "rna_batch_corrected") %in%
                    deps_of(targets_list$rna_shiny_payload)))
    expect_true("rna_pre_canonical" %in% deps_of(targets_list$rna_clustering_obj))
    for (tgt in c("rna_de_res", "rna_outputs_legacy", "rna_pathway_res", "rna_qc_pre_obj")) {
        expect_true("rna_pre" %in% deps_of(targets_list[[tgt]]), info = tgt)
        expect_false("rna_pre_canonical" %in% deps_of(targets_list[[tgt]]), info = tgt)
    }
    # An R object, not a file: the payload reads it, nothing tracks it on disk.
    expect_false(identical(targets_list$rna_batch_qc_obj$settings$format, "file"))
})
