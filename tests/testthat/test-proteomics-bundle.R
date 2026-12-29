# Proteomics omics bundle (R/domain/proteomics/12_bundle.R) and the contrast
# provenance it relies on (mod_proteomics_de(), load_precomputed_proteomics_de()).
#
# All data are synthetic.

# Three conditions, four replicates each, two batches; some values missing.
prot_bundle_fixture <- function(n_prot = 60L) {
    samples <- sprintf("S%02d", 1:12)
    group   <- rep(c("Ctrl", "TrtA", "TrtB"), each = 4)
    batch   <- rep(c("B1", "B2"), times = 6)
    expr <- withr::with_seed(11, {
        m <- matrix(stats::rnorm(n_prot * 12, mean = 20, sd = 0.3), nrow = n_prot)
        m[1:15, group == "TrtA"] <- m[1:15, group == "TrtA"] + 1
        m
    })
    dimnames(expr) <- list(paste0("P", seq_len(n_prot)), samples)
    filt <- expr
    withr::with_seed(5, filt[sample(length(filt), 30)] <- NA)
    meta <- data.frame(SampleName = samples, Group = group, Batch = batch,
                       stringsAsFactors = FALSE)
    prot_tbl <- data.frame(Protein.Group = rownames(expr), Protein.Names = rownames(expr),
                           Genes = rownames(expr),
                           First.Protein.Description = rownames(expr),
                           stringsAsFactors = FALSE)
    # expr_imp_single stands in for a batch-corrected matrix: shifted
    # everywhere, so fitting on it is distinguishable from fitting on expr_filt.
    pre <- list(expr_raw = filt, expr_filt = filt, expr_filt_pre_imp = filt,
                expr_work = expr - 2, expr_imp_single = expr - 2, meta = meta,
                row_data = prot_tbl, batch_corrected = TRUE, batch_method = "combat")
    contrasts <- data.frame(Contrast_name = c("TrtA_vs_Ctrl", "TrtB_vs_Ctrl"),
                            Factor = "Group", Numerator = c("TrtA", "TrtB"),
                            Denominator = "Ctrl", stringsAsFactors = FALSE)
    list(pre = pre, contrasts = contrasts)
}

prot_bundle_config <- function(method = "limma", control = NULL, batch = NULL) {
    list(
        project = list(dir = tempdir(), name = "Demo", analysis_round = "R1"),
        params  = list(seed = 42),
        modes = list(proteomics = list(
            effects    = list(samples = "SampleName", color = "Group"),
            id_columns = list(protein_id = "Protein.Group", sample_col = "SampleName",
                              protein_annot = c("Protein.Group", "Protein.Names", "Genes",
                                                "First.Protein.Description")),
            de_table   = list(id_col = "FeatureID"),
            de         = list(method = method, control_condition = control,
                              p_adjust_method = "BH", p_cutoff = 0.05,
                              linear_fc_cutoff = 1.5),
            imputation = list(method = "perseus_like", width = 0.3, downshift = 1.8,
                              multi_imputation = TRUE, no_repetitions = 2,
                              min_no_passed = 1),
            batch_correction = batch %||% list(method = "none")
        )),
        .config_path = "/home/someone/config.yaml",
        .config_mtime = 0
    )
}

run_prot_de <- function(fx, cfg, contrasts = fx$contrasts) {
    suppressMessages(mod_proteomics_de(pre = fx$pre, inputs = list(contrasts = contrasts),
                                       config = cfg))
}


# --- contrast provenance ----------------------------------------------------

test_that("every DE method returns the supplied contrasts", {
    skip_if_not_installed("limma")
    fx <- prot_bundle_fixture()
    for (m in c("limma", "limma_percontrast", "ttest", "welch", "anova")) {
        de <- run_prot_de(fx, prot_bundle_config(m))
        expect_identical(de$contrasts, fx$contrasts, info = m)
        expect_identical(de$method, m, info = m)
    }
})

test_that("auto-generated pairwise contrasts are returned as resolved", {
    skip_if_not_installed("limma")
    fx <- prot_bundle_fixture()
    expected <- suppressMessages(auto_generate_contrasts(fx$pre$meta, "Group"))
    for (m in c("limma", "ttest", "welch", "anova")) {
        de <- run_prot_de(fx, prot_bundle_config(m), contrasts = NULL)
        expect_identical(de$contrasts, expected, info = m)
    }
    de <- run_prot_de(fx, prot_bundle_config("limma"), contrasts = NULL)
    expect_setequal(names(de$runs_de_tables[[1]]), expected$Contrast_name)
})

test_that("limma_percontrast returns its control contrasts, without pairwise ones", {
    skip_if_not_installed("limma")
    fx  <- prot_bundle_fixture()
    cfg <- prot_bundle_config("limma_percontrast", control = "Ctrl")
    msgs <- testthat::capture_messages(
        de <- mod_proteomics_de(pre = fx$pre, inputs = list(contrasts = NULL), config = cfg))

    expected <- suppressMessages(auto_generate_control_contrasts(fx$pre$meta, "Group", "Ctrl"))
    expect_identical(de$contrasts, expected)
    # The final set, not an intermediate: no pairwise table was generated.
    expect_false(any(grepl("Auto-generated", msgs, fixed = TRUE)))
    expect_false(any(de$contrasts$Contrast_name == "TrtA_vs_TrtB"))
})

test_that("DE results are what the method's own runner produces", {
    skip_if_not_installed("limma")
    fx  <- prot_bundle_fixture()
    cfg <- prot_bundle_config("limma")
    de  <- run_prot_de(fx, cfg)

    # The pre-change path, written out: imputations on expr_filt, then limma.
    imps <- suppressMessages(make_imputations_proteomics(fx$pre$expr_filt, cfg))
    runs <- suppressMessages(run_limma_multimp(imps, fx$pre$meta, fx$contrasts,
                                               fx$pre$row_data, cfg))
    expect_identical(de$imputations, imps)
    expect_identical(de$runs_de_tables, lapply(runs, function(x) x$de_tables))
    expect_identical(names(de), c("method", "imputations", "runs", "runs_de_tables",
                                  "summary_df", "de_model", "batch_design", "contrasts"))
})


# --- pre-computed DE --------------------------------------------------------

precomputed_prot_config <- function(files, header_only = FALSE) {
    dir <- withr::local_tempdir(.local_envir = parent.frame())
    for (f in files) {
        tab <- data.frame(FeatureID = c("P1", "P2"), logFC = c(1, -1),
                          P.Value = c(0.01, 0.5), adj.P.Val = c(0.02, 0.5))
        if (header_only) tab <- tab[0, ]
        utils::write.table(tab, file.path(dir, f), sep = "\t", quote = FALSE,
                           row.names = FALSE)
    }
    cfg <- prot_bundle_config("limma")
    cfg$project$dir <- dir
    cfg$paths <- list(raw = ".")
    cfg$modes$proteomics$files <- list(de_table = as.list(files))
    cfg
}

test_that("pre-computed DE keeps supplied contrasts that labelled its tables", {
    cfg <- precomputed_prot_config(c("de_first.tsv", "de_second.tsv"))
    supplied <- prot_bundle_fixture()$contrasts
    fx <- prot_bundle_fixture()

    de <- suppressMessages(mod_proteomics_de(pre = fx$pre,
                                             inputs = list(contrasts = supplied),
                                             config = cfg))
    expect_identical(de$method, "precomputed")
    expect_named(de$runs_de_tables[[1]], supplied$Contrast_name)
    expect_identical(de$contrasts, supplied)
})

test_that("pre-computed DE records no contrasts on the file-name fallback", {
    cfg <- precomputed_prot_config(c("de_first.tsv", "de_second.tsv"))
    one <- prot_bundle_fixture()$contrasts[1, ]   # two files, one contrast: unpairable
    res <- suppressMessages(load_precomputed_proteomics_de(cfg, contrasts_df = one))
    expect_named(res$runs_de_tables[[1]], c("first", "second"))
    expect_null(res$contrasts)
})


# --- the bundle -------------------------------------------------------------

test_that("the bundle keeps scientific results and drops model objects and bookkeeping", {
    skip_if_not_installed("limma")
    fx  <- prot_bundle_fixture()
    cfg <- prot_bundle_config("limma")
    de  <- run_prot_de(fx, cfg)

    parts <- build_proteomics_bundle_parts(pre = fx$pre, de_res = de, config = cfg)

    expect_named(parts, c("pre", "de", "config"))
    expect_identical(parts$pre, fx$pre)
    expect_false(any(c("de_model", "runs") %in% names(parts$de)))
    expect_identical(parts$de[c("summary_df", "runs_de_tables", "imputations",
                                "method", "contrasts")],
                     de[c("summary_df", "runs_de_tables", "imputations",
                          "method", "contrasts")])
    expect_named(parts$config, c("project", "params", "modes"))
})

test_that("under legacy_corrected the bundle holds the corrected matrices that were fitted", {
    skip_if_not_installed("limma")
    fx  <- prot_bundle_fixture()
    cfg <- prot_bundle_config("limma", batch = list(method = "combat", batch_col = "Batch",
                                                    de_mode = "legacy_corrected"))
    de  <- run_prot_de(fx, cfg)
    parts <- build_proteomics_bundle_parts(pre = fx$pre, de_res = de, config = cfg)

    obs <- !is.na(fx$pre$expr_filt)
    expect_identical(parts$de$imputations, de$imputations)
    for (imp in parts$de$imputations) {
        # The corrected values where measured -- not expr_filt.
        expect_identical(imp[obs], fx$pre$expr_imp_single[obs])
        expect_false(identical(imp[obs], fx$pre$expr_filt[obs]))
    }
})

test_that("pathway parts are included only when their targets returned a result", {
    skip_if_not_installed("limma")
    fx  <- prot_bundle_fixture()
    cfg <- prot_bundle_config("limma")
    de  <- run_prot_de(fx, cfg)
    pw     <- list(TrtA_vs_Ctrl = data.frame(pathway = "PW1"))
    pooled <- list(ranking = data.frame(FeatureID = "P1"), results = list(),
                   settings = list(method = "camera"))

    none <- build_proteomics_bundle_parts(pre = fx$pre, de_res = de, pathway_res = NULL,
                                          pathway_pooled_res = NULL, config = cfg)
    expect_false(any(c("pathway", "pathway_pooled") %in% names(none)))

    both <- build_proteomics_bundle_parts(pre = fx$pre, de_res = de, pathway_res = pw,
                                          pathway_pooled_res = pooled, config = cfg)
    expect_identical(both$pathway, pw)
    expect_identical(both$pathway_pooled, pooled)
})

test_that("a DE result without usable contrast results is refused", {
    fx  <- prot_bundle_fixture()
    cfg <- prot_bundle_config("limma")
    expect_error(build_proteomics_bundle_parts(fx$pre, de_res = list(summary_df = NULL),
                                               config = cfg),
                 "no usable contrast results")
    no_rows <- data.frame(FeatureID = character(0), log2FC.imputs.A_vs_B = numeric(0))
    expect_error(build_proteomics_bundle_parts(fx$pre, de_res = list(summary_df = no_rows),
                                               config = cfg),
                 "no usable contrast results")
    no_lfc <- data.frame(FeatureID = c("P1", "P2"), log2FC.imputs.A_vs_B = NA_real_)
    expect_error(build_proteomics_bundle_parts(fx$pre, de_res = list(summary_df = no_lfc),
                                               config = cfg),
                 "no usable contrast results")

    # A header-only pre-computed file never reaches a bundle: the loader or,
    # failing that, the builder stops.
    empty_cfg <- precomputed_prot_config("de_A_vs_B.tsv", header_only = TRUE)
    expect_error(suppressMessages({
        empty <- load_precomputed_proteomics_de(empty_cfg)
        build_proteomics_bundle_parts(fx$pre, de_res = empty, config = cfg)
    }))
})

test_that("a proteomics bundle written from these parts reads back unchanged", {
    skip_if_not_installed("limma")
    fx   <- prot_bundle_fixture()
    cfg  <- prot_bundle_config("limma")
    de   <- run_prot_de(fx, cfg)
    root <- withr::local_tempdir()
    prov <- list(created_at_utc = "2026-01-31T09:30:00Z", git_commit = "abc",
                 git_dirty = FALSE, r_version = "4.5.1", renv_lock_sha256 = "x",
                 packages = list(base = "4.5.1"))
    parts <- build_proteomics_bundle_parts(pre = fx$pre, de_res = de, config = cfg)

    path <- write_omics_bundle(parts, omics_bundle_info(cfg, "proteomics"), root, prov)

    norm <- function(p) normalizePath(p, winslash = "/", mustWork = TRUE)
    expect_identical(norm(dirname(path)), norm(file.path(root, "bundles", "proteomics")))
    b <- read_omics_bundle(path)
    expect_identical(b$parts, parts)
    expect_identical(b$manifest$omics, "proteomics")
    expect_identical(b$manifest$info$run_name, "Demo_R1")
})
