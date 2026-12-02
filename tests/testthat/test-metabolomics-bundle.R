# Metabolomics omics bundle (R/domain/metabolomics/12_bundle.R) and the DE
# provenance it relies on (run_metabolomics_de(): resolved contrasts and the
# tested matrix and samples; load_precomputed_metabolomics_de()).
#
# All data are synthetic. Plot objects are stand-ins with a ggplot class, so
# the tests do not need ggplot2.

# Eight biological samples (A, B) and two pooled QC samples. expr_work is a
# feature-scaled copy of expr_unscaled, so testing one is distinguishable from
# testing the other; expr_filt is the linear-scale matrix.
metab_bundle_fixture <- function() {
    ids  <- c(sprintf("S%d", 1:8), "QC1", "QC2")
    cond <- c(rep(c("A", "B"), each = 4), "QC", "QC")
    filt <- withr::with_seed(31, {
        m <- matrix(exp(stats::rnorm(30 * 10, mean = 8, sd = 0.3)), nrow = 30)
        m[1:5, cond == "B"] <- m[1:5, cond == "B"] * 2
        m
    })
    dimnames(filt) <- list(sprintf("F%02d", 1:30), ids)
    unscaled <- log2(filt + 1)
    work <- t(scale(t(unscaled)))
    attributes(work)[c("scaled:center", "scaled:scale")] <- NULL
    pre <- list(
        expr_raw = filt, expr_filt = filt, expr_log = unscaled,
        expr_work = work, expr_unscaled = unscaled,
        meta = data.frame(sample_id = ids, condition = cond, stringsAsFactors = FALSE),
        row_data = data.frame(feature_id = rownames(filt), KEGG = NA_character_,
                              row.names = rownames(filt), stringsAsFactors = FALSE),
        info = list(mode = "metabolomics",
                    normalization = list(sample_norm = "pqn", transform = "log2",
                                         scaling = "auto", chosen_norm = "pqn",
                                         drift_applied = FALSE),
                    drift = list(drift_applied = FALSE, drift_info = NULL),
                    norm_comparison_file = "/home/someone/run/norm_comparison.tsv"),
        normalization_eval = NULL
    )
    list(pre = pre,
         contrasts = data.frame(Numerator = "B", Denominator = "A",
                                Contrast_name = "B_vs_A", stringsAsFactors = FALSE))
}

metab_bundle_config <- function(method = "limma") {
    list(
        project = list(dir = tempdir(), name = "Demo", analysis_round = "R1"),
        modes = list(metabolomics = list(
            preprocessing = list(chosen_norm = "pqn", scaling = "auto"),
            effects = list(samples = "sample_id", color = "condition"),
            de = list(method = method, condition_column = "condition",
                      p_cutoff = 0.05, linear_fc_cutoff = 1.5)
        )),
        .config_path = "/home/someone/config.yaml",
        .config_mtime = 0
    )
}

run_metab_de <- function(fx, cfg, contrasts = fx$contrasts) {
    suppressMessages(run_metabolomics_de(fx$pre, cfg, contrasts))
}

gg_stub <- function() structure(list(), class = c("gg", "ggplot"))


# --- DE provenance ----------------------------------------------------------

test_that("limma records its contrasts, the tested matrix and the biological samples", {
    skip_if_not_installed("limma")
    fx  <- metab_bundle_fixture()
    res <- run_metab_de(fx, metab_bundle_config("limma"))

    expect_identical(res$contrasts,
                     data.frame(label = "B_vs_A", expression = "B - A",
                                condition_column = "condition",
                                stringsAsFactors = FALSE))
    expect_named(res$de_tables, res$contrasts$label)
    expect_identical(res$de_input$matrix, "expr_unscaled")
    expect_identical(res$de_input$samples, sprintf("S%d", 1:8))   # QC dropped
    expect_identical(res$de_input$fold_change_from, "expr_unscaled")

    # The tables are what the domain fit produces on that matrix and those
    # samples; nothing about the statistics changed.
    meta <- fx$pre$meta
    bio  <- suppressMessages(filter_to_biological(fx$pre$expr_unscaled, meta, "condition",
                                                  "sample_id", label = "test"))
    direct <- fit_metab_limma_contrasts(bio$mat, bio$condition, "B - A", "B_vs_A")
    expect_identical(res$de_tables, direct$de_tables)
})

test_that("non-limma methods record that fold changes come from expr_filt", {
    fx <- metab_bundle_fixture()
    for (m in c("t_test", "t_test_equal", "wilcoxon")) {
        res <- suppressWarnings(run_metab_de(fx, metab_bundle_config(m)))
        expect_identical(res$de_input$matrix, "expr_unscaled", info = m)
        expect_identical(res$de_input$fold_change_from, "expr_filt", info = m)
        expect_identical(res$de_input$samples, sprintf("S%d", 1:8), info = m)
        expect_identical(res$contrasts$expression, "B - A", info = m)
    }
})

test_that("contrasts from the config fallback keep their expression and derived label", {
    skip_if_not_installed("limma")
    fx  <- metab_bundle_fixture()
    cfg <- metab_bundle_config("limma")
    cfg$modes$metabolomics$de$contrasts <- list("B - A")
    res <- run_metab_de(fx, cfg, contrasts = NULL)
    expect_identical(res$contrasts$expression, "B - A")
    expect_identical(res$contrasts$label, "B_vs_A")
    expect_identical(res$contrasts$condition_column, "condition")
})

test_that("the tested matrix is named by the same decision that selects it", {
    pre <- list(expr_work = matrix(1:4, 2),
                info = list(normalization = list(scaling = "none")))
    expect_identical(metab_de_matrix_name(pre), "expr_work")
    expect_identical(resolve_metab_de_matrix(pre), pre$expr_work)
    pre$info$normalization$scaling <- "auto"
    expect_error(metab_de_matrix_name(pre), "no 'expr_unscaled'")
    expect_identical(metab_de_matrix_name(metab_bundle_fixture()$pre), "expr_unscaled")
})

precomputed_metab_config <- function(files) {
    dir <- withr::local_tempdir(.local_envir = parent.frame())
    for (f in files) {
        utils::write.table(data.frame(feature_id = c("F01", "F02"), logFC = c(1, -1),
                                      P.Value = c(0.01, 0.5), adj.P.Val = c(0.02, 0.5)),
                           file.path(dir, f), sep = "\t", quote = FALSE,
                           row.names = FALSE)
    }
    cfg <- metab_bundle_config("limma")
    cfg$project$dir <- dir
    cfg$paths <- list(raw = ".")
    cfg$modes$metabolomics$files <- list(de_table = as.list(files))
    cfg
}

test_that("pre-computed DE claims neither contrasts nor a local matrix", {
    cfg <- precomputed_metab_config("de_B_vs_A.tsv")
    res <- suppressMessages(load_precomputed_metabolomics_de(cfg))
    expect_identical(res$method, "precomputed")
    expect_named(res$de_tables, "B_vs_A")   # a label from the file name only
    expect_true("contrasts" %in% names(res))
    expect_null(res$contrasts)
    expect_null(res$de_input)
})


# --- the bundle -------------------------------------------------------------

test_that("the bundle keeps the scientific objects and drops plots, paths and models", {
    skip_if_not_installed("limma")
    fx  <- metab_bundle_fixture()
    cfg <- metab_bundle_config("limma")
    de  <- run_metab_de(fx, cfg)
    de$plots <- list(volcano_B_vs_A = gg_stub())
    de$files <- "/home/someone/run/de_B_vs_A.tsv"

    parts <- build_metabolomics_bundle_parts(pre = fx$pre, de_res = de, config = cfg)

    expect_named(parts, c("pre", "de", "config"))
    for (m in c("expr_raw", "expr_filt", "expr_log", "expr_work", "expr_unscaled")) {
        expect_identical(parts$pre[[m]], fx$pre[[m]], info = m)
    }
    expect_false("norm_comparison_file" %in% names(parts$pre$info))
    expect_identical(parts$pre$info$normalization, fx$pre$info$normalization)
    expect_false(any(c("de_model", "plots", "files") %in% names(parts$de)))
    expect_identical(parts$de[c("de_tables", "summary_df", "method", "padj_provenance",
                                "contrasts", "de_input")],
                     de[c("de_tables", "summary_df", "method", "padj_provenance",
                          "contrasts", "de_input")])
    expect_named(parts$config, c("project", "modes"))
})

test_that("a pre-computed DE result is bundled without contrasts or a tested matrix", {
    fx  <- metab_bundle_fixture()
    cfg <- precomputed_metab_config("de_B_vs_A.tsv")
    de  <- suppressMessages(load_precomputed_metabolomics_de(cfg))
    parts <- build_metabolomics_bundle_parts(pre = fx$pre, de_res = de, config = cfg)
    expect_identical(parts$de$method, "precomputed")
    expect_null(parts$de$contrasts)
    expect_null(parts$de$de_input)
})

test_that("enrichment loses its plots and paths, and keeps results and provenance", {
    skip_if_not_installed("limma")
    fx  <- metab_bundle_fixture()
    cfg <- metab_bundle_config("limma")
    de  <- run_metab_de(fx, cfg)
    prov <- list(method = "ora", status = "ok",
                 reference_files = data.frame(role = "gmt", path = "/data/lib.gmt",
                                              md5 = "abc", stringsAsFactors = FALSE),
                 feature_compounds = data.frame(feature_id = "F01", compound_id = "C00031"))
    enr <- list(
        qea = list(table = data.frame(pathway = "PW1", raw_p = 0.01)),
        ssgsea = NULL,
        ora = list(table = data.frame(pathway = "PW1"), provenance = prov),
        ora_by_contrast = list(B_vs_A = list(res = list(table = data.frame(pathway = "PW1"),
                                                         provenance = prov),
                                              plots = list(bar = gg_stub()),
                                              files = "/home/someone/run/ora.tsv")),
        gsea_by_contrast = list(B_vs_A = NULL),
        plots = list(qea = gg_stub()),
        files = "/home/someone/run/qea.tsv"
    )
    attr(enr, "note") <- "kept"

    parts <- build_metabolomics_bundle_parts(pre = fx$pre, de_res = de,
                                             enrichment_res = enr, config = cfg)
    e <- parts$enrichment
    expect_false(any(c("plots", "files") %in% names(e)))
    expect_named(e$ora_by_contrast$B_vs_A, "res")
    expect_identical(e$ora_by_contrast$B_vs_A$res, enr$ora_by_contrast$B_vs_A$res)
    expect_identical(e$ora$provenance$reference_files$path, "/data/lib.gmt")   # informational
    expect_true("B_vs_A" %in% names(e$gsea_by_contrast))
    expect_null(e$gsea_by_contrast$B_vs_A)                                     # untouched
    expect_identical(e$qea, enr$qea)
    expect_identical(attr(e, "note"), "kept")
})

# A GSEA Evidence object in the shape build_mummichog_ma_gsea_evidence()
# returns: logical, numeric (one score with no short decimal form) and NA cells.
metab_bundle_gsea_evidence <- function() {
    list(
        pathway_summary = data.frame(
            check.names = FALSE, Pathway = c("PW1", "PW2"),
            "GSEA raw p" = c(0.01, NA), "GSEA p-value available" = c(TRUE, FALSE),
            "Leading edge tie-sensitive" = c(NA, FALSE), "Ranked ECs" = c(2, 1)),
        ec_table = data.frame(
            check.names = FALSE, Pathway = "PW1", EmpiricalCompound = c("E1", "E2"),
            "In leading edge" = c(TRUE, FALSE), "EC score" = c(1 / 3, -2)),
        feature_table = data.frame(
            check.names = FALSE, Pathway = "PW1", EmpiricalCompound = "E1",
            Feature = c("F01", "0012"), "In leading edge" = TRUE,
            "EC score" = 1 / 3, "Determines EC score" = c(TRUE, FALSE)))
}

test_that("mummichog sections keep evidence, run record and notes, not plots", {
    skip_if_not_installed("limma")
    fx  <- metab_bundle_fixture()
    cfg <- metab_bundle_config("limma")
    de  <- run_metab_de(fx, cfg)
    # One section per DE contrast, as the single R engine writes them: keyed by
    # the contrast label, one joint analysis of both polarities in mixed mode,
    # and no engine or polarity field.
    ma_info <- list(engine = "metaboanalyst", model = list(id = "synthetic_model",
                                                           version = "1"))
    sections <- list(`B vs A` = list(
        title = "B vs A", slug = "B_vs_A", plot = gg_stub(),
        table = data.frame(pathway = "PW1"),
        gsea = list(table = data.frame(pathway = "PW1", NES = 1.2)),
        gsea_plot = gg_stub(),
        evidence = list(pathway_summary = data.frame(pathway = "PW1"),
                        ec_table = data.frame(ec = "E1"),
                        feature_table = data.frame(feature_id = "F01", ec = "E1")),
        evidence_note = "No KEGG ids for 3 features.",
        gsea_evidence = metab_bundle_gsea_evidence(),
        gsea_evidence_note = NULL,
        gsea_evidence_log2fc_note = "No DE table for 1 feature.",
        input_counts = list(n_features = 30), de_contrast = "B vs A",
        ma_info = ma_info))
    pathways <- list(`B vs A` = data.frame(pathway = "PW1", FET = 0.01))
    attr(pathways[[1]], "ma_info") <- ma_info
    attr(pathways[[1]], "ma_gsea") <- list(table = data.frame(pathway = "PW1"))

    parts <- build_metabolomics_bundle_parts(pre = fx$pre, de_res = de,
                                             mummichog_pathways = pathways,
                                             mummichog_sections = sections, config = cfg)

    expect_named(parts$mummichog_sections, names(sections))
    s <- parts$mummichog_sections$`B vs A`
    expect_false(any(c("plot", "gsea_plot") %in% names(s)))
    expect_false(any(c("engine", "polarity") %in% names(s)))
    expect_identical(s, sections$`B vs A`[setdiff(names(sections$`B vs A`),
                                                  c("plot", "gsea_plot"))])
    expect_identical(parts$mummichog_pathways, pathways)
    expect_identical(s$gsea_evidence, metab_bundle_gsea_evidence())
})

test_that("the GSEA Evidence fields survive bundle serialization unchanged", {
    skip_if_not_installed("limma")
    fx  <- metab_bundle_fixture()
    cfg <- metab_bundle_config("limma")
    de  <- run_metab_de(fx, cfg)
    section <- list(title = "B vs A", slug = "B_vs_A",
                    table = data.frame(pathway = "PW1"),
                    evidence = list(pathway_summary = data.frame(Pathway = "PW1")),
                    evidence_note = NULL,
                    gsea_evidence = metab_bundle_gsea_evidence(),
                    gsea_evidence_note = NULL,
                    gsea_evidence_log2fc_note = NULL)
    without <- section[setdiff(names(section), c("gsea_evidence",
                                                 "gsea_evidence_note",
                                                 "gsea_evidence_log2fc_note"))]
    prov <- list(created_at_utc = "2026-01-31T09:30:00Z", git_commit = "abc",
                 git_dirty = FALSE, r_version = "4.5.1", renv_lock_sha256 = "x",
                 packages = list(base = "4.5.1"))
    round_trip <- function(sec, root) {
        parts <- build_metabolomics_bundle_parts(pre = fx$pre, de_res = de,
                                                 mummichog_sections = list(B_vs_A = sec),
                                                 config = cfg)
        path <- write_omics_bundle(parts, omics_bundle_info(cfg, "metabolomics"),
                                   root, prov)
        list(parts = parts, back = read_omics_bundle(path)$parts)
    }
    with_gev <- round_trip(section, withr::local_tempdir())
    expect_identical(with_gev$back, with_gev$parts)
    expect_identical(with_gev$back$mummichog_sections$B_vs_A$gsea_evidence,
                     metab_bundle_gsea_evidence())
    # The existing content is the same with or without the added fields.
    plain <- round_trip(without, withr::local_tempdir())
    keep <- names(without)
    expect_identical(with_gev$back$mummichog_sections$B_vs_A[keep],
                     plain$back$mummichog_sections$B_vs_A[keep])
    expect_identical(with_gev$back[setdiff(names(with_gev$back), "mummichog_sections")],
                     plain$back[setdiff(names(plain$back), "mummichog_sections")])
})

test_that("optional parts are included only when their targets returned a result", {
    skip_if_not_installed("limma")
    fx  <- metab_bundle_fixture()
    cfg <- metab_bundle_config("limma")
    de  <- run_metab_de(fx, cfg)
    parts <- build_metabolomics_bundle_parts(pre = fx$pre, de_res = de, enrichment_res = NULL,
                                             mummichog_pathways = NULL,
                                             mummichog_sections = NULL, config = cfg)
    expect_named(parts, c("pre", "de", "config"))
})

test_that("a DE result without usable contrast results is refused", {
    fx  <- metab_bundle_fixture()
    cfg <- metab_bundle_config("limma")
    refused <- function(de) {
        expect_error(build_metabolomics_bundle_parts(pre = fx$pre, de_res = de, config = cfg),
                     "no usable contrast results")
    }
    refused(list(summary_df = NULL, method = NULL))                 # DE disabled
    refused(list(de_tables = list()))
    refused(list(de_tables = list(B_vs_A = data.frame(feature_id = character(0),
                                                      logFC = numeric(0)))))
    refused(list(de_tables = list(B_vs_A = data.frame(feature_id = "F01", logFC = NA_real_))))
})

test_that("a metabolomics bundle reads back unchanged, attributes included", {
    skip_if_not_installed("limma")
    fx   <- metab_bundle_fixture()
    cfg  <- metab_bundle_config("limma")
    de   <- run_metab_de(fx, cfg)
    pathways <- list(B_vs_A = data.frame(pathway = "PW1"))
    attr(pathways$B_vs_A, "ma_info") <- list(model = "synthetic_model", commit = "abc123")
    attr(pathways$B_vs_A, "ma_gsea") <- list(table = data.frame(pathway = "PW1"))
    parts <- build_metabolomics_bundle_parts(pre = fx$pre, de_res = de,
                                             mummichog_pathways = pathways, config = cfg)
    root <- withr::local_tempdir()
    prov <- list(created_at_utc = "2026-01-31T09:30:00Z", git_commit = "abc",
                 git_dirty = FALSE, r_version = "4.5.1", renv_lock_sha256 = "x",
                 packages = list(base = "4.5.1"))

    path <- write_omics_bundle(parts, omics_bundle_info(cfg, "metabolomics"), root, prov)

    norm <- function(p) normalizePath(p, winslash = "/", mustWork = TRUE)
    expect_identical(norm(dirname(path)), norm(file.path(root, "bundles", "metabolomics")))
    b <- read_omics_bundle(path)
    expect_identical(b$parts, parts)
    expect_identical(attr(b$parts$mummichog_pathways$B_vs_A, "ma_info"),
                     list(model = "synthetic_model", commit = "abc123"))
    expect_identical(b$manifest$omics, "metabolomics")
    expect_identical(b$manifest$info$run_name, "Demo_R1")
})
