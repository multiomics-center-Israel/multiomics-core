# Bundle mode: inputs of the pathway and RNA-protein analyses
# (R/domain/multiomics/00c_bundle_analysis_inputs.R). All data synthetic.

ba_loaded <- function() {
    genes <- sprintf("G%02d", 1:12)
    prots <- sprintf("P%02d", 1:12)
    lfc <- c(-1.23456, 0.70123, -1.4, -0.1, 1.3, -0.5, 1.6, -1.9, 1, 0.4, -0.6, 0.8)
    rna_tab <- function(x) data.frame(FeatureID = genes, log2FoldChange = x,
                                      pvalue = 0.01, padj = c(rep(0.01, 6), rep(0.5, 6)))
    pw <- function(db, cn) data.frame(pathway = "p1", pval = 0.01, padj = 0.02, NES = 1.5,
                                      contrast = cn, database = db, method = "fgsea")
    sdf <- data.frame(ProtID = rev(seq_along(prots)), Genes = rev(paste0("g", 1:12)))
    for (cn in c("late", "early")) {
        x <- if (cn == "early") rev(lfc) else -rev(lfc)
        sdf[[paste0("log2FC.imputs.", cn)]] <- x
        sdf[[paste0("linearFC.imputs.", cn)]] <- signif(ifelse(x >= 0, 2^x, -(2^-x)), 3)
        sdf[[paste0("pvalue.imputs.", cn)]] <- 0.01
        sdf[[paste0("padj.imputs.", cn)]] <- 0.01
        sdf[[paste0("pass.imputs.", cn)]] <- c(1, 1, rep(NA, 10))
    }
    mat <- function(ids) matrix(0, 12, 2, dimnames = list(ids, c("S1", "S2")))
    bundles <- list(
        rnaseq = list(
            manifest = list(bundle_id = "r1"),
            pre = list(expr_work = mat(genes), row_data = data.frame(gene_id = genes)),
            de = list(tables = list(t4 = rna_tab(lfc), t24 = rna_tab(-lfc), extra = rna_tab(lfc))),
            pathway = list(pathway_results = list(
                t4 = list(KEGG_x_fgsea = pw("KEGG_x", "t4"), KEGG_fgsea = pw("KEGG", "t4")),
                t24 = list(KEGG_x_fgsea = pw("KEGG_x", "t24"), KEGG_fgsea = pw("KEGG", "t24")))),
            config = list(project = list(dir = "/proj_rna"), paths = list(raw = "data"),
                          modes = list(rna = list(
                files = list(counts = "raw.csv"),
                de = list(p_cutoff = 0.05, linear_fc_cutoff = 1.5),
                annotation = list(organism = "Mus musculus"),
                pathway = list(databases = list("GO", "KEGG"), gmt_file = list("KEGG_x.gmt")))))),
        proteomics = list(
            manifest = list(bundle_id = "p1"),
            pre = list(expr_work = mat(prots), row_data = data.frame(
                Protein.Group = prots, Genes = paste0("g", 1:12), row.names = prots)),
            de = list(method = "precomputed", summary_df = sdf),
            config = list(modes = list(proteomics = list(
                files = list(de_table = "x.tsv"), de_table = list(id_col = "ProtID"),
                annotation = list(organism = "Mus musculus"))))),
        lipidomics = list(manifest = list(bundle_id = "l1"),
                          config = list(modes = list(lipidomics = list(de = list())))))
    list(bundles = bundles, organism = list(organism = "mus musculus"))
}

ba_linked <- function(loaded) {
    list(omics = lapply(loaded$bundles[c("rnaseq", "proteomics")], function(b) {
        list(expr = b$pre$expr_work, row_data = b$pre$row_data, meta = data.frame(id = 1:2))
    }))
}

ba_contrasts <- function() data.frame(
    canonical_key = c("heme_4h", "heme_24h", "heme_4h", "heme_24h", "heme_4h"),
    omics = c("rnaseq", "rnaseq", "proteomics", "proteomics", "lipidomics"),
    label = c("t4", "t24", "early", "late", "A_vs_B"), stringsAsFactors = FALSE)

ba_config <- function(dir, ...) {
    map <- file.path(dir, "map.csv")
    write.csv(data.frame(gene_id = sprintf("G%02d", 1:12), protein_id = sprintf("P%02d", 1:12)),
              map, row.names = FALSE)
    gmt <- file.path(dir, "kegg.gmt")
    writeLines("p1\tPath one\t1\t2\t3", gmt)
    list(project = list(dir = dir), paths = list(raw = "."), modes = list(multiomics = list(
        contrasts = list(heme_4h = list(), heme_24h = list()), condition_column = "group",
        gene_protein_mapping_file = "map.csv", enrichment = list(kegg_gmt = gmt, ...))))
}

test_that("the bundles become the shapes the legacy analyses read", {
    dir <- withr::local_tempdir()
    ld <- ba_loaded()
    res <- suppressMessages(build_bundle_analysis_inputs(ld, ba_linked(ld), ba_contrasts(),
                                                         ba_config(dir)))
    # Integrated names, only the integrated contrasts, lipids left out.
    expect_named(res$de_results, c("transcriptomics", "proteomics"))
    expect_named(res$de_results$transcriptomics$tables, c("heme_4h", "heme_24h"))
    expect_identical(res$config$global$organism, "Mus musculus")
    expect_identical(res$config$global$omics_present, c("transcriptomics", "proteomics"))
    expect_identical(unlist(res$config$design$contrasts), c("heme_4h", "heme_24h"))
    # Each layer's own cut-offs travel; its raw input files do not.
    expect_identical(res$config$modes$rna$de$linear_fc_cutoff, 1.5)
    expect_null(res$config$modes$rna$files)
    expect_null(res$config$modes$proteomics$files)
    expect_identical(res$config$modes$rna$pathway$gmt_file, "/proj_rna/data/KEGG_x.gmt")

    # Numeric ids resolved to proteins; fold changes unrounded on both read paths.
    std <- extract_de_tables(res$de_results$proteomics, "proteomics", res$harmonization)
    want <- setNames(ld$bundles$proteomics$de$summary_df$log2FC.imputs.early,
                     sprintf("P%02d", 12:1))
    expect_equal(setNames(std$heme_4h$log2fc, std$heme_4h$feature_id), want, tolerance = 1e-12)
    expect_equal(nrow(res$harmonization$gene_protein_mapping), 12L)
})

test_that("the downloaded KEGG tables give way to the layer's own GMT only with kegg_gmt", {
    dir <- withr::local_tempdir()
    ld <- ba_loaded()
    build <- function(cfg) suppressMessages(
        build_bundle_analysis_inputs(ld, ba_linked(ld), ba_contrasts(), cfg))
    cfg <- ba_config(dir)
    res <- build(cfg)
    tabs <- res$enrichment_results$transcriptomics$pathway_results
    expect_named(tabs, c("heme_4h", "heme_24h"))
    expect_named(tabs$heme_4h, "KEGG_x_fgsea")
    expect_identical(tabs$heme_4h$KEGG_x_fgsea$contrast, "heme_4h")
    expect_silent(assert_layer_kegg_local(res$config, "transcriptomics"))
    expect_null(res$enrichment_results$proteomics)

    cfg$modes$multiomics$enrichment$kegg_gmt <- NULL
    expect_length(build(cfg)$enrichment_results$transcriptomics$pathway_results$heme_4h, 2L)

    # Without a KEGG GMT of its own the layer keeps its tables, and is refused.
    cfg <- ba_config(dir)
    ld$bundles$rnaseq$config$modes$rna$pathway$gmt_file <- NULL
    res <- build(cfg)
    expect_length(res$enrichment_results$transcriptomics$pathway_results$heme_4h, 2L)
    expect_error(assert_layer_kegg_local(res$config, "transcriptomics"), "online KEGG download")
})

test_that("the RNA-protein comparison runs from bundles for every contrast", {
    dir <- withr::local_tempdir()
    out <- file.path(dir, "rna_protein_correlation")
    ld <- ba_loaded()
    inputs <- suppressMessages(build_bundle_analysis_inputs(ld, ba_linked(ld), ba_contrasts(),
                                                            ba_config(dir)))
    dir.create(file.path(out, "per_contrast", "old"), recursive = TRUE)
    res <- suppressMessages(suppressWarnings(mod_multiomics_bundle_rna_protein(inputs, out)))
    expect_named(res$de_concordance, c("heme_4h", "heme_24h"))
    expect_equal(sum(res$de_concordance$heme_4h$protein_sig), 2L)
    expect_false(dir.exists(file.path(out, "per_contrast", "old")))
    summ <- read.csv(file.path(out, "tables", "rna_protein_de_correlation_summary.csv"))
    d <- res$de_concordance$heme_4h
    either <- d$rna_sig | d$protein_sig
    row <- summ[summ$contrast == "heme_4h" & summ$subset == "either_hit", ]
    expect_equal(row$n, sum(either))
    expect_equal(row$pearson_r, cor(d$rna_log2FC[either], d$protein_log2FC[either]),
                 tolerance = 1e-12)

    # No mapping: skipped, and the earlier run's files go.
    inputs$harmonization$gene_protein_mapping <- NULL
    expect_null(suppressMessages(mod_multiomics_bundle_rna_protein(inputs, out)))
    expect_false(dir.exists(file.path(out, "tables")))
})

test_that("a missing mapping file and unread enrichment keys are refused", {
    dir <- withr::local_tempdir()
    cfg <- ba_config(dir)
    expect_length(bundle_analysis_files(cfg), 1L)
    cfg$modes$multiomics$gene_protein_mapping_file <- "gone.csv"
    expect_error(bundle_analysis_files(cfg), "not found")

    mo <- list(bundles = list(rnaseq = "/r", proteomics = "/p"),
               enrichment = list(run_enrichment = TRUE))
    expect_true(validate_multiomics_bundle_config(mo))
    mo$enrichment$loadings <- list(method = "gsea")
    expect_error(validate_multiomics_bundle_config(mo), "loadings")
    mo$enrichment <- list(run_enrichment = "yes")
    expect_error(validate_multiomics_bundle_config(mo), "true or false")
})

test_that("without a contrasts map the first layer's label names the comparison", {
    ct <- data.frame(canonical_key = c("bvsa", "bvsa"), omics = c("rnaseq", "proteomics"),
                     label = c("B_vs_A", "B vs. A"))
    expect_identical(bundle_contrast_names(ct, list()), c("B_vs_A", "B_vs_A"))
})

test_that("bundle mode plans the pathway, RNA-protein and report targets", {
    skip_if_not_installed("targets")
    withr::local_package("targets")
    names <- vapply(c(pipe_multiomics_bundle_inputs(), pipe_multiomics_bundle_analyses()),
                    function(t) t$settings$name, "")
    expect_true(all(c("multiomics_cross_enrichment", "multiomics_multigsea",
                      "multiomics_rna_protein_corr", "multiomics_report") %in% names))
    expect_false(anyDuplicated(names) > 0)
})
