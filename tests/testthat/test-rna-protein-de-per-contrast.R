# RNA-protein log2FC comparison covers every contrast, not the first.
#
# run_rna_protein_correlation() read files.de_table as one CSV per contrast, so
# a wide summary table (or a TSV) fell through to a fallback that took the
# first contrast only. It now takes the per-contrast tables from the layers'
# own DE results, pairs contrasts by name, marks hits with each layer's own
# cut-offs, and writes Pearson and Spearman per contrast.
#
# All fixtures synthetic.

per_contrast_fixture <- function() {
    genes <- sprintf("G%02d", 1:12)
    prots <- sprintf("P%02d", 1:12)
    # One protein group spanning two genes: two pairs, one per gene.
    prots[1] <- "P01;P99"
    mapping <- data.frame(gene_id = c(genes, "G99"),
                          protein_id = c(prots, "P01;P99"),
                          stringsAsFactors = FALSE)

    lfc_a <- c(-1.5, 1.2, -0.8, 0.3, 2.1, -2.0, 0.9, -1.1, 0.2, 1.7, -0.4, 1.4)
    lfc_b <- rev(lfc_a)
    rna_tab <- function(lfc) {
        data.frame(log2FoldChange = c(lfc, 0.5),
                   padj = c(rep(0.01, 6), rep(0.5, 6), 0.01),
                   FeatureID = c(genes, "G99"),
                   row.names = c(genes, "G99"), stringsAsFactors = FALSE)
    }
    # RNA lists the contrasts in the other order: pairing must go by name.
    rna_res <- list(dds = NULL, tables = list(c2 = rna_tab(lfc_b), c1 = rna_tab(lfc_a)))

    prot_lfc_a <- c(-2.0, 0.7, -1.4, -0.1, 1.3, -0.5, 1.6, -1.9, 1.0, 0.4, -0.6, 0.8)
    prot_lfc_b <- rev(prot_lfc_a)
    summary_df <- data.frame(
        FeatureID = prots,
        log2FC.imputs.c1 = prot_lfc_a, padj.imputs.c1 = 0.01,
        pass.imputs.c1 = c(1, 1, 1, NA, NA, NA, NA, NA, NA, NA, NA, NA),
        log2FC.imputs.c2 = prot_lfc_b, padj.imputs.c2 = 0.01,
        pass.imputs.c2 = NA,
        stringsAsFactors = FALSE, check.names = FALSE)
    prot_res <- list(summary_df = summary_df)

    config <- list(modes = list(rna = list(de = list(p_cutoff = 0.05, linear_fc_cutoff = 1.5))))
    list(mapping = mapping, rna_res = rna_res, prot_res = prot_res, config = config,
         lfc_a = lfc_a, prot_lfc_a = prot_lfc_a)
}

test_that(".de_tables_by_contrast returns every contrast with the layer's hit call", {
    fx <- per_contrast_fixture()

    rna <- .de_tables_by_contrast(fx$rna_res, "rna", fx$config)
    expect_setequal(names(rna), c("c1", "c2"))
    # padj <= 0.05 and |log2FC| >= log2(1.5): G04 (|0.3|) misses on fold change,
    # G07 onwards on padj.
    expect_equal(rna$c1$sig[1:7], c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE))

    prot <- .de_tables_by_contrast(fx$prot_res, "proteomics", fx$config)
    expect_setequal(names(prot), c("c1", "c2"))
    expect_equal(prot$c1$log2FC, fx$prot_lfc_a)
    # The pass flag decides, not padj: every padj is 0.01 here.
    expect_equal(sum(prot$c1$sig), 3L)
    expect_equal(sum(prot$c2$sig), 0L)

    expect_length(.de_tables_by_contrast(NULL, "rna", fx$config), 0)
})

test_that("per-contrast concordance pairs by name and keeps multi-gene groups", {
    skip_if_not_installed("MultiAssayExperiment")
    skip_if_not_installed("SummarizedExperiment")
    fx <- per_contrast_fixture()
    out_dir <- withr::local_tempdir()

    # Part 1 (sample-level) needs a MAE; the per-contrast step under test does not.
    mini_se <- function(ids) {
        m <- matrix(0, nrow = length(ids), ncol = 2, dimnames = list(ids, c("S1", "S2")))
        SummarizedExperiment::SummarizedExperiment(assays = list(counts = m))
    }
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(transcriptomics = mini_se(unique(fx$mapping$gene_id)),
                           proteomics = mini_se(unique(fx$mapping$protein_id))))

    res <- suppressMessages(suppressWarnings(run_rna_protein_correlation(
        mae = mae,
        de_results = list(transcriptomics = fx$rna_res, proteomics = fx$prot_res),
        gene_protein_mapping = fx$mapping, config = fx$config, out_dir = out_dir)))

    expect_setequal(names(res$de_concordance), c("c1", "c2"))
    c1 <- res$de_concordance$c1
    # P01;P99 pairs with both G01 and G99.
    expect_setequal(c1$gene_id[c1$protein_id == "P01;P99"], c("G01", "G99"))
    # c1 RNA came from the second RNA table: name, not position.
    expect_equal(c1$rna_log2FC[match("G05", c1$gene_id)], fx$lfc_a[5])

    summ <- read.csv(file.path(out_dir, "tables", "rna_protein_de_correlation_summary.csv"))
    all_c1 <- summ[summ$contrast == "c1" & summ$subset == "all_pairs", ]
    expect_equal(all_c1$n, nrow(c1))
    expect_equal(all_c1$pearson_r,
                 unname(cor(c1$rna_log2FC, c1$protein_log2FC)), tolerance = 1e-12)
    expect_equal(all_c1$spearman_rho,
                 unname(cor(c1$rna_log2FC, c1$protein_log2FC, method = "spearman")),
                 tolerance = 1e-12)
    expect_setequal(unique(summ$subset), c("all_pairs", "either_hit", "rna_hit", "protein_hit", "both_hit"))
})

test_that("contrasts pair on normalize_contrast_key, never by position across names", {
    skip_if_not_installed("MultiAssayExperiment")
    skip_if_not_installed("SummarizedExperiment")
    fx <- per_contrast_fixture()
    mini_se <- function(ids) {
        m <- matrix(0, nrow = length(ids), ncol = 2, dimnames = list(ids, c("S1", "S2")))
        SummarizedExperiment::SummarizedExperiment(assays = list(counts = m))
    }
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(transcriptomics = mini_se(unique(fx$mapping$gene_id)),
                           proteomics = mini_se(unique(fx$mapping$protein_id))))
    names(fx$rna_res$tables) <- c("C_vs_D", "A_vs_B")
    respell <- function(sdf, from, to) {
        names(sdf) <- sub(paste0("\\.", from, "$"), paste0(".", to), names(sdf))
        sdf
    }
    run <- function(prot_res) suppressMessages(run_rna_protein_correlation(
        mae = mae, de_results = list(transcriptomics = fx$rna_res, proteomics = prot_res),
        gene_protein_mapping = fx$mapping, config = fx$config, out_dir = NULL))

    # Proteomics spells one contrast differently and lacks the other.
    p1 <- fx$prot_res
    p1$summary_df <- respell(respell(p1$summary_df, "c1", "A vs B"), "c2", "E vs F")
    expect_warning(res <- run(p1), "not compared")
    expect_equal(names(res$de_concordance), "A_vs_B")

    # No shared key: nothing is paired, not tables 1 and 2 by position.
    p2 <- fx$prot_res
    p2$summary_df <- respell(respell(p2$summary_df, "c1", "X vs Y"), "c2", "E vs F")
    expect_warning(res2 <- run(p2), "not compared")
    expect_null(res2$de_concordance)
})

test_that("one layer's fallback keeps the other layer's own tables", {
    fx <- per_contrast_fixture()
    dir <- withr::local_tempdir()
    d <- fx$prot_res$summary_df
    write.csv(data.frame(FeatureID = d$FeatureID, logFC = d$log2FC.imputs.c1,
                         adj.P.Val = d$padj.imputs.c1),
              file.path(dir, "p_c1.csv"), row.names = FALSE)
    fx$config$project <- list(dir = dir)
    fx$config$paths <- list(raw = ".")
    fx$config$modes$proteomics <- list(files = list(de_table = "p_c1.csv"),
                                       de = list(contrasts = list("c1")))
    res <- suppressMessages(suppressWarnings(run_rna_protein_correlation(
        mae = NULL, de_results = list(transcriptomics = fx$rna_res),
        gene_protein_mapping = fx$mapping, config = fx$config, out_dir = NULL)))
    expect_named(res$de_concordance, "c1")
    # RNA hits are still the layer's own call: G04 is padj 0.01 but |0.3|.
    c1 <- res$de_concordance$c1
    expect_false(c1$rna_sig[c1$gene_id == "G04"])
})

test_that("contrast names one layer cannot tell apart are refused", {
    fx <- per_contrast_fixture()
    names(fx$rna_res$tables) <- c("A_vs_B", "A vs B")
    expect_error(suppressMessages(run_rna_protein_correlation(
        mae = NULL, de_results = list(transcriptomics = fx$rna_res, proteomics = fx$prot_res),
        gene_protein_mapping = fx$mapping, config = fx$config, out_dir = NULL)),
        "cannot be told apart")
})

test_that("the configured protein id column is read", {
    fx <- per_contrast_fixture()
    names(fx$prot_res$summary_df)[1] <- "Accession"
    expect_length(.de_tables_by_contrast(fx$prot_res, "proteomics", fx$config), 0)
    fx$config$modes$proteomics$de_table$id_col <- "Accession"
    expect_length(.de_tables_by_contrast(fx$prot_res, "proteomics", fx$config), 2)
})
