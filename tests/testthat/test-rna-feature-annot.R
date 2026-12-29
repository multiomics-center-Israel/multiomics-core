# tests/testthat/test-rna-feature-annot.R
#
# feature_annot in the RNA Shiny payload, with and without an external
# annotation file (files.annotation). The contract is that its row names are
# the feature ids of expr_norm: a consumer looks a gene up by row name, so a
# table keyed 1, 2, 3 annotates nothing. These tests pin:
#   - that contract, from the file on disk to the payload, per annotation.source;
#   - which column supplies the gene ids, with nothing guessed;
#   - unmatched, blank and repeated annotation ids;
#   - that an annotation file changes no other payload key.
# All data is synthetic.

rna_annot_ids <- c("ENSG00000000003", "ENSG00000000001", "ENSG00000000002")

rna_annot_config <- function(source, gene_id = "gene_id", dir = NULL, file = NULL) {
    list(
        project = list(dir = dir),
        paths = list(raw = "."),
        modes = list(rna = list(
            files = list(annotation = file),
            annotation = list(source = source),
            id_columns = list(gene_id = gene_id),
            de = list(padj_cutoff = 0.05, linear_fc_cutoff = 1.5),
            normalization = list(method = "TMMlogCPM"),
            effects = list(color = list("grp")),
            excel = list(group_cv = FALSE))))
}

# Payload of a small run with one contrast, so the DE keys are filled too.
export_rna_payload <- function(annot, config, ids = rna_annot_ids, row_data = NULL) {
    samples <- paste0("s", 1:4)
    mat <- matrix(as.numeric(seq_len(4 * length(ids))), ncol = 4,
                  dimnames = list(ids, samples))
    pre <- list(
        expr_filt = mat, expr_work = mat,
        meta = data.frame(sample = samples, grp = c("A", "A", "B", "B"),
                          row.names = samples, stringsAsFactors = FALSE),
        row_data = row_data %||% data.frame(gene_id = ids, stringsAsFactors = FALSE))
    de_res <- list(tables = list(B_vs_A = data.frame(
        FeatureID = ids, log2FoldChange = seq(2, 0, length.out = length(ids)),
        pvalue = 0.001, padj = 0.01, stringsAsFactors = FALSE)))
    contrasts <- data.frame(Contrast_name = "B_vs_A", Factor = "grp",
                            Numerator = "B", Denominator = "A",
                            stringsAsFactors = FALSE)
    suppressMessages(build_shiny_payload_rnaseq(
        pre = pre, de_res = de_res, inputs = list(contrasts = contrasts),
        config = config, annot = annot))
}

# Write a table as the annotation file and load it the way the pipeline does.
load_annot_file <- function(table, source, dir, gene_id = "gene_id") {
    utils::write.table(table, file.path(dir, "annotation.tsv"), sep = "\t",
                       row.names = FALSE, quote = FALSE)
    config <- rna_annot_config(source, gene_id, dir, "annotation.tsv")
    list(annot = suppressMessages(load_and_process_annotation(config)), config = config)
}

# ---- payload contract -----------------------------------------------------------

test_that("an Ensembl annotation file is keyed by the gene ids of expr_norm", {
    # File order differs from the expression matrix, and one gene was not measured.
    biomart <- data.frame(
        "Gene stable ID"   = c("ENSG00000000001", "ENSG00000000002",
                               "ENSG00000000003", "ENSG00000000009"),
        "Gene name"        = c("AAA1", "BBB2", "CCC3", "ZZZ9"),
        "Gene description" = c("alpha", "beta", "gamma", "unmeasured"),
        "Gene type"        = "protein_coding",
        check.names = FALSE)
    x <- load_annot_file(biomart, "Ensembl", withr::local_tempdir())
    p <- export_rna_payload(x$annot, x$config)

    expect_identical(rownames(p$feature_annot), rownames(p$expr_norm))
    expect_identical(p$feature_annot$Gene_Symbol, c("CCC3", "AAA1", "BBB2"))
    expect_named(p$feature_annot, c("Gene_Symbol", "Gene_Title", "Gene_Type"))
})

test_that("a Generic annotation file is keyed by its Gene column, wherever it is", {
    generic <- data.frame(gene_name = c("AAA1", "BBB2"), Gene = c("g1", "g2"),
                          start = c(10L, 20L))
    x <- load_annot_file(generic, "Generic", withr::local_tempdir())
    p <- export_rna_payload(x$annot, x$config, ids = c("g2", "g1"))

    expect_identical(rownames(p$feature_annot), c("g2", "g1"))
    expect_identical(p$feature_annot$gene_name, c("BBB2", "AAA1"))
    expect_identical(p$feature_annot$start, c(20L, 10L))
    expect_false("Gene" %in% names(p$feature_annot))
})

test_that("without an annotation file feature_annot still comes from row_data", {
    row_data <- data.frame(gene_id = rna_annot_ids, symbol = c("CCC3", "AAA1", "BBB2"),
                           stringsAsFactors = FALSE)
    p <- export_rna_payload(NULL, rna_annot_config("Ensembl"), row_data = row_data)
    expect_identical(p$feature_annot, build_feature_annot(row_data, "gene_id"))
    expect_identical(rownames(p$feature_annot), rownames(p$expr_norm))
})

test_that("an annotation file changes no payload key except feature_annot", {
    annot <- data.frame(Gene = rna_annot_ids, gene_name = c("CCC3", "AAA1", "BBB2"),
                        stringsAsFactors = FALSE)
    config <- rna_annot_config("Generic")
    with_file    <- export_rna_payload(annot, config)
    without_file <- export_rna_payload(NULL, config)

    # The comparison means nothing if the DE keys are empty.
    expect_gt(nrow(with_file$de_sig_stats), 0)
    expect_false(is.null(with_file$de_expr_norm))
    expect_identical(names(with_file), names(without_file))
    same <- setdiff(names(with_file), c("feature_annot", "payload_created_at"))
    expect_identical(with_file[same], without_file[same])
})

# ---- gene id column ---------------------------------------------------------------

test_that("id_columns$gene_id names the id column when the source has none", {
    annot <- data.frame(note = c("n1", "n2"), Locus.tag = c("g1", "g2"),
                        stringsAsFactors = FALSE)
    # read.delim() turns the header "Locus tag" into Locus.tag.
    out <- suppressMessages(prepare_rna_feature_annot(
        annot, c("g2", "g1"), source = "NCBI_GTF", gene_id_col = "Locus tag"))
    expect_identical(rownames(out), c("g2", "g1"))
    expect_identical(out$note, c("n2", "n1"))
})

test_that("an unknown id column is reported, not replaced by the first column", {
    # The first column holds the right ids, but nothing says that it does.
    annot <- data.frame(some_id = c("g1", "g2"), gene_name = c("AAA1", "BBB2"),
                        stringsAsFactors = FALSE)
    expect_warning(
        p <- export_rna_payload(annot, rna_annot_config("Generic"), ids = c("g1", "g2")),
        "no gene id column.*'Gene' / 'gene_id'")
    # The payload is the one a run without the file writes.
    expect_identical(rownames(p$feature_annot), c("g1", "g2"))
    expect_identical(ncol(p$feature_annot), 0L)
})

# ---- matching ----------------------------------------------------------------------

test_that("genes without an annotation row, and blank annotation ids, are safe", {
    annot <- data.frame(Gene = c("g1", NA, "", " g3 "),
                        gene_name = c("AAA1", "lost1", "lost2", "CCC3"),
                        stringsAsFactors = FALSE)
    out <- suppressMessages(prepare_rna_feature_annot(annot, c("g1", "g2", "g3"), "Generic"))
    expect_identical(rownames(out), c("g1", "g2", "g3"))
    expect_identical(out$gene_name, c("AAA1", NA, "CCC3"))
})

test_that("repeated annotation rows count once; conflicting ones are left blank", {
    annot <- data.frame(Gene = c("g1", "g1", "g2", "g2", "g3"),
                        gene_name = c("AAA1", "AAA1", "BBB2", "XXX9", "CCC3"),
                        stringsAsFactors = FALSE)
    expect_warning(
        out <- suppressMessages(prepare_rna_feature_annot(annot, c("g1", "g2", "g3"), "Generic")),
        "1 gene\\(s\\) match several different annotation rows \\(for example 'g2'\\)")
    expect_identical(rownames(out), c("g1", "g2", "g3"))
    expect_identical(out$gene_name, c("AAA1", NA, "CCC3"))
})

test_that("only Ensembl gene ids are also matched without their version", {
    annot <- data.frame(Gene = c("ENSG00000000001", "ENSG00000000002.4", "AT1G01010"),
                        gene_name = c("AAA1", "BBB2", "NAC001"), stringsAsFactors = FALSE)
    ids <- c("ENSG00000000001.7", "ENSG00000000002", "AT1G01010.1")
    out <- suppressMessages(prepare_rna_feature_annot(annot, ids, "Generic"))
    expect_identical(rownames(out), ids)
    expect_identical(out$gene_name, c("AAA1", "BBB2", NA))
})

test_that("an annotation that matches no gene is reported and not exported", {
    annot <- data.frame(Gene = c("x1", "x2"), gene_name = c("AAA1", "BBB2"),
                        stringsAsFactors = FALSE)
    expect_warning(
        p <- export_rna_payload(annot, rna_annot_config("Generic"), ids = c("g1", "g2")),
        "none of the ids in annotation column 'Gene'")
    expect_identical(rownames(p$feature_annot), c("g1", "g2"))
    expect_identical(ncol(p$feature_annot), 0L)
})
