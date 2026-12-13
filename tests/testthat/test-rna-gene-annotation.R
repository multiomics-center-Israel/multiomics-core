# tests/testthat/test-rna-gene-annotation.R
#
# Enrichment/gene_annotation.csv is written by the RNA annotation layer from
# the configured annotation file, independently of pathway enrichment. These
# tests pin:
#   - which columns are read per annotation.source, with nothing guessed;
#   - the matching rule: exact first, then an Ensembl-only version fallback,
#     with the DE feature ids kept as they are and ambiguity reported;
#   - the file's schema, and that a stale or foreign copy is never shown.
# All data is synthetic.

ensembl_annot <- function() {
    data.frame(
        Ensembl_ID  = c("ENSG00000000001", "ENSG00000000002", "ENSG00000000003"),
        Gene_Symbol = c("AAA1", "BBB2", ""),
        Gene_Title  = c("alpha", "beta", "no symbol"),
        Gene_Type   = "protein_coding",
        stringsAsFactors = FALSE
    )
}

de_res_with <- function(ids) {
    list(tables = list(A_vs_B = data.frame(FeatureID = ids, stringsAsFactors = FALSE)))
}

annot_source_config <- function(source) {
    list(modes = list(rna = list(annotation = list(source = source))))
}

# ---- rna_annotation_lookup() --------------------------------------------------

test_that("the Ensembl source reads the renamed BioMart columns", {
    lk <- rna_annotation_lookup(ensembl_annot(), "Ensembl")
    expect_named(lk, c("gene_id", "symbol", "description"))
    # A row without a symbol carries nothing to look up.
    expect_identical(lk$gene_id, c("ENSG00000000001", "ENSG00000000002"))
    expect_identical(lk$symbol, c("AAA1", "BBB2"))
    expect_identical(lk$description, c("alpha", "beta"))
})

test_that("the Generic source reads annotation-prep's Annotation.tab columns", {
    with_desc <- data.frame(Gene = c("g1", "g2"), gene_name = c("AAA1", "BBB2"),
                            gene_biotype = "protein_coding",
                            description = c("alpha", "beta"))
    lk <- rna_annotation_lookup(with_desc, "Generic")
    expect_identical(lk$gene_id, c("g1", "g2"))
    expect_identical(lk$symbol, c("AAA1", "BBB2"))
    expect_identical(lk$description, c("alpha", "beta"))

    # The UniProt and GAF builds carry protein_name instead of description.
    with_protein <- data.frame(Gene = "g1", gene_name = "AAA1", protein_name = "alpha kinase")
    expect_identical(rna_annotation_lookup(with_protein, "Generic")$description,
                     "alpha kinase")

    # Neither is required.
    bare <- data.frame(Gene = "g1", gene_name = "AAA1")
    expect_true(is.na(rna_annotation_lookup(bare, "Generic")$description))
})

test_that("no column is guessed: an unsupported source or missing column yields NULL", {
    looks_similar <- data.frame(gene_id = "g1", symbol = "AAA1", GeneName = "AAA1")
    expect_message(res <- rna_annotation_lookup(looks_similar, "Generic"),
                   "'Gene' / 'gene_name'")
    expect_null(res)

    expect_message(res <- rna_annotation_lookup(ensembl_annot(), "NCBI_GTF"),
                   "'Ensembl' or 'Generic' only")
    expect_null(res)
    expect_message(res <- rna_annotation_lookup(ensembl_annot(), NULL), "only")
    expect_null(res)

    expect_null(rna_annotation_lookup(NULL, "Ensembl"))
})

# ---- build_rna_gene_annotation() ----------------------------------------------

lookup_of <- function(gene_id, symbol) {
    data.frame(gene_id = gene_id, symbol = symbol,
               description = paste("about", symbol), stringsAsFactors = FALSE)
}

test_that("the table has the gene_annotation.csv schema and keeps the feature ids", {
    lk <- lookup_of(c("g1", "g2"), c("AAA1", "BBB2"))
    tab <- suppressMessages(build_rna_gene_annotation(c("g2", "g3", "g1", "g2"), lk))

    expect_named(tab, c("gene_id", "symbol", "description", "entrez_id"))
    expect_identical(tab$gene_id, c("g2", "g3", "g1"))        # input order, unique
    expect_identical(tab$symbol, c("BBB2", "g3", "AAA1"))     # no symbol -> own id
    expect_identical(tab$description, c("about BBB2", NA, "about AAA1"))
    expect_true(all(is.na(tab$entrez_id)))
})

test_that("the Gene: prefix is removed, as the report does before matching", {
    lk <- lookup_of("g1", "AAA1")
    tab <- suppressMessages(build_rna_gene_annotation("Gene:g1", lk))
    expect_identical(tab$gene_id, "g1")
    expect_identical(tab$symbol, "AAA1")
})

test_that("a versioned Ensembl feature id falls back to the unversioned annotation id", {
    lk <- lookup_of("ENSG00000000001", "AAA1")
    tab <- suppressMessages(build_rna_gene_annotation("ENSG00000000001.7", lk))
    expect_identical(tab$gene_id, "ENSG00000000001.7")        # original id kept
    expect_identical(tab$symbol, "AAA1")
})

test_that("the fallback also works when the annotation is the versioned side", {
    lk <- lookup_of("ENSG00000000001.7", "AAA1")
    tab <- suppressMessages(build_rna_gene_annotation("ENSG00000000001", lk))
    expect_identical(tab$gene_id, "ENSG00000000001")
    expect_identical(tab$symbol, "AAA1")
})

test_that("an exact match wins over the version fallback", {
    lk <- lookup_of(c("ENSG00000000001", "ENSG00000000001.7"), c("OLD1", "NEW1"))
    tab <- suppressMessages(build_rna_gene_annotation("ENSG00000000001.7", lk))
    expect_identical(tab$symbol, "NEW1")
})

test_that("suffixes are not stripped from identifiers that are not Ensembl gene ids", {
    # A locus-style id with a dotted suffix, and an Ensembl transcript id: both
    # stay unmatched, on either side of the comparison.
    lk <- lookup_of(c("AT1G01010", "ENST00000000001"), c("NAC001", "TX1"))
    tab <- suppressMessages(
        build_rna_gene_annotation(c("AT1G01010.1", "ENST00000000001.2"), lk))
    expect_identical(tab$symbol, c("AT1G01010.1", "ENST00000000001.2"))

    lk <- lookup_of("AT1G01010.1", "NAC001")
    tab <- suppressMessages(build_rna_gene_annotation("AT1G01010", lk))
    expect_identical(tab$symbol, "AT1G01010")
})

test_that("an id whose annotation rows disagree gets no symbol and a warning", {
    lk <- lookup_of(c("g1", "g1", "g2"), c("AAA1", "ZZZ9", "BBB2"))
    expect_warning(
        tab <- suppressMessages(build_rna_gene_annotation(c("g1", "g2"), lk)),
        "1 feature id\\(s\\) match annotation rows that name different gene symbols"
    )
    expect_identical(tab$symbol, c("g1", "BBB2"))
    expect_true(is.na(tab$description[1]))
})

test_that("identical duplicate rows are not an ambiguity", {
    lk <- lookup_of(c("g1", "g1"), c("AAA1", "AAA1"))
    expect_no_warning(
        tab <- suppressMessages(build_rna_gene_annotation("g1", lk)))
    expect_identical(tab$symbol, "AAA1")
})

test_that("two annotation versions with different symbols make the fallback ambiguous", {
    lk <- lookup_of(c("ENSG00000000001.1", "ENSG00000000001.2"), c("OLD1", "NEW1"))
    expect_warning(
        tab <- suppressMessages(build_rna_gene_annotation("ENSG00000000001.3", lk)),
        "different gene symbols"
    )
    expect_identical(tab$symbol, "ENSG00000000001.3")
})

test_that("an ambiguous exact match is not retried through the version fallback", {
    lk <- lookup_of(c("ENSG00000000001.7", "ENSG00000000001.7", "ENSG00000000001"),
                    c("AAA1", "ZZZ9", "BASE1"))
    expect_warning(
        tab <- suppressMessages(build_rna_gene_annotation("ENSG00000000001.7", lk)),
        "different gene symbols"
    )
    expect_identical(tab$symbol, "ENSG00000000001.7")
})

# ---- write_rna_gene_annotation() ----------------------------------------------

test_that("the file is written from the annotation, with no enrichment result needed", {
    out_dir <- withr::local_tempdir()
    de_res <- de_res_with(c("ENSG00000000001.4", "ENSG00000000002", "ENSG00000000009"))

    # pathway_res as mod_rnaseq_pathway() returns it when enrichment is disabled.
    disabled <- list(annotation = NULL, pathway_results = list(), plot_files = list())
    path <- suppressMessages(write_rna_gene_annotation(
        de_res, ensembl_annot(), annot_source_config("Ensembl"), out_dir, pathway_res = disabled))

    # The path is the target's value: the target tracks the file itself.
    expect_identical(path, file.path(out_dir, "Enrichment", "gene_annotation.csv"))
    written <- read.csv(path, stringsAsFactors = FALSE)
    expect_named(written, c("gene_id", "symbol", "description", "entrez_id"))
    expect_identical(written$gene_id,
                     c("ENSG00000000001.4", "ENSG00000000002", "ENSG00000000009"))
    expect_identical(written$symbol, c("AAA1", "BBB2", "ENSG00000000009"))
})

test_that("a stale file is removed when this run has no symbols to write", {
    for (annot in list(NULL, data.frame(unrelated = "x"))) {
        out_dir <- withr::local_tempdir()
        stale <- file.path(out_dir, "Enrichment", "gene_annotation.csv")
        dir.create(dirname(stale), recursive = TRUE)
        writeLines("gene_id,symbol\nold,OLD", stale)

        res <- suppressMessages(write_rna_gene_annotation(
            de_res_with("g1"), annot, annot_source_config("Generic"), out_dir))
        expect_identical(res, character(0))
        expect_false(file.exists(stale))
    }
})

test_that("a file from an earlier run is replaced, not merged", {
    out_dir <- withr::local_tempdir()
    target <- file.path(out_dir, "Enrichment", "gene_annotation.csv")
    dir.create(dirname(target), recursive = TRUE)
    writeLines("gene_id,symbol\nold,OLD", target)

    suppressMessages(write_rna_gene_annotation(
        de_res_with("ENSG00000000001"), ensembl_annot(), annot_source_config("Ensembl"), out_dir))
    written <- read.csv(target, stringsAsFactors = FALSE)
    expect_identical(written$gene_id, "ENSG00000000001")
})

# ---- the online route: one writer, from the enrichment result -------------------

# pathway_res as the online route returns it: the annotation it looked up, with
# the gene ids of the DE tables.
online_pathway_res <- function() {
    list(annotation = list(
             annotation = data.frame(gene_id = c("ENSG00000000001.4", "ENSG00000000002"),
                                     symbol = c("ONLINE1", "ONLINE2"),
                                     description = c("one", "two"),
                                     entrez_id = c("11", "22"),
                                     stringsAsFactors = FALSE),
             stats = list(source = "orgdb")),
         pathway_results = list(), plot_files = list())
}

test_that("the online route's annotation is written as that route returned it", {
    out_dir <- withr::local_tempdir()
    path <- suppressMessages(write_rna_gene_annotation(
        de_res_with(c("ENSG00000000001.4", "ENSG00000000002")), ensembl_annot(),
        annot_source_config("Ensembl"), out_dir, pathway_res = online_pathway_res()))

    written <- read.csv(path, stringsAsFactors = FALSE, colClasses = "character")
    expect_identical(written, online_pathway_res()$annotation$annotation)
})

test_that("a deleted or stale file is rebuilt from a cached online result", {
    # The enrichment module is not rerun here: only its stored result is read,
    # as when rna_pathway_res is up to date and this target is not.
    out_dir <- withr::local_tempdir()
    anno_file <- file.path(out_dir, "Enrichment", "gene_annotation.csv")
    run <- function() suppressMessages(write_rna_gene_annotation(
        de_res_with("ENSG00000000001.4"), NULL, annot_source_config("Ensembl"),
        out_dir, pathway_res = online_pathway_res()))

    run()
    unlink(anno_file)
    expect_identical(run(), anno_file)
    expect_true(file.exists(anno_file))

    writeLines("gene_id,symbol\nold,OLD", anno_file)
    run()
    expect_identical(read.csv(anno_file, stringsAsFactors = FALSE)$symbol,
                     c("ONLINE1", "ONLINE2"))
})

test_that("an online run that returns no annotation does not keep an earlier file", {
    # skip_annotation, or an early return before annotation: annotation is NULL.
    out_dir <- withr::local_tempdir()
    anno_file <- file.path(out_dir, "Enrichment", "gene_annotation.csv")
    dir.create(dirname(anno_file), recursive = TRUE)
    writeLines("gene_id,symbol\nold,OLD", anno_file)
    no_annotation <- list(annotation = NULL, pathway_results = list(), plot_files = list())

    # Without an annotation file there is nothing to write: the old file goes.
    res <- suppressMessages(write_rna_gene_annotation(
        de_res_with("g1"), NULL, annot_source_config("Ensembl"), out_dir,
        pathway_res = no_annotation))
    expect_identical(res, character(0))
    expect_false(file.exists(anno_file))

    # With one, the symbols come from it.
    writeLines("gene_id,symbol\nold,OLD", anno_file)
    suppressMessages(write_rna_gene_annotation(
        de_res_with("ENSG00000000001"), ensembl_annot(), annot_source_config("Ensembl"),
        out_dir, pathway_res = no_annotation))
    expect_identical(read.csv(anno_file, stringsAsFactors = FALSE)$symbol, "AAA1")
})

# ---- the online route itself -----------------------------------------------------

# Sourced functions live in one environment, not a package, so the two network
# steps of the online route are stubbed by assignment and restored afterwards.
stub_online_route <- function(gene_sets, env = parent.frame()) {
    target <- environment(mod_rnaseq_pathway)
    stubs <- list(
        annotate_genes_v2 = function(gene_ids, ...) list(
            annotation = data.frame(gene_id = gene_ids, symbol = paste0("SYM_", gene_ids),
                                    description = NA_character_, entrez_id = NA_character_,
                                    stringsAsFactors = FALSE),
            stats = list(source = "stub")),
        load_gene_sets = function(...) gene_sets
    )
    # One closure per function: defer() evaluates its expression at exit, when
    # a loop variable would hold the last name only.
    restore <- function(nm, real) {
        force(nm); force(real)
        withr::defer(assign(nm, real, envir = target), envir = env)
    }
    for (nm in names(stubs)) {
        restore(nm, get(nm, envir = target))
        assign(nm, stubs[[nm]], envir = target)
    }
}

online_config <- function() {
    list(modes = list(rna = list(
        annotation = list(organism = "Homo sapiens"),
        pathway = list(enabled = TRUE))))
}

test_that("an online run that returns early still hands its annotation to the writer", {
    # No gene set loads, so the route returns before it would have saved
    # anything. The annotation it looked up must still reach the file, with the
    # versioned ids of the DE tables, and a file from an earlier run must go.
    stub_online_route(gene_sets = list())
    out_dir <- withr::local_tempdir()
    anno_file <- file.path(out_dir, "Enrichment", "gene_annotation.csv")
    dir.create(dirname(anno_file), recursive = TRUE)
    writeLines("gene_id,symbol\nold,OLD", anno_file)

    ids <- c("ENSG00000000001.4", "ENSG00000000002.1")
    de_res <- list(tables = list(c1 = data.frame(
        FeatureID = ids, log2FoldChange = c(1, -1), pvalue = c(0.01, 0.02),
        padj = c(0.02, 0.03), stringsAsFactors = FALSE)))

    pathway_res <- suppressWarnings(suppressMessages(
        mod_rnaseq_pathway(de_res, list(expr_filt = NULL, meta = NULL),
                           online_config(), out_dir)))
    expect_length(pathway_res$pathway_results, 0L)
    # The module itself no longer writes or keeps the file's content current...
    expect_identical(pathway_res$annotation$annotation$gene_id, ids)

    # ...the writer does, from the module's result.
    path <- suppressMessages(write_rna_gene_annotation(
        de_res, NULL, online_config(), out_dir, pathway_res = pathway_res))
    written <- read.csv(path, stringsAsFactors = FALSE)
    expect_identical(written$gene_id, ids)
    expect_identical(written$symbol,
                     c("SYM_ENSG00000000001", "SYM_ENSG00000000002"))
})
