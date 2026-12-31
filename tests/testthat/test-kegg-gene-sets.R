# Local KEGG gene sets for the multiomics enrichment steps
# (R/domain/multiomics/07k_kegg_gene_sets.R).
#
# modes.multiomics.enrichment.kegg_gmt replaces the KEGG REST download with a
# GMT on disk. Unset, every producer keeps the online route; set, they all use
# the same NCBI-gene-id sets. All fixtures are synthetic.

write_gmt <- function(lines) {
    path <- tempfile(fileext = ".gmt")
    writeLines(lines, path)
    path
}

gmt_config <- function(kegg_gmt, raw = tempdir()) {
    list(global = list(organism = "no_such_organism"),
         paths = list(raw = raw),
         modes = list(multiomics = list(enrichment = list(kegg_gmt = kegg_gmt))))
}

symbol_map <- function(symbols) {
    known <- c(GA = "101", GB = "102", GC = "103")
    stats::setNames(unname(known[symbols]), symbols)
}


# ---- the resolver ----------------------------------------------------------

test_that("no kegg_gmt keeps the online route", {
    expect_null(load_kegg_gene_sets(gmt_config(NULL)))
    expect_null(load_kegg_gene_sets(gmt_config("")))
})

test_that("a kegg_gmt that does not exist stops the run instead of downloading", {
    expect_error(load_kegg_gene_sets(gmt_config("/no/such/file.gmt")),
                 "does not exist")
})

test_that("more than one kegg_gmt is refused", {
    expect_error(load_kegg_gene_sets(gmt_config(list("a.gmt", "b.gmt"))),
                 "one GMT file")
})

test_that("an NCBI-gene-id GMT loads without an OrgDb", {
    path <- write_gmt(c("map00001\tPath one - Some species (sp)\t101\t102",
                        "map00002\tPath two - Some species (sp)\t102\t103"))
    sets <- load_kegg_gene_sets(gmt_config(path))
    expect_setequal(sets$t2g$term, c("map00001", "map00002"))
    expect_setequal(sets$t2g$gene, c("101", "102", "103"))
    expect_equal(sets$t2n$name[sets$t2n$term == "map00001"], "Path one")
})

test_that("a symbol GMT with no OrgDb to translate it is refused", {
    path <- write_gmt("map00001\tPath one\tGA\tGB")
    expect_error(load_kegg_gene_sets(gmt_config(path)), "no OrgDb")
})


# ---- symbol translation ----------------------------------------------------

test_that("symbols map to NCBI gene ids and unknown symbols are dropped", {
    gs <- list(map00001 = c("GA", "GB", "GZ"), map00002 = c("GZ"))
    attr(gs, "descriptions") <- c(map00001 = "Path one", map00002 = "Path two")
    expect_message(kegg_gmt_to_entrez_sets(gs, symbol_map), "1 of 3 gene symbols")
    sets <- suppressMessages(kegg_gmt_to_entrez_sets(gs, symbol_map))
    expect_equal(sort(sets$t2g$gene), c("101", "102"))
    # A set left with no genes is gone from both tables.
    expect_false("map00002" %in% sets$t2g$term)
    expect_false("map00002" %in% sets$t2n$term)
})

test_that("a GMT listing ids and symbols keeps its ids", {
    # Each gene appears as its NCBI id and its symbol, as some KEGG exports
    # write it. GZ has no id, but its numeric partner 109 must survive, and the
    # loss count covers the symbols only.
    gs <- list(map00001 = c("101", "GA", "109", "GZ"), map00002 = c("102", "GB"))
    expect_message(kegg_gmt_to_entrez_sets(gs, symbol_map), "1 of 3 gene symbols")
    sets <- suppressMessages(kegg_gmt_to_entrez_sets(gs, symbol_map))
    got <- split(sets$t2g$gene, sets$t2g$term)
    expect_setequal(got$map00001, c("101", "109"))
    expect_setequal(got$map00002, "102")
})

test_that("a GMT whose set names are not KEGG accessions is refused", {
    path <- write_gmt(c("map00001\tPath one\t101\t102",
                        "KEGG_GLYCOLYSIS\tGlycolysis\t102\t103"))
    expect_error(load_kegg_gene_sets(gmt_config(path)), "KEGG_GLYCOLYSIS")
})

test_that("only the trailing species suffix is stripped from names", {
    gs <- list(a = "GA", b = "GB", c = "GC")
    attr(gs, "descriptions") <- c(
        a = "Glycan biosynthesis - keratan sulfate - Some species (sp)",
        b = "Cytokine-receptor interaction - Some species (sp)",
        c = "")
    sets <- kegg_gmt_to_entrez_sets(gs, symbol_map)
    nm <- stats::setNames(sets$t2n$name, sets$t2n$term)
    expect_equal(nm[["a"]], "Glycan biosynthesis - keratan sulfate")
    expect_equal(nm[["b"]], "Cytokine-receptor interaction")
    # No description: the pathway id stands in.
    expect_equal(nm[["c"]], "c")
})

test_that("a GMT none of whose genes can be placed is refused", {
    gs <- list(a = c("GY", "GZ"))
    expect_error(suppressMessages(kegg_gmt_to_entrez_sets(gs, symbol_map)),
                 "None of the KEGG GMT")
})


# ---- producers -------------------------------------------------------------

test_that("with local sets, ENTREZ-to-KEGG conversion is the identity", {
    sets <- list(t2g = data.frame(term = "a", gene = "101"),
                 t2n = data.frame(term = "a", name = "A"))
    expect_equal(convert_entrez_to_kegg(c("101", "102"), "xyz", kegg_sets = sets),
                 c(`101` = "101", `102` = "102"))
})

test_that("the Fisher fallback scores the local sets without a download", {
    universe <- as.character(1:40)
    sets <- list(
        t2g = data.frame(term = rep(c("p1", "p2"), each = 10),
                         gene = c(as.character(1:10), as.character(21:30))),
        t2n = data.frame(term = c("p1", "p2"), name = c("Path one", "Path two")))
    res <- run_ora_kegg_fisher(sig_genes = as.character(1:8), all_genes = universe,
                               kegg_org = "xyz", min_gs = 5, max_gs = 500,
                               pval_cutoff = 0.05, kegg_sets = sets)
    expect_true("p1" %in% res$ID)
    expect_equal(res$pathway[res$ID == "p1"], "Path one")
    expect_false("p2" %in% res$ID)
})

test_that("kegg_enrich uses enricher on the local sets", {
    skip_if_not_installed("clusterProfiler")
    universe <- as.character(1:40)
    sets <- list(
        t2g = data.frame(term = rep(c("p1", "p2"), each = 10),
                         gene = c(as.character(1:10), as.character(21:30))),
        t2n = data.frame(term = c("p1", "p2"), name = c("Path one", "Path two")))
    res <- as.data.frame(kegg_enrich(as.character(1:8), universe, kegg_org = "xyz",
                                     kegg_sets = sets, minGSSize = 5,
                                     maxGSSize = 500, pvalueCutoff = 1,
                                     qvalueCutoff = 1))
    expect_true("p1" %in% res$ID)
    expect_equal(res$Description[res$ID == "p1"], "Path one")
})


# ---- reused layer results must not hide the download -----------------------
#
# Cross-omics enrichment keeps the RNA/proteomics layers' own pathway results
# as they stand, so with kegg_gmt set a layer that scored built-in KEGG would
# mix a second KEGG source into the cross-omics table.

layer_config <- function(rna_pathway = list(), prot_pathway = list(),
                         rna_enrichment = list()) {
    list(modes = list(rna = list(pathway = rna_pathway, enrichment = rna_enrichment),
                      proteomics = list(pathway = prot_pathway)))
}

test_that("each layer's pathway databases resolve with that layer's default", {
    expect_equal(resolve_pathway_databases(NULL, "rna"), c("GO", "KEGG"))
    expect_equal(resolve_pathway_databases(NULL, "proteomics"),
                 c("GO", "KEGG", "Reactome"))
    expect_equal(resolve_pathway_databases(list(databases = list("GO")), "rna"), "GO")
    expect_length(resolve_pathway_databases(list(databases = list()), "rna"), 0)
})

test_that("the all shorthand expands as load_gene_sets() expands it", {
    expect_equal(resolve_pathway_databases(list(databases = list("all")), "rna"),
                 c("GO", "KEGG", "Reactome"))
    expect_equal(resolve_pathway_databases(list(databases = list("GO", "all")),
                                           "proteomics"),
                 c("GO", "KEGG", "Reactome"))
})

test_that("a layer asking for all is flagged as downloading KEGG", {
    cfg <- layer_config(rna_pathway = list(databases = list("all")),
                        prot_pathway = list(databases = list("GO")))
    expect_equal(layers_with_kegg_download(cfg, c("transcriptomics", "proteomics")),
                 "transcriptomics")
    expect_error(assert_layer_kegg_local(cfg, "transcriptomics"), "all")
})

test_that("layers left on the default or naming KEGG are flagged", {
    cfg <- layer_config(rna_pathway = list(),
                        prot_pathway = list(databases = list("GO", "KEGG")))
    expect_setequal(layers_with_kegg_download(cfg, c("transcriptomics", "proteomics")),
                    c("transcriptomics", "proteomics"))
})

test_that("layers on GO plus a GMT, or RNA's local tables, are not flagged", {
    cfg <- layer_config(
        rna_pathway = list(databases = list("GO", "KEGG")),
        rna_enrichment = list(annotation_dir = "annotation/"),
        prot_pathway = list(databases = list("GO"), gmt_file = "kegg.gmt"))
    expect_length(layers_with_kegg_download(cfg, c("transcriptomics", "proteomics")), 0)
    # Metabolomics has no gene pathway step and is never flagged.
    expect_length(layers_with_kegg_download(layer_config(), "metabolomics"), 0)
})

test_that("reusing a layer scored on the download is refused", {
    cfg <- layer_config(prot_pathway = list(databases = list("GO", "KEGG")))
    expect_error(assert_layer_kegg_local(cfg, "proteomics"),
                 "modes.proteomics.pathway.databases")
    cfg_ok <- layer_config(prot_pathway = list(databases = list("GO")))
    expect_null(assert_layer_kegg_local(cfg_ok, "proteomics"))
})


# ---- the configured source is tracked and fails fast -------------------------

test_that("kegg_gmt_path gives character(0) when unset, for the file target", {
    expect_identical(kegg_gmt_path(gmt_config(NULL)), character(0))
    path <- write_gmt("map00001\tPath one\t101\t102")
    expect_identical(kegg_gmt_path(gmt_config(path)), path)
})

test_that("a producer refuses a missing GMT instead of scoring nothing", {
    # enrich_feature_list() scores inside a tryCatch; the source must be
    # resolved before it, or a missing file reads as "no pathways enriched".
    expect_error(
        enrich_feature_list(feature_ids = "F1", omics_type = "proteomics",
                            harmonization_res = list(), organism = "human",
                            kegg_org = "hsa", org_db = NULL,
                            config = gmt_config("/no/such/file.gmt")),
        "does not exist")
})
