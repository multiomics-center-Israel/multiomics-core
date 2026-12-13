# tests/testthat/test-rna-annotation-coverage.R
#
# Failure behaviour of the local annotation tables (#338):
#   - load_local_pathway_tables() records what happened to every requested
#     database, and skips a database that is unreadable or has an empty table
#     without stopping the others;
#   - the RNA module tells a missing or invalid database (skipped, run goes on)
#     from valid tables that share no id with the data (an error);
#   - the coverage record is written, and a stale one is removed.
# All data is synthetic.

write_pair <- function(dir, gene_file, name_file,
                       genes = c("g1", "g2", "g3"), terms = "path1") {
    writeLines(c("term\tgene", paste0(terms, "\t", genes)), file.path(dir, gene_file))
    writeLines(c("term\tname", paste0(unique(terms), "\tPathway ", unique(terms))),
               file.path(dir, name_file))
}

annotation_fixture <- function(env = parent.frame()) {
    dir <- withr::local_tempdir(.local_envir = env)
    write_pair(dir, "KEGG_pathway2gene.tab", "KEGG_pathway2name.tab")
    write_pair(dir, "GO2gene_BP.tab", "GO2name_BP.tab",
               genes = c("x1", "x2"), terms = "GO:0000001")
    dir
}

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# ---- the coverage record ------------------------------------------------------

test_that("coverage has one row per requested database, with its status and counts", {
    dir <- annotation_fixture()
    tabs <- quiet(load_local_pathway_tables(
        dir, databases = c("KEGG", "GO_BP", "GO_MF", "Reactome"),
        feature_ids = c("g1", "g2", "zzz")))
    cov <- attr(tabs, "coverage")

    expect_named(cov, c("database", "status", "n_pairs", "n_terms",
                        "n_duplicate_pairs", "n_features", "n_overlap"))
    expect_identical(cov$database, c("KEGG", "GO_BP", "GO_MF", "Reactome"))
    expect_identical(cov$status,
                     c("loaded", "loaded", "missing_file", "unknown_database"))
    expect_identical(cov$n_overlap, c(2L, 0L, NA, NA))
    expect_identical(cov$n_pairs, c(3L, 2L, NA, NA))
    expect_true(all(cov$n_features == 3L))
    expect_named(tabs, c("KEGG", "GO_BP"))
})

test_that("without feature ids the overlap is not applicable, not zero", {
    dir <- annotation_fixture()
    cov <- attr(quiet(load_local_pathway_tables(dir, databases = "KEGG")), "coverage")
    expect_identical(cov$status, "loaded")
    expect_true(is.na(cov$n_overlap))
    expect_true(is.na(cov$n_features))
})

# ---- one bad database does not stop the others ----------------------------------

test_that("an unreadable file skips that database with a warning naming the file", {
    dir <- annotation_fixture()
    file.create(file.path(dir, "GO2gene_BP.tab"))   # zero bytes: read.delim errors
    expect_warning(
        tabs <- suppressMessages(load_local_pathway_tables(dir, c("KEGG", "GO_BP"))),
        "GO_BP: could not read .*GO2gene_BP\\.tab"
    )
    expect_named(tabs, "KEGG")
    expect_identical(attr(tabs, "coverage")$status, c("loaded", "unreadable"))
})

test_that("an empty TERM2NAME table skips that database with a warning", {
    dir <- annotation_fixture()
    writeLines("term\tname", file.path(dir, "GO2name_BP.tab"))   # header only
    expect_warning(
        tabs <- suppressMessages(load_local_pathway_tables(dir, c("KEGG", "GO_BP"))),
        "GO_BP TERM2NAME table is empty after cleaning: .*GO2name_BP\\.tab"
    )
    expect_named(tabs, "KEGG")
    expect_identical(attr(tabs, "coverage")$status, c("loaded", "invalid"))
})

test_that("repeated term-gene rows are counted and reported, and left in place", {
    dir <- annotation_fixture()
    write_pair(dir, "KEGG_pathway2gene.tab", "KEGG_pathway2name.tab",
               genes = c("g1", "g2", "g2", "g2"))
    expect_message(
        tabs <- suppressWarnings(load_local_pathway_tables(dir, "KEGG")),
        "2 repeated term-gene row"
    )
    expect_identical(attr(tabs, "coverage")$n_duplicate_pairs, 2L)
    expect_identical(nrow(tabs$KEGG$TERM2GENE), 4L)
})

# ---- zero overlap versus a missing database -------------------------------------

load_with <- function(dir, databases, feature_ids) {
    tabs <- quiet(load_local_pathway_tables(dir, databases, feature_ids))
    list(tabs = tabs, coverage = attr(tabs, "coverage"))
}

test_that("valid tables with no id in common are an error that shows both id sets", {
    dir <- annotation_fixture()
    ids <- c("ENSG00000000001", "ENSG00000000002")
    l <- load_with(dir, c("KEGG", "GO_BP"), ids)
    err <- tryCatch(
        .stop_if_no_annotation_overlap(l$tabs, l$coverage, ids, dir),
        error = conditionMessage)
    expect_match(err, "None of the feature ids of this run")
    expect_match(err, "KEGG, GO_BP", fixed = TRUE)
    expect_match(err, "'ENSG00000000001'", fixed = TRUE)   # ids in the data
    expect_match(err, "'g1'", fixed = TRUE)                # ids in the tables
})

test_that("one database with overlap keeps the run going", {
    dir <- annotation_fixture()
    l <- load_with(dir, c("KEGG", "GO_BP"), c("g1", "other"))   # KEGG 1, GO_BP 0
    expect_null(.stop_if_no_annotation_overlap(l$tabs, l$coverage, c("g1", "other"), dir))
})

test_that("a missing database is not zero overlap", {
    dir <- annotation_fixture()
    # GO_MF has no files; KEGG overlaps. The run goes on.
    l <- load_with(dir, c("KEGG", "GO_MF"), "g1")
    expect_null(.stop_if_no_annotation_overlap(l$tabs, l$coverage, "g1", dir))

    # Nothing loaded at all: not this function's error either. The module keeps
    # its existing "no tables loaded" path for that.
    l <- load_with(dir, "GO_MF", "g1")
    expect_length(l$tabs, 0L)
    expect_null(.stop_if_no_annotation_overlap(l$tabs, l$coverage, "g1", dir))
})

# ---- in the module ----------------------------------------------------------------

offline_config <- function(annotation_dir, databases) {
    list(project = list(dir = NULL), params = list(seed = 1L),
         modes = list(rna = list(
             de = list(p_cutoff = 0.05),
             enrichment = list(annotation_dir = annotation_dir,
                               databases = databases, workers = 1))))
}

test_that("the offline route stops on zero overlap and still writes the coverage record", {
    dir <- annotation_fixture()
    out_dir <- withr::local_tempdir()
    cfg <- offline_config(dir, c("KEGG", "GO_BP", "GO_MF"))
    ids <- c("ENSG00000000001", "ENSG00000000002")

    expect_error(
        quiet(.run_local_enrichment(
            de_tables = list(c1 = data.frame(FeatureID = ids)), feature_ids = ids,
            enr_cfg = cfg$modes$rna$enrichment, config = cfg, out_dir = out_dir)),
        "None of the feature ids of this run"
    )
    cov <- read.csv(file.path(out_dir, "Enrichment", "annotation_coverage.csv"),
                    stringsAsFactors = FALSE)
    expect_identical(cov$database, c("KEGG", "GO_BP", "GO_MF"))
    expect_identical(cov$status, c("loaded", "loaded", "missing_file"))
    expect_identical(cov$n_overlap, c(0L, 0L, NA))
})

test_that("a coverage record from an earlier run does not outlive a disabled run", {
    out_dir <- withr::local_tempdir()
    stale <- file.path(out_dir, "Enrichment", "annotation_coverage.csv")
    dir.create(dirname(stale), recursive = TRUE)
    writeLines("database,status", stale)

    cfg <- list(modes = list(rna = list(pathway = list(enabled = TRUE),
                                        enrichment = list(enabled = FALSE))))
    suppressMessages(mod_rnaseq_pathway(de_res = NULL, pre = NULL, config = cfg,
                                        out_dir = out_dir))
    expect_false(file.exists(stale))
})
