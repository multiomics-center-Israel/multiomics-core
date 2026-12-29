# tests/testthat/test-pipeline-orchestration.R
# Tests for pipeline orchestration functions (pipe_rnaseq, pipe_proteomics, etc.)
# Validates that each pipe function returns correctly structured lists of tar_target objects
# without evaluating the underlying data (testing DAG creation only).

skip_if_not_installed("targets")
library(targets)

# =============================================================================
# Helper: Extract target names from a list of tar_target objects
# =============================================================================
get_target_names <- function(target_list) {
    vapply(target_list, function(t) t$settings$name, character(1))
}

# =============================================================================
# Helper: Validate that every element in a target list is a proper target object
# =============================================================================
assert_valid_targets <- function(target_list) {
    expect_type(target_list, "list")
    expect_true(length(target_list) > 0, info = "Target list should not be empty")

    for (i in seq_along(target_list)) {
        tgt <- target_list[[i]]
        expect_true(
            !is.null(tgt$settings$name),
            info = sprintf("Element %d should have $settings$name", i)
        )
    }
}


# =============================================================================
# Tests: pipe_rnaseq()
# =============================================================================

test_that("pipe_rnaseq returns a valid target list", {
    result <- pipe_rnaseq()
    assert_valid_targets(result)
})

test_that("pipe_rnaseq contains expected target names", {
    result <- pipe_rnaseq()
    names <- get_target_names(result)
    expect_true("rna_input_files" %in% names)
    expect_true("rna_inputs" %in% names)
    expect_true("rna_pre" %in% names)
    expect_true("rna_de_res" %in% names)
    expect_true("rna_out_dir" %in% names)
})

test_that("the gene annotation export is in both RNA graphs and feeds the report", {
    target_deps <- function(tgt) {
        deps <- tgt$command$deps
        if (length(deps) > 0) return(deps)
        unlist(lapply(as.list(tgt$command$expr), all.vars))
    }
    for (skip in c(FALSE, TRUE)) {
        graph <- pipe_rnaseq(skip_outputs = skip)
        by_name <- setNames(graph, get_target_names(graph))
        expect_true("rna_gene_annotation" %in% names(by_name), info = skip)
        # After the enrichment module (whose online route writes the same file)
        # and from the annotation layer, not from the enrichment result alone.
        expect_true(all(c("rna_annot", "rna_de_res", "rna_pathway_res", "rna_out_dir")
                        %in% target_deps(by_name$rna_gene_annotation)), info = skip)
        # Tracked as a file, so a deleted or edited export is rebuilt.
        expect_identical(by_name$rna_gene_annotation$settings$format, "file", info = skip)
    }
    single <- pipe_rnaseq()
    by_name <- setNames(single, get_target_names(single))
    expect_true("rna_gene_annotation" %in% target_deps(by_name$rna_report))
})

test_that("pipe_rnaseq returns expected number of targets", {
    result <- pipe_rnaseq()
    expect_gte(length(result), 15)
})

test_that("everything that reads an RNA input file depends on rna_input_files", {
    # rna_input_files is format = "file", so editing a tracked file invalidates
    # whatever depends on it. rna_annot and rna_trinotate_main read
    # config$modes$rna$files themselves rather than going through rna_inputs --
    # so wiring only rna_inputs would leave an edited annotation file rebuilding
    # the inputs while these two kept serving objects built from the old file.
    result <- pipe_rnaseq()
    by_name <- setNames(result, get_target_names(result))

    expect_identical(by_name$rna_input_files$settings$format, "file")

    # $command$deps is what targets builds the DAG from, but it is internal;
    # falling back to the symbols in the command expression keeps this asserting
    # something real rather than passing vacuously if that field ever moves.
    target_deps <- function(tgt) {
        deps <- tgt$command$deps
        if (length(deps) > 0) return(deps)
        unlist(lapply(as.list(tgt$command$expr), all.vars))
    }

    for (nm in c("rna_inputs", "rna_annot", "rna_trinotate_main")) {
        deps <- target_deps(by_name[[nm]])
        expect_true(length(deps) > 0,
                    info = sprintf("%s reports no dependencies at all", nm))
        expect_true("rna_input_files" %in% deps,
                    info = sprintf("%s does not depend on rna_input_files", nm))
    }
})

test_that("the RNA bundle is a single-omics leaf written from finished objects", {
    single <- pipe_rnaseq()
    by_name <- setNames(single, get_target_names(single))

    # Only a complete single-omics run writes a bundle.
    expect_true("rna_bundle" %in% names(by_name))
    expect_false("rna_bundle" %in% get_target_names(pipe_rnaseq(skip_outputs = TRUE)))
    expect_identical(by_name$rna_bundle$settings$format, "file")

    target_deps <- function(tgt) {
        deps <- tgt$command$deps
        if (length(deps) > 0) return(deps)
        unlist(lapply(as.list(tgt$command$expr), all.vars))
    }
    expect_true(all(c("rna_pre", "rna_de_res", "rna_pathway_res", "rna_annot",
                      "rna_trinotate_main", "config") %in% target_deps(by_name$rna_bundle)))

    # A bundle failure must not stop the reporting targets (error = "continue")...
    expect_identical(by_name$rna_bundle$settings$error, "continue")

    # ...and the bundle does not wait for reporting: its contract is the
    # scientific results, not every report artefact.
    reporting <- c("rna_outputs_legacy", "rna_shiny_payload", "rna_fact_sheet",
                   "rna_exec_summary", "rna_report",
                   "rna_pipeline_summary")
    expect_length(intersect(reporting, target_deps(by_name$rna_bundle)), 0L)

    # A leaf: no other target reads it, so it cannot change any analysis or output.
    readers <- names(by_name)[vapply(by_name, function(tgt) {
        "rna_bundle" %in% target_deps(tgt)
    }, logical(1))]
    expect_length(readers, 0L)
})

test_that("every configured RNA input file is tracked, de_table lists included", {
    # load_omics_inputs() skips multi-value keys, but load_precomputed_rna_de()
    # reads files$de_table directly and supports one table per contrast. Left
    # out of the file target, editing one of them would leave the RNA branch
    # looking up to date -- exactly the staleness this target exists to stop.
    #
    # Evaluated rather than pattern-matched on the source: what matters is the
    # set of paths the target actually yields.
    cfg <- list(
        project = list(dir = "/proj"),
        paths = list(raw = "data"),
        modes = list(rna = list(files = list(
            metadata          = "rna/meta.csv",
            contrasts         = "rna/contrasts.csv",
            de_table          = list("rna/de_A.tsv", "rna/de_B.tsv"),
            annotation        = "",           # configured but empty: skipped
            is_logtransformed = FALSE         # a flag, not a path
        )))
    )

    result <- pipe_rnaseq()
    tgt <- setNames(result, get_target_names(result))$rna_input_files
    expr <- tgt$command$expr
    if (is.list(expr) || is.expression(expr)) expr <- expr[[1]]

    env <- new.env(parent = globalenv())
    env$config <- cfg
    paths <- eval(expr, envir = env)

    expect_true(all(c("/proj/data/rna/de_A.tsv", "/proj/data/rna/de_B.tsv")
                    %in% paths))
    expect_true(all(c("/proj/data/rna/meta.csv", "/proj/data/rna/contrasts.csv")
                    %in% paths))
    # An empty path and a logical flag are not files; a duplicate would make
    # targets track the same file twice.
    expect_length(paths, 4L)
    expect_false(any(duplicated(paths)))
})


# =============================================================================
# Tests: pipe_proteomics()
# =============================================================================

test_that("pipe_proteomics returns a valid target list", {
    result <- pipe_proteomics()
    assert_valid_targets(result)
})

test_that("pipe_proteomics contains expected target names", {
    result <- pipe_proteomics()
    names <- get_target_names(result)
    expect_true("prot_out_dir" %in% names)
    expect_true("prot_pre" %in% names)
    expect_true("prot_de_res" %in% names)
})

test_that("pipe_proteomics adds the pooled-ranking target beside the legacy one", {
    result <- pipe_proteomics()
    by_name <- setNames(result, get_target_names(result))
    expect_true("prot_pathway_pooled_res" %in% names(by_name))
    expect_true("prot_pathway_res" %in% names(by_name))

    target_expr <- function(tgt) {
        expr <- tgt$command$expr
        if (is.list(expr) || is.expression(expr)) expr <- expr[[1]]
        expr
    }
    # The legacy target still calls the legacy module, unchanged.
    expect_identical(target_expr(by_name$prot_pathway_res)[[1]], quote(mod_proteomics_pathway))
    expect_identical(target_expr(by_name$prot_pathway_pooled_res)[[1]],
                     quote(mod_proteomics_pathway_pooled))

    # The report waits for it.
    report_vars <- all.vars(target_expr(by_name$prot_report))
    expect_true("prot_pathway_pooled_res" %in% report_vars)
})

test_that("the pooled-ranking target is a single-omics output only", {
    # multiomics consumes prot_pathway_res; the pooled target must not be built
    # when only the core proteomics targets are requested.
    names_core <- get_target_names(pipe_proteomics(skip_outputs = TRUE))
    expect_false("prot_pathway_pooled_res" %in% names_core)
    expect_true("prot_pathway_res" %in% names_core)
})

test_that("pipe_proteomics returns expected number of targets", {
    result <- pipe_proteomics()
    expect_gte(length(result), 10)
})

test_that("the proteomics bundle is a single-omics leaf written from finished objects", {
    single <- pipe_proteomics()
    by_name <- setNames(single, get_target_names(single))

    expect_true("prot_bundle" %in% names(by_name))
    expect_false("prot_bundle" %in% get_target_names(pipe_proteomics(skip_outputs = TRUE)))
    expect_identical(by_name$prot_bundle$settings$format, "file")
    expect_identical(by_name$prot_bundle$settings$error, "continue")

    target_deps <- function(tgt) {
        deps <- tgt$command$deps
        if (length(deps) > 0) return(deps)
        unlist(lapply(as.list(tgt$command$expr), all.vars))
    }
    expect_true(all(c("prot_pre", "prot_de_res", "prot_pathway_res",
                      "prot_pathway_pooled_res", "config")
                    %in% target_deps(by_name$prot_bundle)))

    # Same contract as rna_bundle: scientific results, not report artefacts.
    reporting <- c("prot_qc_pre_obj", "prot_qc_post_obj", "prot_exports", "prot_ppi_res",
                   "prot_adv_stats", "prot_exec_summary",
                   "prot_report", "prot_pipeline_summary")
    expect_length(intersect(reporting, target_deps(by_name$prot_bundle)), 0L)

    readers <- names(by_name)[vapply(by_name, function(tgt) {
        "prot_bundle" %in% target_deps(tgt)
    }, logical(1))]
    expect_length(readers, 0L)
})

# A minimal pipeline around the real prot_input_files target, for the
# file-tracking tests below. `files` is modes$proteomics$files.
prot_input_files_paths <- function(files) {
    cfg <- list(project = list(dir = "/proj"), paths = list(raw = "data"),
                modes = list(proteomics = list(files = files)))
    result <- pipe_proteomics()
    tgt <- setNames(result, get_target_names(result))$prot_input_files
    expr <- tgt$command$expr
    if (is.list(expr) || is.expression(expr)) expr <- expr[[1]]
    env <- new.env(parent = globalenv())
    env$config <- cfg
    eval(expr, envir = env)
}

test_that("pre-computed proteomics DE tables are tracked as input files", {
    # load_precomputed_proteomics_de() reads files$de_table directly; left out
    # of the file target, editing one would leave prot_de_res and the bundle
    # built from it looking up to date with the old values.
    paths <- prot_input_files_paths(list(
        metadata  = "prot/meta.csv",
        contrasts = "prot/contrasts.csv",
        protein   = "prot/report.tsv",
        de_table  = list("prot/de_A.tsv", "prot/de_B.tsv")
    ))
    expect_true(all(c("/proj/data/prot/de_A.tsv", "/proj/data/prot/de_B.tsv",
                      "/proj/data/prot/meta.csv", "/proj/data/prot/contrasts.csv",
                      "/proj/data/prot/report.tsv") %in% paths))
    expect_false(any(duplicated(paths)))

    # Without de_table nothing extra is tracked.
    without <- prot_input_files_paths(list(metadata = "prot/meta.csv",
                                           contrasts = "prot/contrasts.csv",
                                           protein = "prot/report.tsv"))
    expect_setequal(without, c("/proj/data/prot/meta.csv", "/proj/data/prot/contrasts.csv",
                               "/proj/data/prot/report.tsv"))
})

test_that("editing a pre-computed DE table invalidates the proteomics DE chain", {
    skip_if_not_installed("withr")
    # Structurally: prot_de_res and prot_bundle sit downstream of the file target.
    result  <- pipe_proteomics()
    by_name <- setNames(result, get_target_names(result))
    # command$deps can be empty until targets analyses the pipeline; the
    # symbols of the command are what it reads.
    target_deps <- function(tgt) {
        deps <- tgt$command$deps
        if (length(deps) > 0) return(deps)
        unlist(lapply(as.list(tgt$command$expr), all.vars))
    }
    expect_true("prot_input_files" %in% target_deps(by_name$prot_inputs))
    expect_true("prot_inputs" %in% target_deps(by_name$prot_de_res))
    expect_true("prot_de_res" %in% target_deps(by_name$prot_bundle))

    # And by {targets} itself: build the real file target plus a reader, edit
    # one DE table, and ask what is outdated.
    repo <- normalizePath(if (dir.exists("R")) "." else "../..", mustWork = TRUE)
    proj <- withr::local_tempdir()
    raw  <- file.path(proj, "data")
    dir.create(raw)
    for (f in c("meta.csv", "contrasts.csv", "report.tsv", "de_A.tsv", "de_B.tsv")) {
        writeLines("x", file.path(raw, f))
    }
    saveRDS(list(project = list(dir = proj), paths = list(raw = "data"),
                 modes = list(proteomics = list(files = list(
                     metadata = "meta.csv", contrasts = "contrasts.csv",
                     protein = "report.tsv", de_table = list("de_A.tsv", "de_B.tsv"))))),
            file.path(proj, "cfg.rds"))
    writeLines(c(
        "library(targets)",
        sprintf("source(%s)", deparse(file.path(repo, "R/core/00_paths.R"))),
        sprintf("source(%s)", deparse(file.path(repo, "R/pipeline/proteomics/00_pipe_proteomics.R"))),
        "tgts <- pipe_proteomics()",
        "names(tgts) <- vapply(tgts, function(t) t$settings$name, character(1))",
        "list(tar_target(config, readRDS('cfg.rds')),",
        "     tgts$prot_input_files,",
        "     tar_target(de_reader, length(prot_input_files)))"
    ), file.path(proj, "_targets.R"))

    withr::with_dir(proj, {
        targets::tar_make(callr_function = NULL, reporter = "silent")
        expect_length(targets::tar_outdated(callr_function = NULL), 0L)
        writeLines("edited", file.path(raw, "de_B.tsv"))
        expect_true(all(c("prot_input_files", "de_reader")
                        %in% targets::tar_outdated(callr_function = NULL)))
    })
})


# =============================================================================
# Tests: pipe_metabolomics()
# =============================================================================

test_that("pipe_metabolomics returns a valid target list", {
    result <- pipe_metabolomics("pqn")
    assert_valid_targets(result)
})

test_that("pipe_metabolomics contains expected target names", {
    result <- pipe_metabolomics("pqn")
    names <- get_target_names(result)
    expect_true("metab_out_dir" %in% names)
    expect_true("metab_pre" %in% names)
    expect_true("metab_de_res" %in% names)
})

test_that("pipe_metabolomics returns expected number of targets", {
    result <- pipe_metabolomics("pqn")
    expect_gte(length(result), 8)
})

test_that("the metabolomics bundle is an analysis-mode leaf written from finished objects", {
    target_deps <- function(tgt) {
        deps <- tgt$command$deps
        if (length(deps) > 0) return(deps)
        unlist(lapply(as.list(tgt$command$expr), all.vars))
    }
    for (mcg in c(FALSE, TRUE)) {
        single  <- pipe_metabolomics("pqn", mummichog_enabled = mcg)
        by_name <- setNames(single, get_target_names(single))
        expect_true("metab_bundle" %in% names(by_name), info = mcg)
        expect_identical(by_name$metab_bundle$settings$format, "file")
        expect_identical(by_name$metab_bundle$settings$error, "continue")
        expect_true(all(c("metab_pre", "metab_de_res", "metab_enrichment_res",
                          "config") %in% target_deps(by_name$metab_bundle)), info = mcg)
        # Mummichog results are not part of the bundle.
        expect_false(any(grepl("mummichog", target_deps(by_name$metab_bundle))), info = mcg)

        # Scientific results only: no reporting, Shiny, feature selection.
        reporting <- c("metab_qc_pre_obj", "metab_clustering_obj",
                       "metab_standard_outputs", "metab_final_results",
                       "metab_shiny_payload", "metab_report",
                       "metab_pipeline_summary", "metab_feature_sel_res",
                       "metab_mummichog_exports")
        expect_length(intersect(reporting, target_deps(by_name$metab_bundle)), 0L)

        readers <- names(by_name)[vapply(by_name, function(tgt) {
            "metab_bundle" %in% target_deps(tgt)
        }, logical(1))]
        expect_length(readers, 0L)
    }
    # No bundle in QC-review mode (no DE) or when multiomics takes the outputs.
    expect_false("metab_bundle" %in% get_target_names(pipe_metabolomics(NULL)))
    expect_false("metab_bundle" %in% get_target_names(pipe_metabolomics("pqn",
                                                                        skip_outputs = TRUE)))
})

test_that("the lipidomics bundle is a leaf written from preprocessing and DE only", {
    target_deps <- function(tgt) {
        deps <- tgt$command$deps
        if (length(deps) > 0) return(deps)
        unlist(lapply(as.list(tgt$command$expr), all.vars))
    }
    single  <- pipe_lipidomics()
    by_name <- setNames(single, get_target_names(single))
    expect_true("lipid_bundle" %in% names(by_name))
    expect_identical(by_name$lipid_bundle$settings$format, "file")
    expect_identical(by_name$lipid_bundle$settings$error, "continue")
    deps <- target_deps(by_name$lipid_bundle)
    # The biological-samples view the DE tested, not lipid_pre with the pools.
    expect_true(all(c("lipid_pre_bio", "lipid_de_res", "config") %in% deps))
    expect_false("lipid_pre" %in% deps)

    # Neither the class analysis nor the optional pathway module, and no
    # reporting, Shiny or file-writing target.
    excluded <- c("lipid_class_res", "lipid_pathway_res", "lipid_biomarker_res",
                  "lipid_clustering_obj", "lipid_feature_sel_res", "lipid_qc_pre_obj",
                  "lipid_qc_enhanced", "lipid_pool_cv", "lipid_standard_outputs",
                  "lipid_final_results", "lipid_shiny_qc", "lipid_shiny_payload",
                  "lipid_qc_report", "lipid_report", "lipid_pipeline_summary")
    expect_length(intersect(excluded, deps), 0L)

    readers <- names(by_name)[vapply(by_name, function(tgt) {
        "lipid_bundle" %in% target_deps(tgt)
    }, logical(1))]
    expect_length(readers, 0L)
})

test_that("output folders are ordinary values; input and output files stay tracked", {
    # Every target writes into its omics' output folder. Tracked as a file
    # target, the folder's changing contents put it, and everything built
    # from it, out of date on every rerun; the bundles were rewritten with a
    # new ID each time. The files a target produces are tracked by that
    # target, and the input files by their own file targets.
    plans <- list(
        rna          = list(plan = pipe_rnaseq(),
                            tracked = c("rna_input_files", "rna_report", "rna_bundle")),
        proteomics   = list(plan = pipe_proteomics(),
                            tracked = c("prot_input_files", "prot_report", "prot_bundle")),
        metabolomics = list(plan = pipe_metabolomics("pqn"),
                            tracked = c("metab_input_files", "metab_final_results",
                                        "metab_report", "metab_bundle")),
        lipidomics   = list(plan = pipe_lipidomics(),
                            tracked = c("lipid_input_files", "lipid_final_results",
                                        "lipid_report", "lipid_bundle"))
    )
    out_dir <- c(rna = "rna_out_dir", proteomics = "prot_out_dir",
                 metabolomics = "metab_out_dir", lipidomics = "lipid_out_dir")
    for (om in names(plans)) {
        by_name <- setNames(plans[[om]]$plan, get_target_names(plans[[om]]$plan))
        expect_true(out_dir[[om]] %in% names(by_name), info = om)
        expect_false(identical(by_name[[out_dir[[om]]]]$settings$format, "file"), info = om)
        for (tgt in plans[[om]]$tracked) {
            expect_identical(by_name[[tgt]]$settings$format, "file", info = paste(om, tgt))
        }
    }
})

# The paths the real metab_input_files target yields for `files`.
metab_input_files_paths <- function(files) {
    cfg <- list(project = list(dir = "/proj"), paths = list(raw = "data"),
                modes = list(metabolomics = list(files = files)))
    result <- pipe_metabolomics("pqn")
    tgt <- setNames(result, get_target_names(result))$metab_input_files
    env <- new.env(parent = globalenv())
    env$config <- cfg
    value <- NULL
    for (e in as.list(tgt$command$expr)) value <- eval(e, env)
    value
}

test_that("the contrasts file and pre-computed DE tables are tracked as input files", {
    paths <- metab_input_files_paths(list(
        data = "metab/data.csv", metadata = "metab/meta.csv",
        contrasts = "metab/contrasts.csv",
        de_table = list("metab/de_B_vs_A.tsv", "/elsewhere/de_C_vs_A.tsv")
    ))
    # Relative DE tables are read under paths.raw, absolute ones as given --
    # how load_precomputed_metabolomics_de() resolves them.
    expect_true(all(c("/proj/data/metab/data.csv", "/proj/data/metab/meta.csv",
                      "/proj/data/metab/contrasts.csv", "/proj/data/metab/de_B_vs_A.tsv",
                      "/elsewhere/de_C_vs_A.tsv") %in% paths))
    expect_false(any(duplicated(paths)))

    without <- metab_input_files_paths(list(data = "metab/data.csv"))
    expect_identical(without, "/proj/data/metab/data.csv")
})

test_that("editing the contrasts file or a DE table invalidates the metabolomics inputs", {
    skip_if_not_installed("withr")
    repo <- normalizePath(if (dir.exists("R")) "." else "../..", mustWork = TRUE)
    proj <- withr::local_tempdir()
    raw  <- file.path(proj, "data")
    ext  <- file.path(proj, "external")
    dir.create(raw)
    dir.create(ext)
    for (f in c("data.csv", "meta.csv", "contrasts.csv", "de_B_vs_A.tsv")) {
        writeLines("x", file.path(raw, f))
    }
    writeLines("x", file.path(ext, "de_C_vs_A.tsv"))
    saveRDS(list(project = list(dir = proj), paths = list(raw = "data"),
                 modes = list(metabolomics = list(files = list(
                     data = "data.csv", metadata = "meta.csv", contrasts = "contrasts.csv",
                     de_table = list("de_B_vs_A.tsv", file.path(ext, "de_C_vs_A.tsv")))))),
            file.path(proj, "cfg.rds"))
    writeLines(c(
        "library(targets)",
        sprintf("source(%s)", deparse(file.path(repo, "R/core/00_paths.R"))),
        sprintf("source(%s)", deparse(file.path(repo, "R/pipeline/metabolomics/00_pipe_metabolomics.R"))),
        "tgts <- pipe_metabolomics('pqn')",
        "names(tgts) <- vapply(tgts, function(t) t$settings$name, character(1))",
        "list(tar_target(config, readRDS('cfg.rds')),",
        "     tgts$metab_input_files,",
        "     tar_target(input_reader, length(metab_input_files)))"
    ), file.path(proj, "_targets.R"))

    withr::with_dir(proj, {
        targets::tar_make(callr_function = NULL, reporter = "silent")
        expect_length(targets::tar_outdated(callr_function = NULL), 0L)

        writeLines("edited", file.path(raw, "contrasts.csv"))
        expect_true(all(c("metab_input_files", "input_reader")
                        %in% targets::tar_outdated(callr_function = NULL)))
        targets::tar_make(callr_function = NULL, reporter = "silent")
        expect_length(targets::tar_outdated(callr_function = NULL), 0L)

        # An absolute-path DE table outside paths.raw is tracked too.
        writeLines("edited", file.path(ext, "de_C_vs_A.tsv"))
        expect_true(all(c("metab_input_files", "input_reader")
                        %in% targets::tar_outdated(callr_function = NULL)))
    })
})

test_that("the metab shiny payload target passes only arguments the builder takes", {
    # save_shiny_payload_metabolomics() takes `...` and forwards it straight
    # into build_shiny_payload_metabolomics(), so an argument name the builder
    # has no formal for is an "unused argument" error R raises only while the
    # target builds. The unit tests call the builder directly and never see it,
    # and so does lint -- which leaves this call site uncovered. Check it here.
    result <- pipe_metabolomics("pqn")
    tgt <- setNames(result, get_target_names(result))$metab_shiny_payload
    expect_false(is.null(tgt))

    expr <- tgt$command$expr
    if (is.list(expr) || is.expression(expr)) expr <- expr[[1]]
    expect_identical(expr[[1]], quote(save_shiny_payload_metabolomics))

    # out_file is the wrapper's own formal; out_dir it derives and supplies.
    passed  <- setdiff(names(as.list(expr)), c("", "out_file"))
    expect_true(length(passed) > 0)
    expect_equal(setdiff(passed, names(formals(build_shiny_payload_metabolomics))),
                 character(0))
})

test_that("the report's mummichog file list tracks content, not just paths", {
    # metab_mummichog_report_files only re-exposes the pinned stage's tracked
    # paths. As an ordinary target it would hash that character vector, so a
    # rerun rewriting an EmpiricalCompound table in place would leave its hash
    # unchanged and metab_report up to date on last run's evidence. format =
    # "file" makes {targets} hash the files themselves, as it does upstream.
    # mummichog is opt-in, and the alias only exists in the enabled branch --
    # pipe_metabolomics() defaults to FALSE, which builds the NULL stand-ins.
    on <- pipe_metabolomics("pqn", mummichog_enabled = TRUE)
    on <- setNames(on, get_target_names(on))

    expect_identical(on$metab_mummichog_pinned_files$settings$format, "file")
    expect_identical(on$metab_mummichog_report_files$settings$format, "file")

    # Disabled branch unchanged: the same two symbols the report depends on,
    # as ordinary targets, and no pinned stage.
    off <- pipe_metabolomics("pqn")
    off <- setNames(off, get_target_names(off))

    expect_true(all(c("metab_mummichog_report_pathways",
                      "metab_mummichog_report_files") %in% names(off)))
    expect_false("metab_mummichog_pinned_files" %in% names(off))
    expect_false(identical(off$metab_mummichog_report_files$settings$format, "file"))
})


# -----------------------------------------------------------------------------
# Issue #306: the mummichog exports must not hang off HTML rendering.
#
# These assert the DAG, not the filenames: {targets}' rebuild behaviour follows
# from which targets exist, in which block, with which format and which edges.
# Checking that here costs nothing and needs no pipeline run.
# -----------------------------------------------------------------------------

# $command$deps is what targets builds the DAG from, but it is internal; falling
# back to the symbols in the command expression keeps these asserting something
# real rather than passing vacuously if that field ever moves.
mummi_target_deps <- function(tgt) {
    deps <- tgt$command$deps
    if (length(deps) > 0) return(deps)
    unlist(lapply(as.list(tgt$command$expr), all.vars))
}

test_that("a deleted mummichog export rebuilds only the export target", {
    on <- pipe_metabolomics("pqn", mummichog_enabled = TRUE)
    on <- setNames(on, get_target_names(on))

    # format = "file" is the whole self-healing mechanism: targets hashes the
    # written files, so deleting one makes THIS target outdated.
    expect_identical(on$metab_mummichog_exports$settings$format, "file")

    # ... and nothing else, because the edge runs sections -> exports and never
    # back. If the sections target depended on the exports, a deleted PNG would
    # re-run the GSEA permutations that produced it.
    sec_deps <- mummi_target_deps(on$metab_mummichog_sections)
    expect_true(length(sec_deps) > 0)
    expect_false("metab_mummichog_exports" %in% sec_deps)

    expect_true("metab_mummichog_sections" %in%
                    mummi_target_deps(on$metab_mummichog_exports))
})

test_that("the HTML report does not depend on the mummichog exports", {
    on <- pipe_metabolomics("pqn", mummichog_enabled = TRUE)
    on <- setNames(on, get_target_names(on))

    report_deps <- mummi_target_deps(on$metab_report)
    expect_true(length(report_deps) > 0)

    # The report consumes the SECTIONS, so it renders what the exports wrote
    # without being invalidated when one of those files is touched.
    expect_true("metab_mummichog_sections" %in% report_deps)
    expect_false("metab_mummichog_exports" %in% report_deps)

    # The Shiny payload is the only consumer: it embeds the all-contrast
    # workbook from these tracked paths. Any other consumer would drag the
    # export writing back into its own rebuild.
    consumers <- names(Filter(function(tgt)
        "metab_mummichog_exports" %in% mummi_target_deps(tgt), on))
    expect_equal(consumers, "metab_shiny_payload")
})

test_that("multiomics mode still builds the mummichog sections and exports", {
    # skip_outputs drops the whole outputs block -- report, Shiny payload, Excel
    # -- but the mummichog stage runs in core, and #306 is that its analytical
    # outputs used to be dropped with the report.
    multi <- get_target_names(
        pipe_metabolomics("pqn", skip_outputs = TRUE, mummichog_enabled = TRUE))

    expect_true("metab_mummichog_pinned_files" %in% multi)
    expect_true("metab_mummichog_sections"     %in% multi)
    expect_true("metab_mummichog_exports"      %in% multi)

    # The outputs block really is gone, so this is not passing vacuously.
    expect_false("metab_report"         %in% multi)
    expect_false("metab_shiny_payload"  %in% multi)

    # Every input the two targets need survives the truncation too.
    expect_true(all(c("metab_out_dir", "metab_pre", "metab_de_res",
                      "metab_mummichog_report_pathways",
                      "metab_mummichog_report_files") %in% multi))
})

test_that("the mummichog exports are not reachable through the report module", {
    on <- pipe_metabolomics("pqn", mummichog_enabled = TRUE)
    on <- setNames(on, get_target_names(on))

    # The exports target calls the export wrapper directly. If it went through
    # mod_metabolomics_report(), a missing `rmarkdown` would return early and
    # silently take the evidence and GSEA exports with it -- which is the second
    # half of #306.
    expr <- on$metab_mummichog_exports$command$expr
    if (is.list(expr) || is.expression(expr)) expr <- expr[[1]]
    expect_identical(expr[[1]], quote(mod_mummichog_exports))

    # And the report no longer takes the raw mummichog inputs, so it cannot
    # rebuild sections or write exports of its own.
    report_formals <- names(formals(mod_metabolomics_report))
    expect_true("mummichog_sections" %in% report_formals)
    expect_false("mummichog_files"    %in% report_formals)
    expect_false("mummichog_pathways" %in% report_formals)
})

test_that("a disabled mummichog config writes no exports", {
    off <- pipe_metabolomics("pqn")
    off <- setNames(off, get_target_names(off))

    # The report and the Shiny payload need stable symbols in both branches ...
    expect_true("metab_mummichog_sections" %in% names(off))
    expect_true("metab_mummichog_exports" %in% names(off))
    # ... but a disabled stage has nothing to write: the exports are a plain
    # NULL, not a file target, so no workbook on disk can reach the payload.
    exports <- off$metab_mummichog_exports
    expect_false(identical(exports$settings$format, "file"))
    expect_length(mummi_target_deps(exports), 0L)
})


# =============================================================================
# Tests: pipe_multiomics() — removed
# =============================================================================
# Multi-omics integration layer was split into a separate review branch.
# These tests will be restored when pipe_multiomics() is merged back.


# =============================================================================
# Tests: Target name uniqueness across pipes
# =============================================================================

test_that("target names are unique within each pipe", {
    pipes <- list(
        rna = pipe_rnaseq(),
        prot = pipe_proteomics(),
        metab = pipe_metabolomics()
    )

    for (pipe_name in names(pipes)) {
        target_names <- get_target_names(pipes[[pipe_name]])
        expect_equal(
            length(target_names), length(unique(target_names)),
            info = sprintf("Duplicate target names in pipe_%s", pipe_name)
        )
    }
})


# =============================================================================
# Tests: multi-omics bundle mode (MVP WP3)
# =============================================================================

test_that("bundle mode builds inputs, engines and report, from a file target over every bundle file", {
    result  <- pipe_multiomics_bundle_inputs()
    by_name <- setNames(result, get_target_names(result))
    engines <- c("multiomics_mofa", "multiomics_diablo", "multiomics_snf")
    expect_named(by_name, c("multiomics_bundle_files", "multiomics_bundles",
                            "multiomics_sample_links", "multiomics_contrasts",
                            "multiomics_mae", "multiomics_de_std",
                            "multiomics_out_dir", "multiomics_engine_cfg_mofa",
                            "multiomics_engine_cfg_diablo", "multiomics_engine_cfg_snf",
                            "multiomics_engine_sw_mofa", "multiomics_engine_sw_diablo",
                            "multiomics_engine_sw_snf",
                            engines, "multiomics_engine_status",
                            "multiomics_engine_records", "multiomics_report_template",
                            "multiomics_report"))
    expect_identical(by_name$multiomics_bundle_files$settings$format, "file")
    target_deps <- function(tgt) {
        deps <- tgt$command$deps
        if (length(deps) > 0) return(deps)
        unlist(lapply(as.list(tgt$command$expr), all.vars))
    }
    # The loader reruns whenever any tracked bundle file changes; the linker
    # reads the mapping file itself, so it depends on the file target directly
    # (an edited mapping can leave the loader's value unchanged).
    expect_true("multiomics_bundle_files" %in% target_deps(by_name$multiomics_bundles))
    expect_true("multiomics_bundle_files" %in% target_deps(by_name$multiomics_sample_links))
    # Nothing reads a report target, so none can rerun an engine.
    others <- by_name[!grepl("_(records|report)", names(by_name))]
    expect_false(any(c("multiomics_engine_records", "multiomics_report_template",
                       "multiomics_report") %in% unlist(lapply(others, target_deps))))
    # No single-omics target and no legacy integration target is read.
    all_deps <- unique(unlist(lapply(by_name, target_deps)))
    expect_false(any(grepl("^(rna|prot|metab)_", all_deps)))
    expect_false(any(c("multiomics_harmonization", "multiomics_integration") %in% all_deps))

    # Each engine reads its own config slice, never `config`, so editing one
    # engine's parameters cannot invalidate another; each is a file target
    # over what it wrote (status file and MOFA2 model included).
    slice <- c(multiomics_mofa = "multiomics_engine_cfg_mofa",
               multiomics_diablo = "multiomics_engine_cfg_diablo",
               multiomics_snf = "multiomics_engine_cfg_snf")
    sw <- sub("_cfg_", "_sw_", slice)
    names(sw) <- names(slice)
    for (e in engines) {
        d <- target_deps(by_name[[e]])
        expect_false("config" %in% d, info = e)
        expect_true(all(c(slice[[e]], sw[[e]]) %in% d), info = e)
        expect_false(any(c(setdiff(slice, slice[[e]]), setdiff(sw, sw[[e]])) %in% d), info = e)
        expect_identical(by_name[[e]]$settings$format, "file", info = e)
        # A failed engine errors (and is retried next run) without stopping
        # the others.
        expect_identical(by_name[[e]]$settings$error, "continue", info = e)
        expect_identical(by_name[[sw[[e]]]]$cue$mode, "always", info = e)
    }
    expect_identical(by_name$multiomics_engine_status$settings$error, "continue")
    expect_identical(by_name$multiomics_engine_status$settings$format, "file")
})

# Target names of the real _targets.R plan for a given config.
plan_names <- function(cfg_yaml) {
    repo <- normalizePath(if (dir.exists("R")) "." else "../..", mustWork = TRUE)
    withr::defer(targets::tar_option_reset())
    withr::with_dir(repo, withr::with_envvar(c(MULTIOMICS_CONFIG = cfg_yaml), {
        targets::tar_manifest(script = file.path(repo, "_targets.R"),
                              callr_function = NULL)$name
    }))
}

test_that("a bundle-only config plans the bundle inputs and nothing else", {
    skip_if_not_installed("withr")
    dir <- withr::local_tempdir()
    cfg <- list(project = list(dir = dir, name = "Integ", analysis_round = "R1"),
                paths = list(raw = "data", out = "outputs"), params = list(seed = 1),
                modes = list(multiomics = list(bundles = list(rnaseq = "/b/r",
                                                              proteomics = "/b/p"))))
    bundle_yaml <- file.path(dir, "bundle.yaml")
    yaml::write_yaml(cfg, bundle_yaml)
    nm <- plan_names(bundle_yaml)
    expect_true(all(get_target_names(pipe_multiomics_bundle_inputs()) %in% nm))
    expect_false(any(grepl("^(rna|prot|metab)_", nm)))
    expect_false(any(c("multiomics_harmonization", "multiomics_integration") %in% nm))

    # The two input routes are not mixed.
    cfg$modes$rna <- list(files = list())
    mixed_yaml <- file.path(dir, "mixed.yaml")
    yaml::write_yaml(cfg, mixed_yaml)
    expect_error(plan_names(mixed_yaml), "cannot be combined with single-omics modes")

    # Without `bundles`, the legacy route is planned as before.
    legacy <- cfg
    legacy$modes$multiomics <- list(integration = list(methods = "SNF"))
    legacy$modes$proteomics <- list(files = list())
    legacy_yaml <- file.path(dir, "legacy.yaml")
    yaml::write_yaml(legacy, legacy_yaml)
    nm_legacy <- plan_names(legacy_yaml)
    expect_true(all(c("multiomics_harmonization", "multiomics_integration", "rna_pre",
                      "prot_pre") %in% nm_legacy))
    # The legacy route keeps its single integration target; the per-engine
    # targets are bundle mode only (multiomics_out_dir and multiomics_report
    # are shared by name).
    expect_false(any(setdiff(get_target_names(pipe_multiomics_bundle_inputs()),
                             c("multiomics_out_dir", "multiomics_report")) %in% nm_legacy))
})

test_that("a changed bundle part or mapping file reruns the loader, which then refuses it", {
    skip_if_not_installed("withr")
    repo <- normalizePath(if (dir.exists("R")) "." else "../..", mustWork = TRUE)
    proj <- withr::local_tempdir()
    prov <- list(created_at_utc = "2026-01-31T09:30:00Z", git_commit = "abc",
                 git_dirty = FALSE, r_version = "4.5.1", renv_lock_sha256 = "x",
                 packages = list(base = "4.5.1"))
    org <- function(key) setNames(list(list(annotation = list(organism = "Homo sapiens"))), key)
    paths <- c(
        rnaseq = write_omics_bundle(list(pre = list(a = 1), de = list(b = 2),
                                         config = list(modes = org("rna"))),
                                    list(omics = "rnaseq", project = "D", analysis_round = "R"),
                                    file.path(proj, "r"), prov),
        proteomics = write_omics_bundle(list(pre = list(a = 3), de = list(b = 4),
                                             config = list(modes = org("proteomics"))),
                                        list(omics = "proteomics", project = "D",
                                             analysis_round = "R"),
                                        file.path(proj, "p"), prov))
    dir.create(file.path(proj, "data"))
    map <- file.path(proj, "data", "map.tsv")
    writeLines(c("omics\tsample_id\tcanonical_id", "rnaseq\tS1\tX1"), map)
    saveRDS(list(project = list(dir = proj), paths = list(raw = "data", out = "outputs"),
                 modes = list(multiomics = list(bundles = as.list(paths),
                                                samples = list(file = "map.tsv")))),
            file.path(proj, "cfg.rds"))
    src <- file.path(repo, c("R/core/00_paths.R", "R/core/02_validation.R",
                             "R/core/20_omics_bundle.R",
                             "R/domain/multiomics/00b_bundle_inputs.R",
                             "R/pipeline/multiomics/00_pipe_multiomics.R"))
    writeLines(c(
        "library(targets)",
        sprintf("source(%s)", vapply(src, deparse, character(1))),
        "tgts <- pipe_multiomics_bundle_inputs()",
        "names(tgts) <- vapply(tgts, function(t) t$settings$name, character(1))",
        "list(tar_target(config, readRDS('cfg.rds')),",
        "     tgts$multiomics_bundle_files, tgts$multiomics_bundles)"
    ), file.path(proj, "_targets.R"))

    withr::with_dir(proj, {
        targets::tar_make(callr_function = NULL, reporter = "silent")
        expect_length(targets::tar_outdated(callr_function = NULL), 0L)

        writeLines(c("omics\tsample_id\tcanonical_id", "rnaseq\tS1\tX2"), map)
        expect_true(all(c("multiomics_bundle_files", "multiomics_bundles")
                        %in% targets::tar_outdated(callr_function = NULL)))
        targets::tar_make(callr_function = NULL, reporter = "silent")

        part <- file.path(paths[["proteomics"]], "parts", "de.rds")
        Sys.chmod(part, "644")
        saveRDS(list(b = 99), part)
        expect_true(all(c("multiomics_bundle_files", "multiomics_bundles")
                        %in% targets::tar_outdated(callr_function = NULL)))
        expect_error(targets::tar_make(callr_function = NULL, reporter = "silent"),
                     "checksum")
    })
})
