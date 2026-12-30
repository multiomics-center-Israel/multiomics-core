# The bundle-mode integration report as rendered, on synthetic runs with two to
# four layers, incomplete overlap, skipped and failed engines and stale files.
# The runs come from helper-multiomics-bundles.R. All data are synthetic.

skip_if_not_installed("MultiAssayExperiment")
skip_if_not_installed("withr")

# The report's text. Rendered to HTML when pandoc is there, otherwise knitted to
# Markdown, which runs the same chunks.
report_text <- function(x, run, env = parent.frame()) {
    for (p in c("rmarkdown", "DT", "htmltools")) skip_if_not_installed(p)
    facts <- facts_of(x, run)
    if (rmarkdown::pandoc_available()) {
        out <- withr::with_dir(root_dir, suppressMessages(render_multiomics_report(
            run, x$cfg, template = .BUNDLE_REPORT_TEMPLATE, params = list(facts = facts))))
        expect_true(file.exists(out))
    } else {
        out <- withr::local_tempfile(.local_envir = env)
        e <- new.env(parent = globalenv())
        e$params <- list(facts = facts)
        # The figures the report draws go to a folder beside the output.
        withr::with_dir(withr::local_tempdir(.local_envir = env), knitr::knit(
            file.path(root_dir, "R", "domain", "multiomics", .BUNDLE_REPORT_TEMPLATE),
            out, envir = e, quiet = TRUE))
    }
    # pandoc wraps lines, so white space is collapsed before text is searched.
    txt <- gsub("\\s+", " ", paste(readLines(out, warn = FALSE, encoding = "UTF-8"), collapse = " "))
    # Embedded files are long random text, in which a short word can turn up.
    gsub("base64,[A-Za-z0-9+/=]+", "base64,", txt)
}

# Relative targets of the report's links to result files. The table's data are
# JSON inside the page, so quotes and slashes are escaped there.
linked_files <- function(txt) {
    txt <- gsub("\\\\", "", gsub("\\\\u003c", "<", gsub("\\\\u003e", ">", txt)))
    m <- regmatches(txt, gregexpr('<a href="integration/[^"]+"', txt))[[1]]
    sub('"$', "", sub('<a href="', "", m, fixed = TRUE))
}

test_that("the report renders for 2, 3 and 4 layers with incomplete overlap", {
    need_engines()
    for (n in 2:4) {
        x <- report_inputs(n)
        run <- run_engines(x)
        txt <- report_text(x, run)
        for (h in c("Executive Summary", "Analysis Parameters", "Integration Engine Status",
                    "Data Harmonization", "Integration Feature Selection", "Integration Results",
                    "Variance explained", "Factor plots", "Table of top weights", "Sample scores",
                    "Feature heatmap", "Circos plot", "Fused network", "Silhouette",
                    "Cross-Method Summary", "Output Files",
                    "Methods", "Session Info")) expect_true(grepl(h, txt, fixed = TRUE), info = h)
        expect_true(grepl("MOFA2: completed; DIABLO: completed; SNF: completed", txt, fixed = TRUE))
        expect_true(grepl("Ctl (5), Trt_x (5)", txt, fixed = TRUE))
        expect_identical(grepl("Lipidomics", txt), n == 4)
        expect_false(grepl("alert-warning'>|alert-warning\">", txt))
        # Every plot the engines wrote is embedded once, and with lipidomics the
        # report draws one interactive lipid class plot for MOFA2 and one for DIABLO.
        pngs <- list.files(file.path(run, "integration"), "\\.png$", recursive = TRUE)
        expect_identical(lengths(regmatches(txt, gregexpr("src=\"data:image/png;base64", txt))),
                         length(pngs))
        expect_identical(lengths(regmatches(txt, gregexpr("class=\"plotly html-widget", txt))),
                         if (n == 4) 2L else 0L)
        for (t in c("MOFA2 variance explained (percent)", "MOFA2 factor values", "MOFA2 top weights",
                    "DIABLO sample scores", "DIABLO top loadings", "SNF clusters")) {
            expect_true(grepl(t, txt, fixed = TRUE), info = t)
        }
        expect_true(grepl("computes no consensus", txt, fixed = TRUE))
        # Both cross-method tables are the downloadable kind.
        for (t in c("Method_comparison", "Samples_per_condition_and_SNF_cluster")) {
            expect_identical(lengths(regmatches(txt, gregexpr(sprintf('"filename":"%s"', t), txt))), 2L, info = t)
        }
        # Every result file is linked, and every link leads to a file.
        links <- linked_files(txt)
        expect_setequal(links, file.path("integration", list.files(file.path(run, "integration"),
                                                                   recursive = TRUE)))
        expect_true(grepl("Data-driven integration", txt, fixed = TRUE))
        expect_false(grepl("Computational analysis: Not recorded", txt, fixed = TRUE))
        expect_true(grepl("may use different subsets of the samples and features", txt, fixed = TRUE))
        expect_true(grepl("in-sample latent scores", txt, fixed = TRUE))
        expect_true(grepl("does not establish predictive performance", txt, fixed = TRUE))
        expect_false(grepl("fitted values", txt, fixed = TRUE))
        expect_true(grepl("do not explicitly model pairing", txt, fixed = TRUE))
        expect_true(grepl("B_vs_A", txt, fixed = TRUE))
        expect_false(grepl("bvsa", txt, fixed = TRUE))
        # Self-contained: nothing is loaded from the web or from a file beside it.
        expect_false(grepl('<(script|img)[^>]* src="(?!data:)', txt, perl = TRUE))
        # Nothing of the design mock-up or of the report's inner state leaks.
        expect_false(grepl("illustrative|mock-up|DEMO_|fictional|## Error|object '", txt,
                           ignore.case = TRUE))
    }
})

test_that("the lipid class sections are there only for a completed engine that used lipidomics", {
    need_engines()
    sections <- function(txt) lengths(regmatches(txt, gregexpr("How to read it", txt, fixed = TRUE)))
    downloads <- function(txt, t) lengths(regmatches(txt, gregexpr(sprintf('"filename":"%s"', t), txt)))
    mofa <- c("MOFA2_lipid_class_summary", "MOFA2_lipid_class_annotation_coverage",
              "MOFA2_lipid_features_and_classes")
    diablo <- c("DIABLO_lipid_class_summary_of_top_features",
                "DIABLO_lipid_class_annotation_coverage_of_top_features",
                "DIABLO_top_lipid_features_and_classes")

    x <- report_inputs(4)
    run <- run_engines(x)
    txt <- report_text(x, run)
    expect_identical(sections(txt), 2L)
    # CSV and Excel for each table.
    for (t in c(mofa, diablo)) expect_identical(downloads(txt, t), 2L, info = t)
    expect_true(grepl("Based on the exported top-ranked features only", txt, fixed = TRUE))
    expect_true(grepl("In this run that is every lipid in the model", txt, fixed = TRUE))
    for (t in c("These are descriptive distributions", "opposing patterns", "sign of a whole factor is arbitrary",
                "using the condition labels", "does not establish statistical significance",
                "together with the factor values", "not of all lipids in the model")) {
        expect_true(grepl(t, txt, fixed = TRUE), info = t)
    }
    expect_true(grepl("No statistical test was done", txt, fixed = TRUE))
    # Whole word, and an error as knitr writes it: plotly's own code holds both strings.
    expect_false(grepl("\\bLSEA\\b|(## |>)Error in", txt, perl = TRUE))
    # A weight is a contribution in the model, not a measured correlation.
    expect_true(grepl("lipids contribute more to the factor in the fitted model", txt, fixed = TRUE))
    expect_false(grepl("lipids of this class follow the factor", txt, fixed = TRUE))
    # The stand-in's three factors are all in the figure.
    expect_true(grepl("shown in the Top Weights figure (Weights tab): on each factor, the 20", txt, fixed = TRUE))
    expect_false(grepl("The figure shows only", txt, fixed = TRUE))
    # The note on names is there for each engine whose file has another name
    # (the MOFA2 stand-in writes no names).
    notes <- function(txt) lengths(regmatches(txt, gregexpr("The engine wrote another name", txt, fixed = TRUE)))
    expect_identical(notes(txt), 1L)

    # A model with more lipids than DIABLO exported: not the whole model.
    status <- file.path(run, "integration", "engine_status.csv")
    kept <- readLines(status)
    writeLines(sub("lipidomics:\\d+ selected,", "lipidomics:60 selected,", kept), status)
    expect_true(grepl("60 lipids in the model. This is not a summary of the whole model",
                      report_text(x, run), fixed = TRUE))
    writeLines(kept, status)

    # The engine's file names a lipid after another layer's feature.
    path <- file.path(run, "integration", "diablo", "diablo_top_features_lipidomics.csv")
    kept <- readLines(path)
    utils::write.csv(transform(utils::read.csv(path), original_name = "WRONGNAME"), path, row.names = FALSE)
    txt <- report_text(x, run)
    expect_false(grepl("WRONGNAME", txt, fixed = TRUE))
    expect_identical(notes(txt), 2L)
    writeLines(kept, path)

    # A weight file that is not this run's gives the reason instead of numbers.
    path <- file.path(run, "integration", "mofa", "mofa_weights_lipidomics.csv")
    utils::write.csv(utils::read.csv(path)[-1, ], path, row.names = FALSE)
    txt <- report_text(x, run)
    expect_true(grepl("summary is not shown: mofa_weights_lipidomics.csv does not hold", txt, fixed = TRUE))
    expect_identical(sections(txt), 1L)
    expect_identical(downloads(txt, mofa[1]), 0L)

    # Without lipidomics, also when files of an older run with lipidomics are there.
    x3 <- report_inputs(3)
    run3 <- run_engines(x3)
    add_stale_files(run3)
    txt <- report_text(x3, run3)
    expect_false(grepl("Lipid Class Summary|Lipid classes|Lipid class", txt))

    # A failed DIABLO: its section goes, MOFA2's stays.
    stub_fn("run_diablo_integration", function(...) stop("no fit"), environment())
    txt <- report_text(x, run_engines(x))
    expect_identical(sections(txt), 1L)
    expect_identical(downloads(txt, mofa[1]), 2L)
    expect_identical(downloads(txt, diablo[1]), 0L)
})

test_that("skipped and failed engines show their reason, and stale files show nothing", {
    need_engines()
    x <- report_inputs(2, integration = list(methods = c("MOFA2", "DIABLO")))
    stub_fn("run_diablo_integration", function(...) stop("block fit exploded"), environment())
    run <- run_engines(x)
    # Results of an earlier run, left where this run's would be.
    for (f in c("diablo/diablo_sample_plot.png", "snf/snf_clusters.csv")) {
        writeLines("stale", file.path(run, "integration", f))
    }
    txt <- report_text(x, run)
    expect_true(grepl("MOFA2: completed; DIABLO: failed; SNF: skipped", txt, fixed = TRUE))
    expect_true(grepl("block fit exploded", txt, fixed = TRUE))
    expect_true(grepl("not requested in integration$methods", txt, fixed = TRUE))
    expect_true(grepl("DIABLO has\\s+no usable result", txt))
    expect_true(grepl("The DIABLO folder holds 1 other file(s)", txt, fixed = TRUE))
    expect_false(grepl("diablo_sample_plot|snf_clusters", txt))
    expect_false(any(grepl("(diablo|snf)/(?!engine_status)", linked_files(txt), perl = TRUE)))
    expect_false(grepl("was fitted as a non-sparse", txt, fixed = TRUE))
    # Their result tabs hold the reason only; the completed engine's are full.
    expect_true(grepl("DIABLO has no result in this run: failed. Reason: block fit exploded", txt, fixed = TRUE))
    expect_true(grepl("SNF has no result in this run: skipped", txt, fixed = TRUE))
    expect_true(grepl("MOFA2 factor values", txt, fixed = TRUE))
    expect_false(grepl("Circos plot<|Reading loadings|Silhouette<|SNF clusters|per condition and SNF cluster", txt))
})

test_that("older files of other factors and layers are neither embedded nor linked", {
    need_engines()
    x <- report_inputs(2)
    run <- run_engines(x, n_factors = 2)
    n_images <- function(txt) lengths(regmatches(txt, gregexpr("src=\"data:image/png;base64", txt)))
    clean <- report_text(x, run)
    add_stale_files(run)
    txt <- report_text(x, run)
    expect_identical(linked_files(txt), linked_files(clean))
    expect_identical(n_images(txt), n_images(clean))
    expect_false(grepl("OLD1|OLDFEATURE|output file\\(s\\) are missing", txt))
    expect_true(grepl("Not from this run (layer not used)", txt, fixed = TRUE))
})

test_that("widths that cannot be matched to samples are left out, and the report says why", {
    need_engines()
    x <- report_inputs(2)
    run <- run_engines(x)
    path <- file.path(run, "integration", "snf", "snf_clusters.csv")
    cl <- utils::read.csv(path)
    expect_false(grepl("Silhouette widths per sample are not shown", report_text(x, run), fixed = TRUE))
    # Two samples of one cluster swapped: the cluster columns still agree.
    i <- which(cl$cluster == cl$cluster[duplicated(cl$cluster)][1])[1:2]
    cl$sample_id[i] <- cl$sample_id[rev(i)]
    utils::write.csv(cl, path, row.names = FALSE)
    expect_true(grepl("not shown: the cluster table and the fused network do not list the same samples",
                      report_text(x, run), fixed = TRUE))
})

test_that("missing files are named but not linked, and not applicable raises no warning", {
    need_engines()
    x <- report_inputs(2)
    run <- run_engines(x, n_factors = 2)
    txt <- report_text(x, run)
    expect_true(grepl("Not applicable (only two factors)", txt, fixed = TRUE))
    expect_false(grepl("This plot is missing", txt, fixed = TRUE))
    expect_false(grepl("output file(s) are missing", txt, fixed = TRUE))
    file.remove(file.path(run, "integration", "snf", "snf_clusters.csv"))
    writeLines("x", file.path(run, "integration", "snf", "old.csv"))
    # An empty file is unreadable, and stops neither the table nor the report.
    file.create(file.path(run, "integration", "mofa", "mofa_top_features.csv"))
    file.remove(file.path(run, "integration", "diablo", "diablo_circos.png"))
    txt <- report_text(x, run)
    expect_true(grepl("SNF clusters: the result file is missing or cannot be read", txt, fixed = TRUE))
    expect_true(grepl("MOFA2 top weights: the result file is missing or cannot be read", txt, fixed = TRUE))
    expect_true(grepl("This plot is missing \\(<code>diablo_circos.png", txt))
    expect_true(grepl("2 expected output file(s) are missing", txt, fixed = TRUE))
    expect_true(grepl("snf_clusters.csv", txt, fixed = TRUE))
    expect_false(any(grepl("snf_clusters|old.csv|factors_1_3", linked_files(txt))))
})

test_that("a run with no engine result and no status file still renders", {
    x <- report_inputs(2)
    txt <- report_text(x, withr::local_tempdir())
    expect_true(grepl("No engine recorded feature counts", txt, fixed = TRUE))
    expect_true(grepl("have\\s+no usable result", txt))
})

test_that("the legacy report still renders its own template without parameters", {
    seen <- NULL
    skip_if_not_installed("rmarkdown")
    testthat::local_mocked_bindings(render = function(input, params, ...) {
        seen <<- list(lines = readLines(input), params = params)
    }, .package = "rmarkdown")
    run <- withr::local_tempdir()
    withr::with_dir(root_dir, suppressWarnings(suppressMessages(
        render_multiomics_report(run, list(project = list(name = "L"))))))
    expect_identical(seen$lines, readLines(file.path(
        root_dir, "R", "domain", "multiomics", "report_template_multiomics.Rmd")))
    expect_null(seen$params)
})
