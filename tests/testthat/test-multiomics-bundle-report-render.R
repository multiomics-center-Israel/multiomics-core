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
        knitr::knit(file.path(root_dir, "R", "domain", "multiomics", .BUNDLE_REPORT_TEMPLATE),
                    out, envir = e, quiet = TRUE)
    }
    # pandoc wraps lines, so white space is collapsed before text is searched.
    gsub("\\s+", " ", paste(readLines(out, warn = FALSE, encoding = "UTF-8"), collapse = " "))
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
                    "Data Harmonization", "Integration Feature Selection", "Output Files",
                    "Methods", "Session Info")) expect_true(grepl(h, txt, fixed = TRUE), info = h)
        expect_true(grepl("MOFA2: completed; DIABLO: completed; SNF: completed", txt, fixed = TRUE))
        expect_true(grepl("Ctl (5), Trt_x (5)", txt, fixed = TRUE))
        expect_identical(grepl("Lipidomics", txt), n == 4)
        expect_false(grepl("alert-warning'>|alert-warning\">", txt))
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
})

test_that("missing files are named but not linked, and not applicable raises no warning", {
    need_engines()
    x <- report_inputs(2)
    run <- run_engines(x, n_factors = 2)
    txt <- report_text(x, run)
    expect_true(grepl("Not applicable (only two factors)", txt, fixed = TRUE))
    expect_false(grepl("output file(s) are missing", txt, fixed = TRUE))
    file.remove(file.path(run, "integration", "snf", "snf_clusters.csv"))
    writeLines("x", file.path(run, "integration", "snf", "old.csv"))
    txt <- report_text(x, run)
    expect_true(grepl("1 expected output file(s) are missing", txt, fixed = TRUE))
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
