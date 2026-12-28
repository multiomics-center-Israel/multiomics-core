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

test_that("the report renders for 2, 3 and 4 layers with incomplete overlap", {
    need_engines()
    for (n in 2:4) {
        x <- report_inputs(n)
        txt <- report_text(x, run_engines(x))
        for (h in c("Executive Summary", "Analysis Parameters", "Integration Engine Status",
                    "Data Harmonization", "Integration Feature Selection", "Output Files",
                    "Methods", "Session Info")) expect_true(grepl(h, txt, fixed = TRUE), info = h)
        expect_true(grepl("MOFA2: completed; DIABLO: completed; SNF: completed", txt, fixed = TRUE))
        expect_true(grepl("Ctl (5), Trt_x (5)", txt, fixed = TRUE))
        expect_identical(grepl("Lipidomics", txt), n == 4)
        expect_false(grepl("alert-warning'>|alert-warning\">", txt))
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
    expect_false(grepl("was fitted as a non-sparse", txt, fixed = TRUE))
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
