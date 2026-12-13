# tests/testthat/test-proteomics-domain-opt-in.R
#
# Protein domain analysis is online-only, so it is opt-in:
# mod_proteomics_domain_analysis() runs run_domain_analysis() only for an
# explicit `enabled: true`, and always clears the output directory the report
# reads, so an earlier run's domains are never shown as current.

.domain_cfg <- function(domain_analysis) {
    list(modes = list(proteomics = list(domain_analysis = domain_analysis)))
}

# Sourced functions live in one environment, not a package, so the domain layer
# is stubbed by assignment and restored afterwards.
.stub_run_domain_analysis <- function(fn, env = parent.frame()) {
    target <- environment(mod_proteomics_domain_analysis)
    real <- get("run_domain_analysis", envir = target)
    assign("run_domain_analysis", fn, envir = target)
    withr::defer(assign("run_domain_analysis", real, envir = target), envir = env)
}

test_that("domain analysis does not run unless enabled is true", {
    .stub_run_domain_analysis(function(...) stop("run_domain_analysis reached"))
    out_dir <- withr::local_tempdir()

    for (da in list(NULL, list(), list(enabled = FALSE), list(enabled = "true"))) {
        expect_message(
            res <- mod_proteomics_domain_analysis(list(), .domain_cfg(da), out_dir),
            "not enabled"
        )
        expect_null(res)
    }
})

test_that("enabled: true runs the domain layer and returns its result", {
    .stub_run_domain_analysis(function(de_res, config, out_dir) list(ran = TRUE))
    out_dir <- withr::local_tempdir()

    res <- mod_proteomics_domain_analysis(list(), .domain_cfg(list(enabled = TRUE)),
                                          out_dir)
    expect_identical(res, list(ran = TRUE))
})

test_that("an earlier run's domain output is removed whether or not the step runs", {
    .stub_run_domain_analysis(function(...) stop("no annotation available"))

    for (da in list(NULL, list(enabled = TRUE))) {
        out_dir <- withr::local_tempdir()
        stale <- file.path(out_dir, "domain_analysis")
        dir.create(file.path(stale, "plots"), recursive = TRUE)
        file.create(file.path(stale, "domain_enrichment.csv"))

        res <- suppressMessages(
            mod_proteomics_domain_analysis(list(), .domain_cfg(da), out_dir))
        expect_null(res)
        expect_false(dir.exists(stale))
    }
})

test_that("the UniProt InterPro fallback is gone", {
    expect_false(exists("fetch_interpro_from_uniprot", mode = "function"))
})
