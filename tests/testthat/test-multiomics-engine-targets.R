# tests/testthat/test-multiomics-engine-targets.R
#
# MVP WP4a: per-engine targets in bundle mode. Two kinds of test, kept apart:
#  - orchestration (most of this file): sample alignment on canonical IDs,
#    MOFA2 view safeguards, applicability checks, config slices, status
#    records -- with the engines replaced by stubs;
#  - real engines (the "real ..." tests): DIABLO and SNF run for real on
#    synthetic complete data and must succeed; MOFA2 training is opt-in.
# All data below is synthetic.

skip_if_not_installed("MultiAssayExperiment")
skip_if_not_installed("withr")

# Two assays: transcriptomics measures S1-S6 under their canonical IDs,
# proteomics measures S3-S8 under its own IDs (P_S3..P_S8).
engine_mae <- function(na_at = NULL) {
    x1 <- withr::with_seed(1, matrix(stats::rnorm(5 * 6), 5, 6,
                                     dimnames = list(sprintf("g%d", 1:5), sprintf("S%d", 1:6))))
    x2 <- withr::with_seed(2, matrix(stats::rnorm(4 * 6), 4, 6,
                                     dimnames = list(sprintf("p%d", 1:4), sprintf("P_S%d", 3:8))))
    if (!is.null(na_at)) x2[na_at[1], na_at[2]] <- NA
    cd <- S4Vectors::DataFrame(condition = rep(c("A", "B"), 4),
                               row.names = sprintf("S%d", 1:8))
    sm <- S4Vectors::DataFrame(
        assay = factor(rep(c("transcriptomics", "proteomics"), each = 6),
                       levels = c("transcriptomics", "proteomics")),
        primary = c(sprintf("S%d", 1:6), sprintf("S%d", 3:8)),
        colname = c(sprintf("S%d", 1:6), sprintf("P_S%d", 3:8)))
    MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(list(
            transcriptomics = SummarizedExperiment::SummarizedExperiment(list(expr = x1)),
            proteomics = SummarizedExperiment::SummarizedExperiment(list(expr = x2)))),
        colData = cd, sampleMap = sm)
}

expr_of <- function(mae, a) SummarizedExperiment::assay(mae[[a]], "expr")

# Replace a function the module looks up by name, restoring it afterwards.
stub <- function(name, fn, env = parent.frame()) {
    old <- get(name, envir = globalenv())
    assign(name, fn, envir = globalenv())
    withr::defer(assign(name, old, envir = globalenv()), envir = env)
}

# min_var_percentile = 0 keeps every feature, so the tests see their whole
# fixture unless they set the selection themselves.
engine_cfg <- function(engine, methods = NULL, ...,
                       feature_selection = list(min_var_percentile = 0)) {
    cfg <- list(params = list(seed = 7),
                modes = list(multiomics = list(bundles = list(rnaseq = "/r", proteomics = "/p"),
                                               feature_selection = feature_selection,
                                               integration = c(list(methods = methods), list(...)))))
    multiomics_engine_config(cfg, engine)
}

status_in <- function(out, engine) {
    utils::read.csv(file.path(out, engine, "engine_status.csv"), stringsAsFactors = FALSE)
}

status_of <- function(files) {
    utils::read.csv(files[basename(files) == "engine_status.csv"], stringsAsFactors = FALSE)
}

all_available <- function(pkg) TRUE
available <- list(problem = NULL, version = "0.0")   # engine_software() when all is installed


# --- sample alignment ----------------------------------------------------------------

test_that("the union keeps every canonical sample and leaves unmeasured ones NA", {
    mae <- engine_mae()
    u <- align_mae_samples(mae, "union")
    ids <- sprintf("S%d", 1:8)
    expect_identical(colnames(expr_of(u, "transcriptomics")), ids)
    expect_identical(colnames(expr_of(u, "proteomics")), ids)
    # Placed through the sampleMap: P_S3 is S3, not position 3.
    expect_identical(expr_of(u, "proteomics")[, "S3"], expr_of(mae, "proteomics")[, "P_S3"])
    expect_true(all(is.na(expr_of(u, "proteomics")[, c("S1", "S2")])))
    expect_true(all(is.na(expr_of(u, "transcriptomics")[, c("S7", "S8")])))
    expect_false(any(expr_of(u, "proteomics") == 0, na.rm = TRUE))
    al <- S4Vectors::metadata(u)$alignment
    expect_identical(c(al$n_union, al$n_used, al$n_excluded), c(8L, 8L, 0L))
    expect_identical(rownames(MultiAssayExperiment::colData(u)), ids)
})

test_that("complete cases are the samples every omics measured, counted", {
    cc <- align_mae_samples(engine_mae(), "complete")
    ids <- sprintf("S%d", 3:6)
    expect_identical(colnames(expr_of(cc, "proteomics")), ids)
    expect_identical(colnames(expr_of(cc, "transcriptomics")), ids)
    expect_identical(rownames(MultiAssayExperiment::colData(cc)), ids)
    al <- S4Vectors::metadata(cc)$alignment
    expect_identical(c(al$n_union, al$n_used, al$n_excluded), c(8L, 4L, 4L))
    expect_false(anyNA(expr_of(cc, "proteomics")))
})


# --- MOFA2 views ---------------------------------------------------------------------

test_that("MOFA centring keeps NA in bundle mode and is unchanged for legacy", {
    m <- matrix(c(1, 2, NA, 4, 5, 6, 7, NA), 2, 4)
    kept <- .mofa_center_view(m, keep_missing = TRUE)
    expect_identical(is.na(kept), is.na(m))
    expect_equal(kept[1, ], m[1, ] - mean(m[1, ], na.rm = TRUE))

    legacy <- t(scale(t(m), center = TRUE, scale = FALSE))
    legacy[is.na(legacy)] <- 0
    expect_identical(.mofa_center_view(m), legacy)
})

test_that("MOFA views drop unusable features and views, never filling values", {
    u <- align_mae_samples(engine_mae(), "union")
    x <- expr_of(u, "proteomics")
    x["p1", ] <- 5                                  # zero variance
    x["p2", !colnames(x) %in% c("S3", "S4")] <- NA  # two observed values
    u[["proteomics"]] <- SummarizedExperiment::SummarizedExperiment(list(expr = x))
    p <- prepare_mofa_views(u)
    expect_identical(p$problems, character(0))
    expect_identical(rownames(expr_of(p$mae, "proteomics")), c("p3", "p4"))
    expect_identical(p$views$n_features_usable, c(5L, 2L))
    expect_identical(p$views$n_samples_missing, c(2L, 2L))
    expect_true(all(is.na(expr_of(p$mae, "proteomics")[, c("S1", "S2")])))

    # No usable feature left in one view: fewer than two views, MOFA2 skipped.
    x[] <- 5
    u[["proteomics"]] <- SummarizedExperiment::SummarizedExperiment(list(expr = x))
    p2 <- prepare_mofa_views(u)
    expect_match(p2$problems, "fewer than 2 usable views")
    expect_identical(p2$views$used, c(TRUE, FALSE))
})


# Union-aligned MAE whose views observe the given canonical samples.
views_mae <- function(sets) {
    ids <- sort(unique(unlist(sets)))
    se <- lapply(seq_along(sets), function(i) {
        x <- withr::with_seed(i, matrix(stats::rnorm(4 * length(sets[[i]])), 4,
                                        dimnames = list(paste0("v", i, "f", 1:4), sets[[i]])))
        SummarizedExperiment::SummarizedExperiment(list(expr = x))
    })
    names(se) <- names(sets)
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(se),
        colData = S4Vectors::DataFrame(condition = rep("A", length(ids)), row.names = ids))
    align_mae_samples(mae, "union")
}

test_that("MOFA2 views must be connected through shared observed samples", {
    s <- function(i) sprintf("S%02d", i)
    # No shared sample: two islands.
    p <- prepare_mofa_views(views_mae(list(A = s(1:5), B = s(6:10))))
    expect_match(p$problems, "not connected through shared samples.*A \\| B")
    # Two shared samples are not enough to link them (minimum 3).
    p <- prepare_mofa_views(views_mae(list(A = s(1:5), B = s(4:9))))
    expect_match(p$problems, "not connected")
    # Three shared samples link them.
    expect_identical(prepare_mofa_views(views_mae(list(A = s(1:5), B = s(3:9))))$problems,
                     character(0))
    # Linked through a third view (A-B, B-C) is connected; an isolated view is not.
    expect_identical(prepare_mofa_views(views_mae(list(A = s(1:5), B = s(3:9),
                                                       C = s(7:12))))$problems,
                     character(0))
    p <- prepare_mofa_views(views_mae(list(A = s(1:5), B = s(3:9), C = s(20:25))))
    expect_match(p$problems, "A\\+B \\| C")
})


# --- applicability ------------------------------------------------------------------

test_that("DIABLO and SNF refuse missing values and DIABLO needs an outcome", {
    ok <- align_mae_samples(engine_mae(), "complete")
    expect_identical(engine_input_problems("SNF", ok), character(0))
    expect_identical(engine_input_problems("DIABLO", ok), character(0))

    na <- align_mae_samples(engine_mae(na_at = c(2, 3)), "complete")   # P_S5 = S5
    for (e in c("SNF", "DIABLO")) {
        expect_match(engine_input_problems(e, na), "proteomics: 1\\).*nothing is imputed")
    }
    expect_match(engine_input_problems("DIABLO", ok, "group"), "'group' is not in")
    one <- ok
    MultiAssayExperiment::colData(one)$condition <- "A"
    expect_match(engine_input_problems("DIABLO", one), "fewer than 2 classes")
})

test_that("SNF needs fewer clusters than complete-case samples", {
    cc <- align_mae_samples(engine_mae(), "complete")              # 4 complete cases
    expect_identical(engine_input_problems("SNF", cc, n_clusters = 3), character(0))
    expect_match(engine_input_problems("SNF", cc, n_clusters = 4),
                 "SNF n_clusters = 4 needs more than 4 samples measured in every omics \\(have 4\\)")
    # DIABLO does not use it.
    expect_identical(engine_input_problems("DIABLO", cc, n_clusters = 10), character(0))

    # In the engine: a clear skip, before spectral clustering or silhouette run.
    out <- withr::local_tempdir()
    stub("run_snf_integration", function(...) stop("SNF must not run"))
    f <- suppressMessages(mod_multiomics_engine("SNF", engine_mae(),
                                                engine_cfg("SNF", snf = list(n_clusters = 4)),
                                                out, available))
    st <- status_of(f)
    expect_identical(st$status, "skipped")
    expect_match(st$reason, "n_clusters = 4 needs more than 4 samples")
})

test_that("a missing package is a dependency problem", {
    expect_null(engine_dependency_problem("SNF", all_available))
    expect_match(engine_dependency_problem("SNF", function(p) p != "SNFtool"),
                 "'SNFtool' is not installed")
    expect_match(engine_dependency_problem("MOFA2", function(p) p != "MOFA2"),
                 "'MOFA2' is not installed")
})

# The Python side of MOFA2, with the interpreter lookup and the start of Python
# replaced: these tests never start Python.
mofa_py <- function(configured = TRUE, exists = TRUE, mofapy2 = "0.7.5",
                    env = parent.frame()) {
    stub(".mofa_configured_python", function() {
        if (configured) list(variable = "RETICULATE_PYTHON", exists = exists) else NULL
    }, env = env)
    stub(".mofa_python_info", function() list(python = "3.12.16", mofapy2 = mofapy2), env = env)
}

test_that("bundle MOFA2 needs an explicitly configured Python with mofapy2 >= 0.7.5", {
    mofa_py(configured = FALSE)
    stub(".mofa_python_info", function() stop("Python must not be started"))
    expect_match(mofa_backend(all_available)$problem, "no Python configured for MOFA2")
    # basilisk being installed changes nothing: it is never a backend here.
    expect_match(engine_dependency_problem("MOFA2", all_available), "no Python configured")

    mofa_py(exists = FALSE)
    expect_match(mofa_backend(all_available)$problem, "points to a path that does not exist")

    mofa_py(mofapy2 = NA_character_)
    expect_match(mofa_backend(all_available)$problem, "mofapy2 is not installed")
    mofa_py(mofapy2 = "0.7.3")
    expect_match(mofa_backend(all_available)$problem,
                 "mofapy2 0.7.3 found; >= 0.7.5 required .*HDF5")
    mofa_py(mofapy2 = "0.7.5")
    expect_null(mofa_backend(all_available)$problem)
    mofa_py(mofapy2 = "0.8.0")
    b <- mofa_backend(all_available)
    expect_null(b$problem)
    expect_identical(b$description, "Python 3.12.16, mofapy2 0.8.0 via reticulate")

    # Versions are part of MOFA2's fingerprint; no interpreter path is recorded.
    sw <- engine_software("MOFA2", pkg_available = all_available)
    expect_match(sw$version, "; Python 3.12.16, mofapy2 0.8.0 via reticulate$")
    expect_false(grepl("/|\\\\", sub("^[^;]*; ", "", sw$version)))
    expect_match(engine_dependency_problem("MOFA2", function(p) p != "reticulate"),
                 "'reticulate' is not installed")
})

test_that("Python is never started when MOFA2 is not requested", {
    stub(".mofa_configured_python", function() stop("must not look for Python"))
    stub(".mofa_python_info", function() stop("Python must not be started"))
    sw <- engine_software("MOFA2", requested = FALSE, pkg_available = all_available)
    expect_null(sw$problem)
    out <- withr::local_tempdir()
    f <- mod_multiomics_engine("MOFA2", engine_mae(), engine_cfg("MOFA2", methods = "SNF"),
                               out, sw)
    expect_identical(status_of(f)$status, "skipped")
})

test_that("bundle MOFA2 training never falls back to basilisk; legacy still does", {
    skip_if_not_installed("MOFA2")
    calls <- character(0)
    testthat::local_mocked_bindings(
        run_mofa = function(object, outfile, use_basilisk, ...) {
            calls <<- c(calls, if (use_basilisk) "basilisk" else "reticulate")
            stop("reticulate training failed")
        }, .package = "MOFA2")
    expect_null(suppressMessages(.mofa_train("obj", tempfile(), allow_basilisk = FALSE)))
    expect_identical(calls, "reticulate")
    calls <- character(0)
    expect_null(suppressMessages(.mofa_train("obj", tempfile(), allow_basilisk = TRUE)))
    expect_identical(calls, c("reticulate", "basilisk"))
})


# --- config slices -----------------------------------------------------------------

test_that("an engine's slice ignores the other engines and the methods list", {
    base <- engine_cfg("SNF", snf = list(K = 10), diablo = list(ncomp = 2))
    expect_identical(engine_cfg("SNF", snf = list(K = 10), diablo = list(ncomp = 3)), base)
    expect_identical(engine_cfg("SNF", snf = list(K = 10), mofa2 = list(num_factors = 5),
                                diablo = list(ncomp = 2)), base)
    expect_false(identical(engine_cfg("SNF", snf = list(K = 15), diablo = list(ncomp = 2)), base))
    expect_null(base$modes$multiomics$bundles)
    # The loader's own metadata changes with every edit of the file; it is not
    # part of any engine's slice.
    with_meta <- function(mtime) {
        cfg <- list(.config_path = "c.yaml", .config_mtime = mtime, params = list(seed = 7),
                    modes = list(multiomics = list(integration = list(snf = list(K = 10)))))
        multiomics_engine_config(cfg, "SNF")
    }
    expect_identical(with_meta(1), with_meta(2))

    e <- base$modes$multiomics$engine
    expect_true(e$requested)
    expect_false(e$explicit)
    # Toggling another engine leaves SNF's slice as it was.
    expect_identical(engine_cfg("SNF", methods = c("SNF", "DIABLO")),
                     engine_cfg("SNF", methods = c("SNF", "MOFA2")))
    expect_true(engine_cfg("SNF", methods = "SNF")$modes$multiomics$engine$explicit)
    expect_false(engine_cfg("SNF", methods = "DIABLO")$modes$multiomics$engine$requested)
})

test_that("each engine's seed is resolved once, MOFA2's own seed first", {
    expect_identical(engine_cfg("SNF")$modes$multiomics$engine$seed, 7)
    m <- engine_cfg("MOFA2")$modes$multiomics
    expect_identical(c(m$engine$seed, m$integration$mofa2$seed), c(7, 7))
    m <- engine_cfg("MOFA2", mofa2 = list(seed = 3))$modes$multiomics
    expect_identical(c(m$engine$seed, m$integration$mofa2$seed), c(3, 3))
})

test_that("bundle feature selection is variance only and never sees DE results", {
    cfg <- list(modes = list(multiomics = list(feature_selection = list(method = "de"))))
    expect_error(select_bundle_features(engine_mae(), cfg), "variance only")
    cfg$modes$multiomics$feature_selection <- list(top_n = 2)
    stub("select_features_for_integration", function(mae, de_results = NULL, config) {
        list(de_results = de_results)
    })
    expect_null(select_bundle_features(engine_mae(), cfg)$de_results)
})


# --- engine runs and status records --------------------------------------------------

test_that("an engine not requested, or without its software, records why", {
    out <- withr::local_tempdir()
    f <- mod_multiomics_engine("SNF", engine_mae(), engine_cfg("SNF", methods = "DIABLO"),
                               out, available)
    expect_identical(basename(f), "engine_status.csv")
    expect_identical(status_of(f)$status, "skipped")

    no_snf_sw <- engine_software("SNF", pkg_available = function(p) p != "SNFtool")
    expect_identical(no_snf_sw$version, NA_character_)
    st <- status_of(suppressMessages(mod_multiomics_engine(
        "SNF", engine_mae(), engine_cfg("SNF"), out, no_snf_sw)))
    expect_identical(c(st$status, st$requested), c("skipped", "default"))
    expect_match(st$reason, "not installed")

    expect_error(mod_multiomics_engine("SNF", engine_mae(), engine_cfg("SNF", methods = "SNF"),
                                       out, no_snf_sw), "SNF integration failed")
    expect_identical(c(status_in(out, "snf")$status, status_in(out, "snf")$requested),
                     c("failed", "explicit"))
})

test_that("SNF runs seeded on complete cases, and stale files are cleared", {
    out <- withr::local_tempdir()
    dir.create(file.path(out, "snf"))
    writeLines("old", file.path(out, "snf", "snf_clusters.csv"))
    seen <- NULL
    stub("run_snf_integration", function(mae, config, out_dir, ...) {
        seen <<- mae
        list(draw = sample.int(1e6, 1))
    })
    stub("write_snf_results", function(res, dir) writeLines(as.character(res$draw),
                                                             file.path(dir, "draw.txt")))
    f <- mod_multiomics_engine("SNF", engine_mae(), engine_cfg("SNF"), out, available)
    expect_setequal(basename(f), c("draw.txt", "engine_status.csv"))
    st <- status_of(f)
    expect_identical(st$status, "ok")
    expect_identical(c(st$n_samples_union, st$n_samples_used, st$n_samples_excluded), c(8L, 4L, 4L))
    expect_identical(colnames(expr_of(seen, "proteomics")), sprintf("S%d", 3:6))
    first <- readLines(file.path(out, "snf", "draw.txt"))
    mod_multiomics_engine("SNF", engine_mae(), engine_cfg("SNF"), out, available)
    expect_identical(readLines(file.path(out, "snf", "draw.txt")), first)
})

test_that("DIABLO and SNF rank features on the complete cases they analyse", {
    # p1 varies only in S7/S8, which proteomics alone measured; within the
    # complete cases (S3-S6) it is constant. p2 varies there.
    mae <- engine_mae()
    x <- SummarizedExperiment::assay(mae[["proteomics"]], "expr")
    x["p1", ] <- c(0, 0, 0, 0, 50, -50)
    x["p2", ] <- c(1, 2, 3, 4, 2, 2)
    x[c("p3", "p4"), ] <- 0
    mae[["proteomics"]] <- SummarizedExperiment::SummarizedExperiment(list(expr = x))
    out <- withr::local_tempdir()
    seen <- NULL
    stub("run_snf_integration", function(mae, config, out_dir, ...) { seen <<- mae; list(ok = TRUE) })
    stub("write_snf_results", function(res, dir) writeLines("x", file.path(dir, "snf_clusters.csv")))
    fs <- list(min_var_percentile = 0, per_omics = list(proteomics = 1))
    f <- mod_multiomics_engine("SNF", mae, engine_cfg("SNF", feature_selection = fs), out, available)
    expect_identical(rownames(expr_of(seen, "proteomics")), "p2")
    expect_match(status_of(f)$feature_selection, "variance on the complete samples")
})

test_that("MOFA2 ranks only features it can use: a sparse feature cannot take a slot", {
    # p1 has only two (extreme) observed values: highest variance, but MOFA2
    # needs >= 3. With one proteomics slot, a usable feature must get it.
    mae <- engine_mae()
    x <- SummarizedExperiment::assay(mae[["proteomics"]], "expr")
    x["p1", ] <- c(100, -100, NA, NA, NA, NA)
    mae[["proteomics"]] <- SummarizedExperiment::SummarizedExperiment(list(expr = x))
    out <- withr::local_tempdir()
    seen <- NULL
    stub("run_mofa2_integration", function(mae, config, out_dir, keep_missing, hdf5_path, ...) {
        seen <<- mae
        writeLines("model", hdf5_path)
        list(factors = data.frame())
    })
    stub("write_mofa_results", function(res, dir) invisible(NULL))
    fs <- list(min_var_percentile = 0, per_omics = list(proteomics = 1))
    f <- mod_multiomics_engine("MOFA2", mae, engine_cfg("MOFA2", feature_selection = fs), out,
                               available)
    expect_identical(status_of(f)$status, "ok")
    kept <- rownames(expr_of(seen, "proteomics"))
    expect_length(kept, 1L)
    expect_false("p1" %in% kept)
    expect_match(status_of(f)$views, "proteomics:1 selected of 3 usable/4 features")
})

test_that("an invalid seed is recorded as the engine's failure", {
    out <- withr::local_tempdir()
    stub("run_snf_integration", function(...) list(ok = TRUE))
    cfg <- engine_cfg("SNF")
    cfg$modes$multiomics$engine$seed <- "not a seed"
    expect_error(suppressWarnings(mod_multiomics_engine("SNF", engine_mae(), cfg, out, available)),
                 "SNF integration failed")
    expect_identical(status_in(out, "snf")$status, "failed")
})

test_that("DIABLO and SNF drop features with a missing value, never imputing them", {
    # p1 is missing in S6, a complete-case sample (P_S6 = S6).
    mae <- engine_mae(na_at = c(1, 4))
    for (engine in c("DIABLO", "SNF")) {
        out <- withr::local_tempdir()
        seen <- NULL
        run <- function(mae, config, out_dir, ...) { seen <<- mae; list(ok = TRUE) }
        if (engine == "DIABLO") {
            stub("run_diablo_integration", run)
            stub("write_diablo_results", function(res, dir) writeLines("x", file.path(dir, "d.csv")))
            stub("plot_diablo_feature_heatmap", function(...) NULL)
        } else {
            stub("run_snf_integration", run)
            stub("write_snf_results", function(res, dir) writeLines("x", file.path(dir, "s.csv")))
        }
        f <- mod_multiomics_engine(engine, mae, engine_cfg(engine), out, available)
        st <- status_of(f)
        expect_identical(st$status, "ok", info = engine)
        x <- expr_of(seen, "proteomics")
        expect_false(anyNA(x), info = engine)
        expect_setequal(rownames(x), c("p2", "p3", "p4"))
        # The values it gets are the measured ones, untouched; no sample removed.
        cc <- expr_of(align_mae_samples(mae, "complete"), "proteomics")
        expect_identical(x[, colnames(cc)], cc[rownames(x), ], info = engine)
        expect_identical(c(st$n_samples_used, st$n_samples_excluded), c(4L, 4L), info = engine)
        expect_match(st$views, paste0("proteomics:3 selected,1 with missing values dropped,",
                                      "0 constant dropped,4 features in"), info = engine)
        expect_match(st$views, "transcriptomics:5 selected,0 with missing values dropped",
                     info = engine)
    }
})

test_that("DIABLO and SNF skip, not fail, when filtering leaves a view empty", {
    # Every proteomics feature has a missing value among the complete cases.
    mae <- engine_mae()
    x <- SummarizedExperiment::assay(mae[["proteomics"]], "expr")
    x[cbind(1:4, c(1, 2, 3, 4))] <- NA                          # one NA per feature, in S3-S6
    mae[["proteomics"]] <- SummarizedExperiment::SummarizedExperiment(list(expr = x))
    for (engine in c("DIABLO", "SNF")) {
        out <- withr::local_tempdir()
        stub(if (engine == "DIABLO") "run_diablo_integration" else "run_snf_integration",
             function(...) stop("must not run"))
        stub("select_bundle_features", function(...) stop("selection must not run"))
        f <- suppressMessages(mod_multiomics_engine(engine, mae, engine_cfg(engine), out,
                                                    available))
        st <- status_of(f)
        expect_identical(st$status, "skipped", info = engine)
        expect_match(st$reason, "no usable features in: proteomics \\(every feature had a missing value",
                     info = engine)
        expect_match(st$views, "proteomics:0 selected,4 with missing values dropped", info = engine)
    }
})

test_that("MOFA2 trains on the union with NA kept and writes its model file", {
    out <- withr::local_tempdir()
    args <- NULL
    stub("run_mofa2_integration", function(mae, config, out_dir, keep_missing, hdf5_path, ...) {
        args <<- list(mae = mae, keep_missing = keep_missing, hdf5_path = hdf5_path,
                      allow_basilisk = list(...)$allow_basilisk)
        writeLines("model", hdf5_path)
        list(factors = data.frame())
    })
    stub("write_mofa_results", function(res, dir) invisible(NULL))
    stub("plot_mofa_loadings_log2fc", function(...) stop("must not be drawn in bundle mode"))
    f <- mod_multiomics_engine("MOFA2", engine_mae(), engine_cfg("MOFA2"), out, available)
    expect_true(args$keep_missing)
    expect_false(args$allow_basilisk)
    expect_identical(colnames(expr_of(args$mae, "proteomics")), sprintf("S%d", 1:8))
    expect_true(all(is.na(expr_of(args$mae, "proteomics")[, c("S1", "S2")])))
    expect_true("mofa_model.hdf5" %in% basename(f))
    st <- status_of(f)
    expect_identical(c(st$status, st$sample_rule), c("ok", "union"))
    expect_identical(st$n_samples_used, 8L)
    expect_match(st$notes, "trained through reticulate; basilisk fallback disabled.*loading plots deferred")
    expect_match(st$views, "proteomics:4 selected of 4 usable/4 features,6 observed,2 missing samples")
})

test_that("an engine error or empty result is recorded as failed, then stops", {
    out <- withr::local_tempdir()
    stub("run_snf_integration", function(...) stop("fusion exploded"))
    expect_error(mod_multiomics_engine("SNF", engine_mae(), engine_cfg("SNF"), out, available),
                 "fusion exploded")
    expect_identical(status_in(out, "snf")$status, "failed")

    # A run that wrote files (e.g. the model, a plot) before failing leaves
    # only its failed record behind.
    stub("run_mofa2_integration", function(mae, config, out_dir, keep_missing, hdf5_path, ...) {
        writeLines("model", hdf5_path)
        writeLines("plot", file.path(out_dir, "mofa_variance_heatmap.png"))
        message("Error creating MOFA object: boom")
        NULL
    })
    expect_error(suppressMessages(mod_multiomics_engine("MOFA2", engine_mae(), engine_cfg("MOFA2"),
                                                        out, available)), "boom")
    expect_match(status_in(out, "mofa")$reason, "Error creating MOFA object: boom")
    expect_identical(list.files(file.path(out, "mofa")), "engine_status.csv")
    stub("run_snf_integration", function(mae, config, out_dir, ...) {
        writeLines("plot", file.path(out_dir, "snf_network_heatmap.png"))
        stop("fusion exploded")
    })
    expect_error(mod_multiomics_engine("SNF", engine_mae(), engine_cfg("SNF"), out, available))
    expect_identical(list.files(file.path(out, "snf")), "engine_status.csv")
})
test_that("the summary is written, and stops when an engine failed or none ran", {
    out <- withr::local_tempdir()
    skipped <- unlist(lapply(c("SNF", "DIABLO"), function(e) {
        mod_multiomics_engine(e, engine_mae(), engine_cfg(e, methods = "MOFA2"), out, available)
    }))
    # Every engine skipped: no integration was performed, and the run says so.
    expect_error(summarize_engine_status(skipped, out, c("SNF", "DIABLO")), "No integration was performed")
    expect_identical(utils::read.csv(file.path(out, "engine_status.csv"))$engine,
                     c("SNF", "DIABLO"))

    stub("run_snf_integration", function(...) list(ok = TRUE))
    stub("write_snf_results", function(res, dir) writeLines("x", file.path(dir, "snf_clusters.csv")))
    ok <- mod_multiomics_engine("SNF", engine_mae(), engine_cfg("SNF"), out, available)
    path <- summarize_engine_status(c(ok, skipped[grepl("diablo", skipped)]), out,
                                    c("SNF", "DIABLO"))
    expect_identical(path, file.path(out, "engine_status.csv"))
    expect_identical(utils::read.csv(path)$status, c("ok", "skipped"))

    # A failed engine's record stops it.
    stub("run_snf_integration", function(...) stop("fusion exploded"))
    try(mod_multiomics_engine("SNF", engine_mae(), engine_cfg("SNF"), out, available),
        silent = TRUE)
    expect_error(summarize_engine_status(c(file.path(out, "snf", "engine_status.csv"),
                                           skipped[grepl("diablo", skipped)]), out,
                                         c("SNF", "DIABLO")),
                 "SNF \\(fusion exploded\\)")

    # Handed nothing from a failed engine (as {targets} does after it errors),
    # the summary still reads its record from disk and stops naming it.
    expect_error(summarize_engine_status(skipped[grepl("diablo", skipped)], out,
                                         c("SNF", "DIABLO")),
                 "SNF \\(fusion exploded\\)")
    tab <- utils::read.csv(file.path(out, "engine_status.csv"))
    expect_identical(tab$status, c("failed", "skipped"))
    # An engine with no record at all counts as failed.
    expect_error(summarize_engine_status(character(0), out, c("SNF", "MOFA2")),
                 "MOFA2 \\(no status record")
})

test_that("an engine run removes the combined summary until it is rebuilt", {
    out <- withr::local_tempdir()
    writeLines("old summary", file.path(out, "engine_status.csv"))
    mod_multiomics_engine("SNF", engine_mae(), engine_cfg("SNF", methods = "DIABLO"), out, available)
    expect_false(file.exists(file.path(out, "engine_status.csv")))
})
test_that("constant features are dropped before DIABLO and SNF, and counted", {
    mae <- engine_mae()
    x <- SummarizedExperiment::assay(mae[["proteomics"]], "expr")
    x[1:2, ] <- 3
    mae[["proteomics"]] <- SummarizedExperiment::SummarizedExperiment(list(expr = x))
    d <- drop_constant_features(align_mae_samples(mae, "complete"))
    expect_identical(unname(d$n_constant), c(0L, 2L))
    expect_identical(rownames(expr_of(d$mae, "proteomics")), c("p3", "p4"))

    out <- withr::local_tempdir()
    seen <- NULL
    stub("run_snf_integration", function(mae, config, out_dir, ...) { seen <<- mae; list(ok = TRUE) })
    stub("write_snf_results", function(res, dir) writeLines("x", file.path(dir, "snf_clusters.csv")))
    f <- mod_multiomics_engine("SNF", mae, engine_cfg("SNF"), out, available)
    # Selection orders features by variance, so compare as a set.
    expect_setequal(rownames(expr_of(seen, "proteomics")), c("p3", "p4"))
    expect_match(status_of(f)$views,
                 "proteomics:2 selected,0 with missing values dropped,2 constant dropped,4 features in")

    # Nothing varies in a view: reported, not run.
    x[] <- 3
    mae[["proteomics"]] <- SummarizedExperiment::SummarizedExperiment(list(expr = x))
    st <- status_of(suppressMessages(mod_multiomics_engine("SNF", mae, engine_cfg("SNF"), out,
                                                           available)))
    expect_identical(st$status, "skipped")
    expect_match(st$reason, "no usable features in: proteomics")
})

test_that("a failed write is recorded, its partial files removed, other engines unaffected", {
    out <- withr::local_tempdir()
    stub("run_snf_integration", function(...) list(ok = TRUE))
    stub("write_snf_results", function(res, dir) {
        writeLines("partial", file.path(dir, "snf_clusters.csv"))
        stop("disk full")
    })
    expect_error(mod_multiomics_engine("SNF", engine_mae(), engine_cfg("SNF"), out, available),
                 "writing results failed: disk full")
    expect_identical(list.files(file.path(out, "snf")), "engine_status.csv")
    expect_identical(status_in(out, "snf")$status, "failed")

    stub("run_diablo_integration", function(...) list(ok = TRUE))
    stub("write_diablo_results", function(res, dir) writeLines("x", file.path(dir, "d.csv")))
    stub("plot_diablo_feature_heatmap", function(...) NULL)
    g <- mod_multiomics_engine("DIABLO", engine_mae(), engine_cfg("DIABLO"), out, available)
    expect_identical(status_of(g)$status, "ok")
})
test_that("legacy config readers used by the engines find nothing in bundle mode", {
    cfg <- engine_cfg("MOFA2")
    expect_identical(build_gene_symbol_map_from_de(cfg), character(0))
    expect_null(recover_metabolomics_hmdb_ids(cfg))
})


# --- real engines (not stubs): mixOmics and SNFtool -----------------------------------
# These run the actual DIABLO and SNF code on synthetic complete data whose
# proteomics columns carry their own IDs, so a pass shows a successful
# integration end to end -- alignment, the engine, its writer, the status --
# not only the orchestration around a stub.

real_mae <- function() {
    ids <- sprintf("S%02d", 1:12)
    grp <- rep(c("A", "B"), each = 6)
    shift <- ifelse(grp == "B", 2, 0)
    make <- function(seed, n, prefix) withr::with_seed(seed, {
        m <- matrix(stats::rnorm(n * 12), n, 12)
        m[1:5, ] <- sweep(m[1:5, ], 2, shift, `+`)   # a condition signal in 5 features
        dimnames(m) <- list(paste0(prefix, 1:n), ids)
        m
    })
    x1 <- make(11, 20, "g")
    x2 <- make(12, 15, "p")
    colnames(x2) <- paste0("P_", ids)
    sm <- S4Vectors::DataFrame(
        assay = factor(rep(c("transcriptomics", "proteomics"), each = 12),
                       levels = c("transcriptomics", "proteomics")),
        primary = c(ids, ids), colname = c(ids, colnames(x2)))
    MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(list(
            transcriptomics = SummarizedExperiment::SummarizedExperiment(list(expr = x1)),
            proteomics = SummarizedExperiment::SummarizedExperiment(list(expr = x2)))),
        colData = S4Vectors::DataFrame(condition = grp, row.names = ids), sampleMap = sm)
}

test_that("real DIABLO (mixOmics) integrates bundle-shaped input on canonical samples", {
    skip_if_not_installed("mixOmics")
    out <- withr::local_tempdir()
    f <- suppressWarnings(suppressMessages(mod_multiomics_engine(
        "DIABLO", real_mae(), engine_cfg("DIABLO", methods = "DIABLO"), out)))
    st <- status_of(f)
    expect_identical(st$status, "ok", info = st$reason)
    expect_identical(c(st$n_samples_used, st$n_samples_excluded), c(12L, 0L))
    expect_true(all(c("diablo_scores_transcriptomics.csv", "diablo_scores_proteomics.csv",
                      "diablo_top_features_proteomics.csv") %in% basename(f)))
    sc <- utils::read.csv(file.path(out, "diablo", "diablo_scores_proteomics.csv"), row.names = 1)
    expect_identical(rownames(sc), sprintf("S%02d", 1:12))     # canonical, not P_S..
    expect_false(anyNA(as.matrix(sc)))
})

test_that("real SNF (SNFtool) integrates bundle-shaped input on canonical samples", {
    skip_if_not_installed("SNFtool")
    out <- withr::local_tempdir()
    f <- suppressMessages(mod_multiomics_engine("SNF", real_mae(),
                                                engine_cfg("SNF", methods = "SNF",
                                                           snf = list(K = 5, n_clusters = 2)),
                                                out))
    st <- status_of(f)
    expect_identical(st$status, "ok", info = st$reason)
    cl <- utils::read.csv(file.path(out, "snf", "snf_clusters.csv"), stringsAsFactors = FALSE)
    expect_identical(cl$sample_id, sprintf("S%02d", 1:12))
    expect_setequal(unique(cl$cluster), 1:2)
    # Seeded: the same run gives the same clusters.
    suppressMessages(mod_multiomics_engine("SNF", real_mae(),
                                           engine_cfg("SNF", methods = "SNF",
                                                      snf = list(K = 5, n_clusters = 2)), out))
    expect_identical(utils::read.csv(file.path(out, "snf", "snf_clusters.csv"))$cluster,
                     cl$cluster)
    expect_identical(summarize_engine_status(f, out, "SNF"), file.path(out, "engine_status.csv"))
})


# --- opt-in: real MOFA2 training ----------------------------------------------------

test_that("MOFA2 trains on partially overlapping samples, one factor row each (opt-in)", {
    if (!identical(Sys.getenv("RUN_MOFA_TESTS"), "1")) {
        skip(paste0("Set RUN_MOFA_TESTS=1 to train MOFA2 (needs MOFA2, and RETICULATE_PYTHON ",
                    "pointing at Python with mofapy2 >= 0.7.5; see R/domain/multiomics/README.md)."))
    }
    dep <- engine_dependency_problem("MOFA2", .engine_pkg_available)
    if (!is.null(dep)) skip(dep)

    # Synthetic: two views of 30 features; view A measures S1-S10, view B S5-S14.
    make <- function(seed, ids) withr::with_seed(seed, matrix(
        stats::rnorm(30 * length(ids)), 30, length(ids),
        dimnames = list(paste0("f", seed, "_", 1:30), ids)))
    a <- make(1, sprintf("S%d", 1:10))
    b <- make(2, sprintf("S%d", 5:14))
    ids <- sprintf("S%d", 1:14)
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(list(
            viewA = SummarizedExperiment::SummarizedExperiment(list(expr = a)),
            viewB = SummarizedExperiment::SummarizedExperiment(list(expr = b)))),
        colData = S4Vectors::DataFrame(condition = rep(c("A", "B"), 7), row.names = ids))
    out <- withr::local_tempdir()
    f <- suppressMessages(mod_multiomics_engine(
        "MOFA2", mae, engine_cfg("MOFA2", mofa2 = list(num_factors = 2, convergence_mode = "fast")),
        out))
    st <- status_of(f)
    expect_identical(st$status, "ok", info = st$reason)
    expect_identical(c(st$n_samples_union, st$n_samples_used), c(14L, 14L))
    fac <- utils::read.csv(file.path(out, "mofa", "mofa_factors.csv"), stringsAsFactors = FALSE)
    expect_setequal(fac$sample_id, ids)
    hdf5 <- file.path(out, "mofa", "mofa_model.hdf5")
    expect_true(file.exists(hdf5))
    expect_match(st$package_version, "mofapy2 .* via reticulate")

    # HDF5 round trip: the saved model reloads with one factor row per union
    # sample, the factors written to CSV, and unmeasured samples still missing.
    model <- MOFA2::load_model(hdf5)
    z <- MOFA2::get_factors(model)[[1]]
    expect_setequal(rownames(z), ids)
    expect_identical(sort(colnames(z)), sort(setdiff(names(fac), c("sample_id", "condition"))))
    rownames(fac) <- fac$sample_id
    expect_equal(unname(as.matrix(fac[rownames(z), colnames(z)])), unname(z), tolerance = 1e-6)
    d <- MOFA2::get_data(model)
    expect_true(all(is.na(d$viewA[[1]][, sprintf("S%d", 11:14)])))   # viewA: S1-S10 only
    expect_true(all(is.na(d$viewB[[1]][, sprintf("S%d", 1:4)])))    # viewB: S5-S14 only
    expect_false(anyNA(d$viewA[[1]][, sprintf("S%d", 1:10)]))
})
