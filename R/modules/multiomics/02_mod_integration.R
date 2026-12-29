#' Module: Multi-omics integration
#'
#' Runs integration methods (DIABLO, SNF, MOFA2) based on config.
#' Includes feature selection, integration analysis, and result exports.
#'
#' @param harmonization_res Output from mod_multiomics_harmonization()
#' @param de_results Named list of DE results per omics (for feature selection)
#' @param config Full config object
#' @param out_dir Output directory
#' @return List with: diablo_results, snf_results, mofa_results, feature_selection, mae_subset
mod_multiomics_integration <- function(harmonization_res, de_results = NULL,
                                        config, out_dir) {

    message("\n=== Multi-Omics Integration ===\n")

    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    mae <- harmonization_res$mae
    cfg <- config$modes$multiomics$integration

    # Feature selection for integration
    feature_selection <- select_features_for_integration(
        mae = mae,
        de_results = de_results,
        config = config
    )

    # Subset MAE to selected features
    mae_subset <- subset_mae_by_features(mae, feature_selection$selected_features)

    # Run integration methods
    methods <- cfg$methods %||% c("DIABLO", "SNF")
    results <- list()

    # DIABLO
    if ("DIABLO" %in% methods) {
        message("\nRunning DIABLO integration...")
        diablo_dir <- file.path(out_dir, "diablo")
        dir.create(diablo_dir, showWarnings = FALSE)

        results$diablo <- tryCatch({
            run_diablo_integration(
                mae = mae_subset,
                config = config,
                out_dir = diablo_dir
            )
        }, error = function(e) {
            warning("DIABLO integration failed: ", e$message)
            NULL
        })

        if (!is.null(results$diablo)) {
            write_diablo_results(results$diablo, diablo_dir)
        }
    }

    # SNF
    if ("SNF" %in% methods) {
        message("\nRunning SNF integration...")
        snf_dir <- file.path(out_dir, "snf")
        dir.create(snf_dir, showWarnings = FALSE)

        results$snf <- tryCatch({
            run_snf_integration(
                mae = mae_subset,
                config = config,
                out_dir = snf_dir
            )
        }, error = function(e) {
            warning("SNF integration failed: ", e$message)
            NULL
        })

        if (!is.null(results$snf)) {
            write_snf_results(results$snf, snf_dir)
        }
    }

    # MOFA2
    if ("MOFA2" %in% methods) {
        message("\nRunning MOFA2 integration...")
        mofa_dir <- file.path(out_dir, "mofa")
        dir.create(mofa_dir, showWarnings = FALSE)

        results$mofa_results <- tryCatch({
            run_mofa2_integration(
                mae = mae_subset,
                config = config,
                out_dir = mofa_dir
            )
        }, error = function(e) {
            warning("MOFA2 integration failed: ", e$message)
            NULL
        })

        if (!is.null(results$mofa_results)) {
            write_mofa_results(results$mofa_results, mofa_dir)
        }
    }

    # Post-processing: DIABLO feature heatmap (works from existing CSVs)
    diablo_dir <- file.path(out_dir, "diablo")
    diablo_csvs <- list.files(diablo_dir, "^diablo_top_features_.*\\.csv$")
    if (length(diablo_csvs) > 0) {
        tryCatch({
            plot_diablo_feature_heatmap(mae_subset, diablo_dir, config)
        }, error = function(e) warning("DIABLO feature heatmap failed: ", e$message))
    }

    # Post-processing: loading plots colored by log2FC
    if (!is.null(results$diablo) && !is.null(de_results)) {
        tryCatch({
            plot_diablo_loadings_log2fc(
                diablo_results = results$diablo,
                de_results = de_results,
                config = config,
                out_dir = diablo_dir,
                mae = mae_subset
            )
        }, error = function(e) warning("DIABLO log2FC loading plot failed: ", e$message))
    }

    if (!is.null(results$mofa_results) && !is.null(de_results)) {
        mofa_dir <- file.path(out_dir, "mofa")
        tryCatch({
            plot_mofa_loadings_log2fc(
                mofa_results = results$mofa_results,
                de_results = de_results,
                config = config,
                out_dir = mofa_dir,
                mae = mae_subset
            )
        }, error = function(e) warning("MOFA2 log2FC weight plot failed: ", e$message))
    }

    message("\nIntegration analysis complete")

    list(
        diablo_results = results$diablo,
        snf_results = results$snf,
        mofa_results = results$mofa_results,
        feature_selection = feature_selection,
        mae_subset = mae_subset,
        methods_run = methods
    )
}


# =============================================================================
# Bundle mode (MVP WP4a): one target per engine
# =============================================================================
# The legacy route above stays as it is. In bundle mode each engine runs in its
# own target, on its own config slice and seed, from the WP3 union-sample MAE,
# and records what it did in engine_status.csv. The engines' own functions
# (run_*, write_*) are reused unchanged.

#' Label-free feature selection for bundle mode
#'
#' Variance-based selection per omics on the union-sample MAE. DE results are
#' never passed, so selection cannot use the sample labels that DIABLO and the
#' contrasts are about (the validator refuses \code{method: de} or
#' \code{combined} in bundle mode; this guards the call too).
#'
#' @param mae The WP3 union-sample MAE.
#' @param config Validated config.
#' @return Output of \code{select_features_for_integration()}.
select_bundle_features <- function(mae, config) {
    method <- config$modes$multiomics$feature_selection$method %||% "variance"
    if (!identical(method, "variance")) {
        stop("Bundle mode selects integration features by variance only (label-free); ",
             "feature_selection$method is '", method, "'.", call. = FALSE)
    }
    select_features_for_integration(mae, de_results = NULL, config = config)
}


#' One engine's slice of the config
#'
#' The config without the other engines' blocks, \code{integration$methods},
#' the WP3 input keys and the loader's
#' own metadata (\code{.config_path}, \code{.config_mtime}, which change with
#' every edit of the file), so editing one engine's parameters -- or toggling
#' another engine -- leaves this slice, and so this engine's target,
#' unchanged. Adds \code{modes$multiomics$engine}: name, requested, explicit
#' and seed.
#'
#' The seed is resolved here once: \code{integration$mofa2$seed}, else
#' \code{params$seed}, else 42 for MOFA2 (written back into its block, which
#' is what its Python trainer reads); \code{params$seed}, else 42, for DIABLO
#' and SNF. The engine runs under it and records it.
#'
#' @param config Validated config.
#' @param engine \code{"MOFA2"}, \code{"DIABLO"} or \code{"SNF"}.
#' @return The sliced config.
multiomics_engine_config <- function(config, engine) {
    key <- c(MOFA2 = "mofa2", DIABLO = "diablo", SNF = "snf")[[engine]]
    integ <- config$modes$multiomics$integration %||% list()
    methods <- integ$methods
    config[startsWith(names(config), ".")] <- NULL
    mo <- config$modes$multiomics
    mo[c("integration", "bundles", "samples", "contrasts", "organism")] <- NULL
    block <- integ[[key]]
    seed <- config$params$seed %||% 42
    if (engine == "MOFA2") {
        seed <- block$seed %||% seed
        block$seed <- seed
    }
    if (!is.null(block)) mo$integration <- stats::setNames(list(block), key)
    mo$engine <- list(name = engine,
                      requested = is.null(methods) || engine %in% methods,
                      explicit = !is.null(methods) && engine %in% methods,
                      seed = seed)
    config$modes$multiomics <- mo
    config
}


#' Whether an engine's software is available now, and which version
#'
#' Its own target, re-checked on every run (\code{tar_cue("always")}): when a
#' missing package or backend is installed, or a version changes, the value
#' changes and the engine reruns instead of keeping its cached skip. (A failed
#' engine needs no such cue: its target errors, and {targets} reruns errored
#' targets.) MOFA2's Python is never started when MOFA2 is not requested.
#'
#' @param engine \code{"MOFA2"}, \code{"DIABLO"} or \code{"SNF"}.
#' @param requested Whether the engine is requested; when FALSE nothing is
#'   checked.
#' @param pkg_available Function(package) -> TRUE/FALSE.
#' @return List: \code{problem} (NULL when available, else the reason) and
#'   \code{version} (the engine package's version -- for MOFA2 with its
#'   Python and mofapy2 versions -- or NA).
engine_software <- function(engine, requested = TRUE, pkg_available = .engine_pkg_available) {
    if (!isTRUE(requested)) return(list(problem = NULL, version = NA_character_))
    pkg <- .ENGINE_PKG[[engine]]
    if (!pkg_available(pkg)) {
        return(list(problem = paste0("package '", pkg, "' is not installed"),
                    version = NA_character_))
    }
    v <- tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) NA_character_)
    if (engine == "MOFA2") {
        # The trainer is Python: its versions are part of the fingerprint.
        b <- mofa_backend(pkg_available)
        if (!is.null(b$problem)) return(list(problem = b$problem, version = NA_character_))
        v <- paste0(v, "; ", b$description)
    }
    list(problem = NULL, version = v)
}


#' Run one integration engine in bundle mode
#'
#' Clears the engine's previous files and the combined status file (rewritten
#' only by \code{multiomics_engine_status} once every engine has run), then
#' records one of:
#' \itemize{
#'   \item \code{skipped} -- not requested; its software is unavailable and it
#'     was not explicitly requested; or the data do not allow it;
#'   \item \code{failed} -- explicitly requested but its software is
#'     unavailable, or it errored, or writing its results failed. The record is
#'     written, then the target errors: the other engines go on (their
#'     targets are \code{error = "continue"}), the run ends by naming it, and
#'     {targets} retries it on the next run;
#'   \item \code{ok}.
#' }
#' MOFA2 runs on the union of canonical samples, missing views left as NA;
#' DIABLO and SNF on the complete cases. Runs under \code{params$seed}. The
#' DE-coloured loading plots are not drawn: they read the legacy per-omics DE
#' objects, not the WP3 DE tables.
#'
#' @param engine \code{"MOFA2"}, \code{"DIABLO"} or \code{"SNF"}.
#' @param mae The WP3 union-sample MAE; features are selected here, by
#'   variance, on the samples the engine analyses.
#' @param config Output of \code{multiomics_engine_config()}.
#' @param out_dir The integration directory; the engine writes to its
#'   subdirectory (mofa, diablo, snf).
#' @param software Output of \code{engine_software()}.
#' @return Paths of every file the engine wrote, engine_status.csv included;
#'   stops (after writing engine_status.csv) when the engine failed.
mod_multiomics_engine <- function(engine, mae, config, out_dir,
                                  software = engine_software(engine)) {
    dir <- file.path(out_dir, .ENGINE_DIR[[engine]])
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    clear_engine_outputs(dir)
    combined <- file.path(out_dir, "engine_status.csv")
    if (file.exists(combined)) file.remove(combined)

    req <- config$modes$multiomics$engine
    seed <- req$seed %||% config$params$seed %||% 42
    status <- list(engine = engine, status = NA_character_, reason = "",
                   requested = if (isTRUE(req$explicit)) "explicit" else
                       if (isTRUE(req$requested)) "default" else "no",
                   sample_rule = if (engine == "MOFA2") "union" else "complete",
                   n_samples_union = NA_integer_, n_samples_used = NA_integer_,
                   n_samples_excluded = NA_integer_, feature_selection = "", views = "",
                   seed = seed,
                   package_version = NA_character_, notes = "")
    finish <- function(state, reason = "") {
        status$status <- state
        status$reason <- reason
        # Whatever a failed run wrote before failing (a model file, plots, part
        # of the results) is not a result; only the failed record stays.
        if (state == "failed") clear_engine_outputs(dir)
        write_engine_status(status, dir)
        if (state == "failed") stop(engine, " integration failed: ", reason, call. = FALSE)
        if (state == "skipped") message(engine, " integration skipped: ", reason)
        sort(list.files(dir, full.names = TRUE))
    }

    if (!isTRUE(req$requested)) return(finish("skipped", "not requested in integration$methods"))
    if (!is.null(software$problem)) {
        return(finish(if (isTRUE(req$explicit)) "failed" else "skipped", software$problem))
    }
    status$package_version <- software$version

    # From every canonical sample, before this engine drops any, so that each
    # engine's target resolves the same colours.
    cond_colors <- multiomics_condition_colors(mae, config)
    aligned <- align_mae_samples(mae, status$sample_rule)
    al <- S4Vectors::metadata(aligned)$alignment
    status$n_samples_union <- al$n_union
    # Order matters: first drop features this engine cannot use (constant on
    # its samples; for MOFA2 also fewer than 3 observed values), then rank the
    # rest by variance on the samples it analyses -- the complete cases for
    # DIABLO and SNF -- so neither an unusable feature nor variance carried
    # only by samples it drops can take a selection slot. Label-free: no DE
    # results are passed.
    select <- function(m) {
        fs <- select_bundle_features(m, config)
        list(mae = subset_mae_by_features(m, fs$selected_features), config = fs$config)
    }
    if (engine == "MOFA2") {
        eligible <- prepare_mofa_views(aligned)
        v <- eligible$views
        problems <- eligible$problems
        if (length(problems) == 0) {
            sel <- select(eligible$mae)
            # Selection keeps usable features only, so this re-check concerns
            # the samples: observed ones per view, and connectivity.
            final <- prepare_mofa_views(sel$mae)
            problems <- final$problems
            aligned <- final$mae
            v$n_selected <- 0L
            v$n_selected[match(final$views$view, v$view)] <- final$views$n_features
        } else {
            sel <- list(config = config$modes$multiomics$feature_selection %||% list())
            v$n_selected <- NA_integer_
        }
        status$views <- paste(sprintf(
            "%s:%s selected of %d usable/%d features,%d observed,%d missing samples%s",
            v$view, v$n_selected, v$n_features_usable, v$n_features, v$n_samples_observed,
            v$n_samples_missing, ifelse(v$used, "", ",dropped")), collapse = "; ")
    } else {
        cond <- resolve_multiomics_condition_column(config)
        # Same default as run_snf_integration().
        k <- config$modes$multiomics$integration$snf$n_clusters %||% 2
        n_rows <- function(m) vapply(MultiAssayExperiment::experiments(m), nrow, integer(1))
        n_in <- n_rows(aligned)
        # Complete data only, nothing imputed: features with a missing value
        # across these samples go first, then constant ones, then selection.
        incomplete <- drop_incomplete_features(aligned)
        dropped <- drop_constant_features(incomplete$mae)
        empty <- names(n_rows(dropped$mae))[n_rows(dropped$mae) == 0L]
        if (length(empty) > 0) {
            # Nothing to select from in a view: skip here, before selection.
            sel <- list(config = config$modes$multiomics$feature_selection %||% list())
            aligned <- dropped$mae
            problems <- c(
                paste0("no usable features in: ", paste(empty, collapse = ", "),
                       " (every feature had a missing value or was constant across the ",
                       "complete-case samples)"),
                grep("^no selected features", engine_input_problems(engine, aligned, cond, k),
                     value = TRUE, invert = TRUE))
        } else {
            sel <- select(dropped$mae)
            aligned <- sel$mae
            problems <- engine_input_problems(engine, aligned, cond, k)
        }
        status$views <- paste(sprintf(
            "%s:%d selected,%d with missing values dropped,%d constant dropped,%d features in",
            names(n_in), n_rows(aligned)[names(n_in)], incomplete$n_missing[names(n_in)],
            dropped$n_constant[names(n_in)], n_in), collapse = "; ")
    }
    fcfg <- sel$config
    status$feature_selection <- sprintf(
        "variance on the %s samples, after dropping unusable features (top_n=%s, min_var_percentile=%s%s)",
        status$sample_rule, fcfg$top_n %||% 500, fcfg$min_var_percentile %||% 50,
        if (length(fcfg$per_omics)) paste0(", per_omics: ", paste(sprintf("%s=%s",
            names(fcfg$per_omics), unlist(fcfg$per_omics)), collapse = ",")) else "")
    status$n_samples_used <- nrow(MultiAssayExperiment::colData(aligned))
    status$n_samples_excluded <- al$n_union - status$n_samples_used
    if (length(problems) > 0) return(finish("skipped", paste(problems, collapse = "; ")))

    msgs <- character(0)
    # The seed is set inside the error handler, so an invalid seed is recorded
    # as this engine's failure like any other error.
    res <- tryCatch(withr::with_seed(seed, withCallingHandlers(
        switch(engine,
            MOFA2  = run_mofa2_integration(aligned, config, dir, keep_missing = TRUE,
                                           hdf5_path = file.path(dir, "mofa_model.hdf5"),
                                           allow_basilisk = FALSE,
                                           cond_colors = cond_colors),
            DIABLO = run_diablo_integration(aligned, config, dir, cond_colors = cond_colors),
            SNF    = run_snf_integration(aligned, config, dir, cond_colors = cond_colors)),
        message = function(m) msgs <<- c(msgs, trimws(conditionMessage(m))))),
        error = function(e) structure(list(message = conditionMessage(e)),
                                      class = "engine_error"))
    if (inherits(res, "engine_error")) return(finish("failed", res$message))
    if (is.null(res)) {
        return(finish("failed", paste0("no result; last messages: ",
                                       paste(utils::tail(msgs, 3), collapse = " | "))))
    }

    # A failed write would leave a partial result set; finish("failed") clears
    # it, so nothing partial is read as done.
    written <- tryCatch({
        switch(engine,
            MOFA2  = write_mofa_results(res, dir),
            DIABLO = write_diablo_results(res, dir),
            SNF    = write_snf_results(res, dir))
        TRUE
    }, error = function(e) conditionMessage(e))
    if (!isTRUE(written)) return(finish("failed", paste0("writing results failed: ", written)))
    if (engine == "DIABLO") {
        tryCatch(plot_diablo_feature_heatmap(aligned, dir, config, cond_colors = cond_colors),
                 error = function(e) warning("DIABLO feature heatmap failed: ", e$message))
    }
    notes <- character(0)
    if (engine == "MOFA2") {
        notes <- c(notes, "trained through reticulate; basilisk fallback disabled in bundle mode")
    }
    if (engine %in% c("MOFA2", "DIABLO")) {
        notes <- c(notes, "log2FC loading plots deferred: they read the legacy per-omics DE objects, not the bundle DE tables")
    }
    status$notes <- paste(notes, collapse = "; ")
    finish("ok")
}


#' Remove an engine's files from an earlier run
#'
#' Files directly in the engine's own directory only (never a subdirectory or
#' the directory itself), so a skipped or failed run cannot leave the last
#' run's results to be read as current.
#'
#' @param dir The engine's output directory.
#' @return Invisibly, the removed paths.
clear_engine_outputs <- function(dir) {
    f <- list.files(dir, full.names = TRUE)
    f <- f[!dir.exists(f)]
    if (length(f) > 0) file.remove(f)
    invisible(f)
}


#' Write one engine's status record
#'
#' @param status Named list of scalars (see \code{mod_multiomics_engine()}).
#' @param dir The engine's output directory.
#' @return Invisibly, the path of engine_status.csv.
write_engine_status <- function(status, dir) {
    path <- file.path(dir, "engine_status.csv")
    utils::write.csv(as.data.frame(status, stringsAsFactors = FALSE), path, row.names = FALSE)
    invisible(path)
}


#' Collect the engines' status records, and fail visibly when none ran
#'
#' Writes integration/engine_status.csv, one row per engine, from each
#' engine's own record on disk -- never only from the paths it is handed: when
#' an engine target errors, {targets} can still run this summary but passes
#' it nothing from that engine, and the summary would then list only the
#' engines that worked. A missing record counts as a failure. A failed engine
#' stops its own target too; this summary stops as well, naming it, so the
#' combined file never shows a run with a failed engine as done. It also stops
#' when no engine produced a result (every one skipped), saying that no
#' integration was performed.
#'
#' @param files The engine targets' file paths (a dependency, so the summary
#'   runs after the engines).
#' @param out_dir The integration directory.
#' @param engines The engines to report.
#' @return The path of integration/engine_status.csv (a file target, so a
#'   deleted or edited copy is rewritten).
summarize_engine_status <- function(files, out_dir, engines = names(.ENGINE_DIR)) {
    force(files)
    rows <- lapply(engines, function(e) {
        rec <- file.path(out_dir, .ENGINE_DIR[[e]], "engine_status.csv")
        if (file.exists(rec)) return(utils::read.csv(rec, stringsAsFactors = FALSE))
        data.frame(engine = e, status = "failed",
                   reason = "no status record (the engine did not complete)",
                   stringsAsFactors = FALSE)
    })
    cols <- unique(unlist(lapply(rows, names)))
    tab <- do.call(rbind, lapply(rows, function(r) {
        r[setdiff(cols, names(r))] <- NA
        r[cols]
    }))
    path <- file.path(out_dir, "engine_status.csv")
    utils::write.csv(tab, path, row.names = FALSE)
    failed <- tab[tab$status == "failed", , drop = FALSE]
    if (nrow(failed) > 0) {
        stop("Integration engine(s) failed: ",
             paste(sprintf("%s (%s)", failed$engine, failed$reason), collapse = "; "),
             ". The other engines' results are written; see ", path, ".", call. = FALSE)
    }
    if (!any(tab$status == "ok")) {
        stop("No integration was performed: every engine was skipped (",
             paste(sprintf("%s: %s", tab$engine, tab$reason), collapse = "; "),
             "). See ", path, ".", call. = FALSE)
    }
    path
}
