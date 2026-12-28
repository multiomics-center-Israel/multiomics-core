#' Engine inputs in bundle mode (MVP WP4a)
#'
#' The union-sample MAE from WP3 keeps each bundle's own sample IDs, linked to
#' canonical IDs by its sampleMap. The integration engines expect every assay to
#' share one column set, in one order. These helpers build that view per
#' engine -- the union of canonical samples for MOFA2, the complete cases for
#' DIABLO and SNF -- and check whether an engine can run on it. Nothing here
#' imputes a value: a sample an omics did not measure stays NA.
#'
#' @name engine_inputs
NULL

# Package each engine needs, and the subdirectory of integration/ it writes to
# (the legacy directory names, which the report also reads).
.ENGINE_PKG <- c(MOFA2 = "MOFA2", DIABLO = "mixOmics", SNF = "SNFtool")
.ENGINE_DIR <- c(MOFA2 = "mofa", DIABLO = "diablo", SNF = "snf")

# Fewest samples an engine is run on (the legacy MAE's own floor).
.ENGINE_MIN_SAMPLES <- 3L


#' Align an MAE's assays on canonical sample IDs
#'
#' Renames each assay's columns to their canonical (primary) IDs through the
#' sampleMap and puts every assay on the same columns, in colData order.
#' \code{"union"} keeps every canonical sample measured by at least one assay
#' and leaves a sample an assay did not measure as NA; \code{"complete"} keeps
#' only the samples every assay measured.
#'
#' @param mae MultiAssayExperiment whose assays hold an \code{expr} matrix.
#' @param samples \code{"union"} or \code{"complete"}.
#' @return A MultiAssayExperiment whose assays share their column names (so its
#'   sampleMap is the identity), with \code{metadata(.)$alignment}: rule,
#'   n_union, n_used, n_excluded and per-assay n_observed.
align_mae_samples <- function(mae, samples = c("union", "complete")) {
    samples <- match.arg(samples)
    sm <- as.data.frame(MultiAssayExperiment::sampleMap(mae), stringsAsFactors = FALSE)
    cd <- MultiAssayExperiment::colData(mae)
    assays <- names(MultiAssayExperiment::experiments(mae))

    observed <- lapply(stats::setNames(assays, assays), function(a) {
        unique(as.character(sm$primary[sm$assay == a]))
    })
    union_ids <- rownames(cd)[rownames(cd) %in% unlist(observed)]
    keep <- if (samples == "union") union_ids else
        union_ids[union_ids %in% Reduce(intersect, observed)]

    se_list <- lapply(stats::setNames(assays, assays), function(a) {
        se <- mae[[a]]
        x <- SummarizedExperiment::assay(se, "expr")
        s <- sm[sm$assay == a, , drop = FALSE]
        primary <- as.character(s$primary[match(colnames(x), s$colname)])
        if (anyNA(primary) || anyDuplicated(primary)) {
            stop("Assay '", a, "': its columns do not map one-to-one to canonical ",
                 "samples through the sampleMap.", call. = FALSE)
        }
        out <- matrix(NA_real_, nrow(x), length(keep), dimnames = list(rownames(x), keep))
        hit <- match(keep, primary)
        out[, !is.na(hit)] <- x[, hit[!is.na(hit)], drop = FALSE]
        SummarizedExperiment::SummarizedExperiment(
            assays = list(expr = out), rowData = SummarizedExperiment::rowData(se))
    })

    MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(se_list),
        colData = cd[keep, , drop = FALSE],
        metadata = list(alignment = list(
            rule = samples,
            n_union = length(union_ids),
            n_used = length(keep),
            n_excluded = length(union_ids) - length(keep),
            n_observed = vapply(observed, length, integer(1)))))
}


#' Condition of each canonical sample
#'
#' @param mae MultiAssayExperiment.
#' @param config Full config object, for the condition column.
#' @return Named character vector, condition by canonical sample ID; NULL when
#'   colData lacks the condition column.
multiomics_sample_conditions <- function(mae, config) {
    cd <- MultiAssayExperiment::colData(mae)
    condition_col <- resolve_multiomics_condition_column(config)
    if (!condition_col %in% colnames(cd)) return(NULL)
    stats::setNames(as.character(cd[[condition_col]]), rownames(cd))
}


#' One colour per biological condition, shared by the engines' plots
#'
#' Depends only on the set of condition names, sorted in the C locale, so
#' neither the sample order nor the machine's locale moves a colour. In bundle
#' mode it is built from the MAE holding every canonical sample, before an
#' engine drops any: a condition missing from one engine's samples must not
#' shift the colours of the others.
#'
#' @param mae MultiAssayExperiment.
#' @param config Full config object, for the condition column.
#' @return Named character vector, colour by condition; NULL when there is no
#'   condition to colour by.
multiomics_condition_colors <- function(mae, config) {
    conditions <- unique(stats::na.omit(multiomics_sample_conditions(mae, config)))
    if (length(conditions) == 0) return(NULL)
    conditions <- sort(conditions, method = "radix")
    stats::setNames(scales::hue_pal()(length(conditions)), conditions)
}


#' Room a set of labels needs, in inches
#'
#' An estimate from the character count (0.7 em per character, the average
#' capital of a proportional font), so that an image can be sized before its
#' graphics device is open.
#'
#' @param labels Character vector.
#' @param fontsize Font size in points.
#' @return Width of the longest label in inches.
label_width_inches <- function(labels, fontsize) {
    max(nchar(labels), 0) * 0.7 * fontsize / 72
}


#' Draw a ComplexHeatmap into a PNG, leaving other graphics devices alone
#'
#' While a heatmap is built and drawn, ComplexHeatmap opens throwaway devices
#' and afterwards goes back to the device numbered just below, not to the one
#' it came from. With a gap in the numbers of the open devices, that is another
#' plot's device: it is drawn on and closed, and the PNG stays open. Filling
#' the gaps first makes the PNG the highest device, so the one below a
#' throwaway device is the PNG.
#'
#' @param path PNG path.
#' @param width,height Size in inches.
#' @param res Resolution in dpi.
#' @param expr Code that builds and draws the heatmap, evaluated once the
#'   device is open. An error is written into the image instead of being raised.
#' @return Invisibly, \code{path}.
draw_heatmap_png <- function(path, width, height, res, expr) {
    caller <- grDevices::dev.cur()
    opened <- integer(0)
    on.exit({
        for (d in rev(opened)) grDevices::dev.off(d)
        if (caller > 1) grDevices::dev.set(caller)
    })
    # Device numbers start at 2; a new device takes the lowest free one.
    while (length(grDevices::dev.list()) < max(grDevices::dev.list(), 1) - 1) {
        grDevices::pdf(NULL)
        opened <- c(opened, grDevices::dev.cur())
    }
    grDevices::png(path, width = width, height = height, units = "in", res = res)
    opened <- c(opened, grDevices::dev.cur())
    tryCatch(expr, error = function(e) {
        graphics::plot.new()
        graphics::text(0.5, 0.5, paste("Heatmap failed:", e$message), cex = 1.2)
    })
    invisible(path)
}


#' Usable MOFA2 views on the union of samples
#'
#' A feature is usable when it has at least \code{min_obs} observed values and a
#' non-zero variance among them; a view is usable when it keeps at least one
#' usable feature and at least \code{min_obs} samples with an observed value.
#' Unusable features and views are dropped and counted, then samples observed
#' in no remaining view. Missing values stay NA.
#'
#' The usable views must also be connected through shared samples: two views
#' are linked when at least \code{min_obs} samples are observed in both, and
#' every view must be reachable from every other. Views that share no samples
#' put nothing in common for a factor to explain, so MOFA2 is not run on them.
#'
#' @param mae Union-aligned MAE (from \code{align_mae_samples(, "union")}).
#' @param min_obs Fewest observed values per feature and observed samples per
#'   view.
#' @return List: \code{mae} (the usable part), \code{views} (data frame: view,
#'   n_features, n_features_usable, n_samples_observed, n_samples_missing,
#'   used) and \code{problems} (character; empty when MOFA2 can run).
prepare_mofa_views <- function(mae, min_obs = .ENGINE_MIN_SAMPLES) {
    assays <- names(MultiAssayExperiment::experiments(mae))
    rows <- list()
    usable <- list()
    for (a in assays) {
        x <- SummarizedExperiment::assay(mae[[a]], "expr")
        n_obs <- rowSums(!is.na(x))
        v <- suppressWarnings(apply(x, 1, stats::var, na.rm = TRUE))
        ok_feat <- n_obs >= min_obs & is.finite(v) & v > 0
        n_samples_obs <- sum(colSums(!is.na(x[ok_feat, , drop = FALSE])) > 0)
        used <- sum(ok_feat) >= 1 && n_samples_obs >= min_obs
        if (used) usable[[a]] <- rownames(x)[ok_feat]
        rows[[a]] <- data.frame(view = a, n_features = nrow(x),
                                n_features_usable = sum(ok_feat),
                                n_samples_observed = n_samples_obs,
                                n_samples_missing = ncol(x) - n_samples_obs,
                                used = used, stringsAsFactors = FALSE)
    }
    views <- do.call(rbind, rows)
    rownames(views) <- NULL

    problems <- character(0)
    if (length(usable) < 2) {
        problems <- c(problems, sprintf(
            "fewer than 2 usable views (a view needs a feature with >= %d observed values and non-zero variance, and >= %d observed samples): %s",
            min_obs, min_obs,
            paste(sprintf("%s %d/%d features, %d samples", views$view, views$n_features_usable,
                          views$n_features, views$n_samples_observed), collapse = "; ")))
        return(list(mae = mae, views = views, problems = problems))
    }

    out <- mae[, , names(usable)]
    for (a in names(usable)) out[[a]] <- out[[a]][usable[[a]], ]
    seen <- Reduce(`|`, lapply(names(usable), function(a) {
        colSums(!is.na(SummarizedExperiment::assay(out[[a]], "expr"))) > 0
    }))
    out <- out[, seen]
    if (sum(seen) < min_obs) {
        problems <- c(problems, sprintf("%d samples observed in the usable views (need >= %d)",
                                        sum(seen), min_obs))
    }
    observed <- lapply(stats::setNames(names(usable), names(usable)), function(a) {
        x <- SummarizedExperiment::assay(out[[a]], "expr")
        colnames(x)[colSums(!is.na(x)) > 0]
    })
    groups <- .connected_views(observed, min_obs)
    if (length(groups) > 1) {
        problems <- c(problems, sprintf(
            "the usable views are not connected through shared samples (views are linked when >= %d samples are observed in both): %s",
            min_obs, paste(vapply(groups, paste, character(1), collapse = "+"), collapse = " | ")))
    }
    list(mae = out, views = views, problems = problems)
}


#' Group views that are connected through shared observed samples
#'
#' @param observed Named list: view -> IDs of its observed samples.
#' @param min_shared Fewest shared samples that link two views.
#' @return List of character vectors, one per connected group of views.
.connected_views <- function(observed, min_shared) {
    linked <- function(a, b) length(intersect(observed[[a]], observed[[b]])) >= min_shared
    left <- names(observed)
    groups <- list()
    while (length(left) > 0) {
        grp <- left[1]
        repeat {
            add <- Filter(function(b) any(vapply(grp, linked, logical(1), b = b)),
                          setdiff(left, grp))
            if (length(add) == 0) break
            grp <- c(grp, add)
        }
        groups[[length(groups) + 1]] <- grp
        left <- setdiff(left, grp)
    }
    groups
}


#' Drop features with a missing value across the samples an engine uses
#'
#' DIABLO and SNF need complete data and nothing is imputed: a feature not
#' measured in every one of the complete-case samples is dropped and counted,
#' never filled. No sample is removed. Run before constant-feature filtering
#' and variance selection, so such a feature cannot take a selection slot.
#'
#' @param mae Complete-case MAE (from \code{align_mae_samples(, "complete")}).
#' @return List: \code{mae} and \code{n_missing} (named integer per view).
drop_incomplete_features <- function(mae) {
    assays <- names(MultiAssayExperiment::experiments(mae))
    n_missing <- stats::setNames(integer(length(assays)), assays)
    for (a in assays) {
        x <- SummarizedExperiment::assay(mae[[a]], "expr")
        if (nrow(x) == 0) next
        keep <- rowSums(is.na(x)) == 0
        n_missing[[a]] <- sum(!keep)
        if (any(!keep)) mae[[a]] <- mae[[a]][keep, ]
    }
    list(mae = mae, n_missing = n_missing)
}


#' Drop features that are constant across the samples an engine uses
#'
#' DIABLO and SNF scale each feature; a constant one becomes NaN and breaks
#' the whole run. The variance selection upstream (shared with the legacy
#' route, so left as it is) can keep such features when fewer features vary
#' than \code{top_n}. They carry no information, so they are dropped here and
#' counted; a view left with none is then reported by
#' \code{engine_input_problems()}.
#'
#' @param mae Complete-case MAE (from \code{align_mae_samples(, "complete")}).
#' @return List: \code{mae} and \code{n_constant} (named integer per view).
drop_constant_features <- function(mae) {
    assays <- names(MultiAssayExperiment::experiments(mae))
    n_constant <- stats::setNames(integer(length(assays)), assays)
    for (a in assays) {
        x <- SummarizedExperiment::assay(mae[[a]], "expr")
        if (nrow(x) == 0) next
        v <- suppressWarnings(apply(x, 1, stats::var, na.rm = TRUE))
        keep <- is.finite(v) & v > 0
        n_constant[[a]] <- sum(!keep)
        if (any(!keep)) mae[[a]] <- mae[[a]][keep, ]
    }
    list(mae = mae, n_constant = n_constant)
}


#' Why DIABLO or SNF cannot run on complete-case inputs
#'
#' Both need every sample in every block and no missing value; nothing is
#' imputed. DIABLO also needs an outcome: the condition column in colData,
#' without NA, with at least two classes.
#'
#' @param engine \code{"DIABLO"} or \code{"SNF"}.
#' @param mae Complete-case MAE (from \code{align_mae_samples(, "complete")}).
#' @param condition_col Outcome column (DIABLO).
#' @param n_clusters SNF's cluster count; it must be below the number of
#'   samples, or the clustering and silhouette cannot be computed.
#' @return Character vector of problems; empty when the engine can run.
engine_input_problems <- function(engine, mae, condition_col = "condition", n_clusters = 2) {
    ex <- MultiAssayExperiment::experiments(mae)
    problems <- character(0)
    if (length(ex) < 2) problems <- c(problems, "fewer than 2 omics layers")
    n_feat <- vapply(ex, nrow, integer(1))
    if (any(n_feat == 0)) {
        problems <- c(problems, paste0("no selected features in: ",
                                       paste(names(ex)[n_feat == 0], collapse = ", ")))
    }
    n <- nrow(MultiAssayExperiment::colData(mae))
    if (n < .ENGINE_MIN_SAMPLES) {
        problems <- c(problems, sprintf("%d samples measured in every omics (need >= %d)",
                                        n, .ENGINE_MIN_SAMPLES))
    }
    n_na <- vapply(ex, function(se) sum(is.na(SummarizedExperiment::assay(se, "expr"))),
                   integer(1))
    if (any(n_na > 0)) {
        problems <- c(problems, paste0(
            "missing values in the complete-case matrices (",
            paste(sprintf("%s: %d", names(n_na)[n_na > 0], n_na[n_na > 0]), collapse = ", "),
            "); ", engine, " is run on complete data only and nothing is imputed"))
    }
    if (engine == "SNF" && n >= .ENGINE_MIN_SAMPLES && n_clusters >= n) {
        problems <- c(problems, sprintf(
            "SNF n_clusters = %s needs more than %s samples measured in every omics (have %d)",
            n_clusters, n_clusters, n))
    }
    if (engine == "DIABLO") {
        cd <- MultiAssayExperiment::colData(mae)
        if (!condition_col %in% colnames(cd)) {
            problems <- c(problems, paste0("condition column '", condition_col,
                                           "' is not in the sample metadata"))
        } else {
            y <- as.character(cd[[condition_col]])
            if (anyNA(y) || any(!nzchar(y))) {
                problems <- c(problems, sprintf("condition '%s' is missing for %d sample(s)",
                                                condition_col, sum(is.na(y) | !nzchar(y))))
            }
            if (length(unique(y[!is.na(y) & nzchar(y)])) < 2) {
                problems <- c(problems, sprintf("condition '%s' has fewer than 2 classes",
                                                condition_col))
            }
        }
    }
    problems
}


#' Whether an engine's software is available
#'
#' The engine's R package; for MOFA2 also its Python backend
#' (\code{mofa_backend()}).
#'
#' @param engine \code{"MOFA2"}, \code{"DIABLO"} or \code{"SNF"}.
#' @param pkg_available Function(package name) -> TRUE/FALSE.
#' @return NULL when available, else the reason.
engine_dependency_problem <- function(engine, pkg_available) {
    pkg <- .ENGINE_PKG[[engine]]
    if (!pkg_available(pkg)) return(paste0("package '", pkg, "' is not installed"))
    if (engine == "MOFA2") return(mofa_backend(pkg_available)$problem)
    NULL
}


# Oldest mofapy2 verified to train and save the HDF5 model (0.7.3 failed
# writing it).
.MOFAPY2_MIN <- "0.7.5"

#' MOFA2's Python backend for bundle mode
#'
#' Bundle mode trains through reticulate only, with an explicitly configured
#' Python (\code{RETICULATE_PYTHON}, or \code{RETICULATE_PYTHON_ENV}) holding
#' mofapy2 >= 0.7.5. Without one, Python is never started -- so reticulate
#' cannot provision a managed environment -- and basilisk is never used.
#' Setup: \code{R/domain/multiomics/README.md}.
#'
#' @param pkg_available Function(package name) -> TRUE/FALSE.
#' @return List: \code{problem} (NULL when usable, else the reason) and
#'   \code{description} (Python and mofapy2 versions).
mofa_backend <- function(pkg_available) {
    if (!pkg_available("reticulate")) {
        return(list(problem = "package 'reticulate' is not installed"))
    }
    cfg <- .mofa_configured_python()
    if (is.null(cfg)) {
        return(list(problem = paste0(
            "no Python configured for MOFA2: set RETICULATE_PYTHON to an environment with ",
            "mofapy2 >= ", .MOFAPY2_MIN, " (bundle mode never provisions Python or falls back ",
            "to basilisk)")))
    }
    if (!cfg$exists) {
        return(list(problem = paste0(cfg$variable, " points to a path that does not exist")))
    }
    info <- tryCatch(.mofa_python_info(), error = function(e) conditionMessage(e))
    if (is.character(info)) {
        return(list(problem = paste0("the configured Python could not be started: ", info)))
    }
    if (is.na(info$mofapy2)) {
        return(list(problem = "mofapy2 is not installed in the configured Python"))
    }
    if (utils::compareVersion(info$mofapy2, .MOFAPY2_MIN) < 0) {
        return(list(problem = paste0("mofapy2 ", info$mofapy2, " found; >= ", .MOFAPY2_MIN,
                                     " required (earlier versions fail to save the HDF5 model)")))
    }
    list(problem = NULL,
         description = paste0("Python ", info$python, ", mofapy2 ", info$mofapy2, " via reticulate"))
}

# Which interpreter the user configured, without starting Python.
.mofa_configured_python <- function() {
    py <- Sys.getenv("RETICULATE_PYTHON", "")
    if (nzchar(py)) return(list(variable = "RETICULATE_PYTHON", exists = file.exists(py)))
    env <- Sys.getenv("RETICULATE_PYTHON_ENV", "")
    if (nzchar(env)) return(list(variable = "RETICULATE_PYTHON_ENV", exists = dir.exists(env)))
    NULL
}

# Starts the configured Python; mofapy2's installed version, or NA.
.mofa_python_info <- function() {
    has <- isTRUE(reticulate::py_module_available("mofapy2"))
    list(python = as.character(reticulate::py_config()$version),
         mofapy2 = if (has) {
             as.character(reticulate::import("importlib.metadata")$version("mofapy2"))
         } else NA_character_)
}

.engine_pkg_available <- function(pkg) requireNamespace(pkg, quietly = TRUE)
