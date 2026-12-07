#' Ensure a directory exists
#'
#' @param dir Character path.
#' @return The path (invisibly).
ensure_dir <- function(dir) {
    if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    invisible(dir)
}

#' Resolve a path relative to the project root
#'
#' @param config Config object with `project$dir`.
#' @param ... Path components.
#' @return Absolute path.
resolve_project_path <- function(config, ...) {
    root <- config$project$dir %||% stop("config$project$dir is missing.")
    file.path(root, ...)
}

#' Resolve a path relative to the 'raw' data directory.
#' If rel_path is already an absolute path that exists, it is returned as-is.
#' This allows the wizard to supply full Dropbox/network paths without needing
#' to copy files into the project data folder first.
resolve_raw_path <- function(config, rel_path) {
    # Only absolute paths short-circuit: a relative path that happens to exist
    # under the working directory must still resolve under the raw data folder.
    if (!is.null(rel_path) && nzchar(rel_path) &&
        grepl("^(/|\\\\|[A-Za-z]:)", rel_path) && file.exists(rel_path)) {
        return(normalizePath(rel_path, mustWork = FALSE))
    }
    base <- config$paths$raw %||% "data"
    candidate <- resolve_project_path(config, base, rel_path)
    if (file.exists(candidate)) return(candidate)

    root      <- config$project$dir %||% "."
    data_root <- file.path(root, "data")

    # Fallback 1: case-insensitive project folder name.
    # Handles files uploaded before the server started lowercasing names
    # (e.g. "Project_1" folder exists but YAML says "project_1").
    base_parts <- strsplit(base, "[/\\\\]")[[1]]
    if (dir.exists(data_root) && length(base_parts) >= 2) {
        proj_folder <- base_parts[2]
        actual_dirs <- list.dirs(data_root, recursive = FALSE, full.names = FALSE)
        match_i <- which(tolower(actual_dirs) == tolower(proj_folder))
        if (length(match_i) == 1) {
            alt_base <- paste(c(base_parts[1], actual_dirs[match_i],
                                base_parts[-c(1, 2)]), collapse = "/")
            alt_candidate <- resolve_project_path(config, alt_base, rel_path)
            if (file.exists(alt_candidate)) {
                message("resolve_raw_path: case-insensitive folder match '",
                        actual_dirs[match_i], "' for '", proj_folder, "'")
                return(alt_candidate)
            }

            # Fallback 2: file was uploaded flat (no mode/ subdirectory).
            # e.g. "data/Project_1/metadata.csv" instead of
            #      "data/project_1/metabolomics/metadata.csv"
            rel_parts <- strsplit(rel_path, "[/\\\\]")[[1]]
            if (length(rel_parts) >= 2) {
                flat_rel <- paste(rel_parts[-1], collapse = "/")
                flat_candidate <- resolve_project_path(
                    config,
                    paste(c(base_parts[1], actual_dirs[match_i]), collapse = "/"),
                    flat_rel
                )
                if (file.exists(flat_candidate)) {
                    message("resolve_raw_path: found flat upload '",
                            basename(flat_candidate), "' (no mode subdir)")
                    return(flat_candidate)
                }
            }
        }
    }
    candidate
}

#' Resolve a user-supplied input path (absolute, or relative to raw/)
#'
#' Locates an input file the same way the data files are located: an absolute
#' path is returned unchanged, while a relative path is resolved against the raw
#' data directory (\code{config$paths$raw} under \code{project$dir}). "Absolute"
#' covers Unix (\code{/...}), home (\code{~/...}), Windows drive
#' (\code{C:/...}, \code{C:\\...}) and UNC (\code{\\\\host\\share}) paths, so a
#' config authored on either OS behaves the same. Accepts a vector (each element
#' resolved independently) and returns \code{NULL} for \code{NULL} input, so it
#' can wrap optional keys like \code{gmt_file} / \code{mapping_file} directly.
#'
#' @param config Config object with \code{project$dir} (and optional \code{paths$raw}).
#' @param path Character path(s), or NULL.
#' @return Resolved path(s) as a character vector, or NULL.
resolve_input_path <- function(config, path) {
    if (is.null(path)) return(NULL)
    path <- unlist(path, use.names = FALSE)
    if (length(path) == 0) return(path)
    vapply(path, function(p) {
        if (is.na(p) || !nzchar(p)) return(p)
        # Absolute if it starts with a drive letter ("C:"), or with /, ~ or \.
        if (grepl("^([A-Za-z]:|[/~\\\\])", p)) p else resolve_raw_path(config, p)
    }, character(1), USE.NAMES = FALSE)
}

#' Resolve a path relative to the 'outputs' directory
resolve_out_path <- function(config, rel_path = "") {
    base <- config$paths$out %||% "outputs"
    resolve_project_path(config, base, rel_path)
}

#' Build output root directory for a specific project run
get_run_out_dir <- function(config) {
    proj <- config$project$name %||% "Project"
    round <- config$project$analysis_round %||% "Analysis"
    resolve_out_path(config, sprintf("Results_%s_%s", proj, round))
}

#' Get the run name: the run directory name without its `Results_` prefix
#'
#' Derived from \code{get_run_out_dir()} so the name always matches the run
#' directory (\code{Results_<project name>_<analysis round>}). Only the single
#' prefix that \code{get_run_out_dir()} adds is removed.
#'
#' @param config Config object (uses \code{project$name}, \code{project$analysis_round}
#'   and \code{project$dir}).
#' @return A character scalar, e.g. \code{"Noam_Ziv_A07"}.
get_run_name <- function(config) {
    sub("^Results_", "", basename(get_run_out_dir(config)))
}

#' Get output directory for a specific omics mode
get_mode_out_dir <- function(out_dir, mode) {
    stopifnot(is.character(out_dir), length(out_dir) == 1)
    stopifnot(is.character(mode), length(mode) == 1)
    file.path(out_dir, mode)
}

#' Create legacy-style output folder structure for a run
create_legacy_output_dirs <- function(out_dir, create = TRUE) {
    stopifnot(is.character(out_dir), length(out_dir) == 1)

    dirs <- list(
        datasets         = file.path(out_dir, "Datasets"),
        diagnostic_plots = file.path(out_dir, "Diagnostic_plots"),
        clustering       = file.path(out_dir, "Clustering"),
        enrichment       = file.path(out_dir, "Enrichment")
    )

    if (isTRUE(create)) {
        for (d in unique(unname(dirs))) ensure_dir(d)
    }

    dirs
}

# Helper for defaults (needed here for %||% usage in resolve_*)
`%||%` <- function(x, y) {
    if (is.null(x)) y else x
}
