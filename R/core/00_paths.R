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
    if (!is.null(rel_path) && nzchar(rel_path) && file.exists(rel_path)) {
        return(normalizePath(rel_path, mustWork = FALSE))
    }
    base <- config$paths$raw %||% "data"
    candidate <- resolve_project_path(config, base, rel_path)
    if (file.exists(candidate)) return(candidate)

    root      <- config$project$dir %||% "."
    data_root <- file.path(root, "data")

    # Fallback 1: case-insensitive project folder name.
    # Handles files uploaded before the server started lowercasing names
    # (e.g. "Nile_1" folder exists but YAML says "nile_1").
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
            # e.g. "data/Nile_1/metadata - Nile.csv" instead of
            #      "data/nile_1/metabolomics/metadata - Nile.csv"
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
        enrichment       = file.path(out_dir, "Enrichment"),
        gsea_enrichment  = file.path(out_dir, "GSEA_enrichment")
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
