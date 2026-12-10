#' Load pipeline configuration from YAML
load_config <- function(path = NULL) {
    if (!requireNamespace("yaml", quietly = TRUE)) {
        stop("Package 'yaml' is required.")
    }
    cfg <- yaml::read_yaml(path)
    cfg$.config_path <- normalizePath(path, mustWork = FALSE)
    cfg$.config_mtime <- file.info(path)$mtime
    cfg
}

#' Validate global pipeline configuration
validate_config <- function(config) {
    # Basic structure checks
    if (is.null(config$paths)) stop("config$paths is missing")
    if (is.null(config$modes)) stop("config$modes is missing")
    if (is.null(config$params)) stop("config$params is missing")

    validate_project_config(config$project)

    if (!is.null(config$modes$proteomics)) validate_proteomics_config(config$modes$proteomics)
    if (!is.null(config$modes$rna)) validate_rna_config(config$modes$rna)
    if (!is.null(config$modes$metabolomics)) validate_metabolomics_config(config$modes$metabolomics)
    if (!is.null(config$modes$multiomics)) {
        # validate_multiomics_config() applies defaults and returns the modified
        # section — capture the return value so defaults actually persist.
        config$modes$multiomics <- validate_multiomics_config(config$modes$multiomics)
    }
    if (!is.null(config$modes$de_integration)) {
        config$modes$de_integration <- validate_de_integration_config(config$modes$de_integration)
    }

    invisible(config)
}

#' Check that project.name and project.analysis_round can name the run folder
#'
#' Both values are pasted into the run folder \code{Results_<name>_<round>} by
#' \code{get_run_out_dir()}. A path separator there nests the run folder, which
#' truncates the run name (\code{get_run_name()} takes its \code{basename()})
#' and hides the omics bundles from \code{list_omics_bundles()}. The other
#' characters Windows forbids in a folder name would make the run fail there
#' only, so they are rejected on every OS, as are blank values and a round
#' ending in '.' or a space (it ends the folder name). Absent values are left
#' to the defaults in \code{get_run_out_dir()} ("Project", "Analysis").
#'
#' @param project The \code{config$project} list, or NULL.
#' @return \code{TRUE}, invisibly, when both values are acceptable.
validate_project_config <- function(project) {
    if (is.null(project)) return(invisible(TRUE))
    assert_named_list(project, "config$project")
    for (field in c("name", "analysis_round")) {
        value <- project[[field]]
        if (is.null(value)) next
        key <- paste0("config$project$", field)
        # YAML reads a round such as `analysis_round: 2` as a number.
        if (!(is.character(value) || is.numeric(value)) || length(value) != 1 || is.na(value)) {
            stop(key, " must be a single string or number.", call. = FALSE)
        }
        value <- as.character(value)
        # An empty value is not NULL, so it skips the defaults and later fails
        # the omics bundle's non-empty identity check, after the analysis ran.
        if (!nzchar(trimws(value))) {
            stop(key, " is empty. Give it a value, or remove the key to use the ",
                 "default ('", if (field == "name") "Project" else "Analysis", "').",
                 call. = FALSE)
        }
        # The round ends the folder name, and Windows drops a trailing '.' or
        # space from a folder name, so the run could not find its own folder.
        if (field == "analysis_round" && grepl("[. ]$", value)) {
            stop(key, " '", value, "' ends with '", substring(value, nchar(value)),
                 "'. It ends the run folder name 'Results_<name>_<round>', and ",
                 "Windows does not allow a folder name to end with '.' or a space. ",
                 "Remove the trailing character.", call. = FALSE)
        }
        bad <- unique(regmatches(value, gregexpr('[/\\\\:*?"<>|[:cntrl:]]', value,
                                                 perl = TRUE))[[1]])
        if (length(bad) > 0) {
            shown <- ifelse(grepl("[[:cntrl:]]", bad, perl = TRUE),
                            paste0("a control character (", encodeString(bad), ")"),
                            paste0("'", bad, "'"))
            stop(key, " contains ", paste(shown, collapse = ", "), ", which cannot ",
                 "appear in a folder name. project.name and project.analysis_round ",
                 "form the run folder 'Results_<name>_<round>', so neither may contain ",
                 "/ \\ : * ? \" < > | or control characters. Replace ",
                 if (length(bad) > 1) "them" else "it", " (for example with '_' or '-').",
                 call. = FALSE)
        }
    }
    invisible(TRUE)
}

# (Note: validate_proteomics_config and validate_rna_config are dispatch hooks
# that should be defined in their respective domain files or sourced gracefully.
# We assume they will be available in the environment.)

get_mode_cfg <- function(config, mode) {
    cfg <- config$modes[[mode]]
    if (is.null(cfg)) stop("Missing config$modes$", mode)
    cfg
}

#' Sample-filter rules for a mode, when sample filtering is enabled
#'
#' @param config Full pipeline config.
#' @param mode Mode key under `config$modes` (e.g. "rna", "proteomics").
#' @return The `sample_filter$rules` list, or NULL when the mode is absent,
#'   sample filtering is not enabled, or no rules are given.
get_sample_filter_rules <- function(config, mode) {
  cfg <- config$modes[[mode]]
  if (is.null(cfg)) {
    return(NULL)
  }
  sf <- cfg$sample_filter
  if (is.null(sf) || !isTRUE(sf$enabled)) {
    return(NULL)
  }
  sf$rules %||% NULL
}

#' Extract primary color column name from config
#'
#' Handles both scalar and array config formats for effects$color.
#' Returns NULL if color config is missing.
#'
#' @param cfg Mode config list (e.g., config$modes$proteomics)
#' @return Character string (column name) or NULL
get_color_config <- function(cfg) {
    color_config <- cfg$effects$color
    if (is.null(color_config)) {
        return(NULL)
    }
    as.character(color_config[[1]])
}

#' Resolve the canonical group column from a mode config.
#'
#' Walks the standard rnaseq fallback chain to determine which metadata column
#' identifies the experimental group used for filtering, DE summaries and
#' design-viability checks. Strict at every level: NULL, NA,
#' empty strings, and non-character values all fall through to the next
#' fallback. Only a length-1, non-NA, non-empty character scalar is accepted.
#'
#' Resolution order:
#' \enumerate{
#'   \item \code{cfg$filtering$group_col}
#'   \item \code{cfg$de_table$group_col}
#'   \item First element of \code{cfg$effects$color}
#'   \item Literal default \code{"Condition"}
#' }
#'
#' @param cfg Mode-level config list (e.g. \code{config$modes$rna}).
#' @return Single non-empty character string. Never \code{NULL}.
#'
#' @note This function is the canonical resolver going forward, but as of
#'   introduction it is NOT yet adopted at every call site. Several rnaseq,
#'   proteomics, and report-template files still inline divergent variants:
#'   the proteomics chain skips \code{filtering$group_col}; some sites use
#'   bare \code{effects$color} (vector) instead of the first element; some
#'   omit the terminal default. Migration is tracked in follow-up issues
#'   filed alongside this change. Do not assume every group-column lookup
#'   in the repo flows through this function.
#'
#' @examples
#' cfg <- list(filtering = list(group_col = "treatment"),
#'             effects   = list(color = c("batch", "treatment")))
#' resolve_group_col(cfg)  # "treatment"
#'
#' cfg <- list(effects = list(color = c("Group", "batch")))
#' resolve_group_col(cfg)  # "Group" (first element only)
#'
#' resolve_group_col(list())  # "Condition" (terminal default)
resolve_group_col <- function(cfg) {
    is_valid <- function(x) {
        is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
    }

    candidates <- list(
        cfg$filtering$group_col,
        cfg$de_table$group_col,
        if (!is.null(cfg$effects$color)) as.character(cfg$effects$color)[1] else NULL
    )

    for (cand in candidates) {
        if (is_valid(cand)) return(cand)
    }
    "Condition"
}

#' Write execution info (snapshot)
write_execution_info <- function(config, run_dir, config_path = NULL, manifest_df = NULL, targets_file = NULL) {
    exec_dir <- file.path(run_dir, "execution_info")
    dir.create(exec_dir, recursive = TRUE, showWarnings = FALSE)

    written_files <- character(0)

    yaml::write_yaml(config, file.path(exec_dir, "config_used.yaml"))
    written_files <- c(written_files, file.path(exec_dir, "config_used.yaml"))

    if (!is.null(config_path)) {
        tryCatch(
            {
                writeLines(normalizePath(config_path, winslash = "/", mustWork = FALSE), file.path(exec_dir, "config_path.txt"))
                written_files <- c(written_files, file.path(exec_dir, "config_path.txt"))
            },
            error = function(e) warning("Could not write config_path.txt")
        )
    }

    # Timestamp
    writeLines(as.character(Sys.time()), file.path(exec_dir, "timestamp.txt"))

    # Session Info
    writeLines(capture.output(sessionInfo()), file.path(exec_dir, "sessionInfo.txt"))

    # _targets.R snapshot (copy actual file)
    if (!is.null(targets_file)) {
        tryCatch(
            {
                dest <- file.path(exec_dir, "_targets_used.R")
                file.copy(targets_file, dest, overwrite = TRUE)
                written_files <- c(written_files, dest)
            },
            error = function(e) warning("Could not copy _targets_used.R")
        )
    }

    # Pipeline definition file snapshots (copy actual files)
    tryCatch(
        {
            pipeline_files <- sort(list.files(
                "R/pipeline",
                pattern = "\\.R$",
                full.names = TRUE,
                recursive = TRUE
            ))
            if (length(pipeline_files) > 0) {
                pipe_dest_dir <- file.path(exec_dir, "pipeline_files_used")
                dir.create(pipe_dest_dir, recursive = TRUE, showWarnings = FALSE)
                for (pf in pipeline_files) {
                    file.copy(pf, file.path(pipe_dest_dir, basename(pf)), overwrite = TRUE)
                }
                written_files <- c(written_files, file.path(pipe_dest_dir, basename(pipeline_files)))
            }
        },
        error = function(e) warning("Could not copy pipeline files")
    )

    written_files <- c(written_files, write_contrasts_used(config, exec_dir))

    # Git commit hash
    tryCatch(
        {
            commit_hash <- system("git rev-parse HEAD", intern = TRUE)
            if (length(commit_hash) > 0 && nchar(commit_hash[1]) > 0) {
                writeLines(commit_hash[1], file.path(exec_dir, "git_commit.txt"))
                written_files <- c(written_files, file.path(exec_dir, "git_commit.txt"))
            }
        },
        error = function(e) warning("Could not write git_commit.txt")
    )

    written_files
}

#' Snapshot each mode's contrasts file into execution_info
#'
#' \code{config_used.yaml} records only the path of \code{files$contrasts}, so a
#' results folder that leaves the machine (zipped, uploaded) loses which groups
#' each contrast compares: contrast names are free text, and only the file's
#' Factor / Numerator / Denominator columns say what the arms are. This copies
#' the file verbatim, as the snapshot of the run's inputs it is, to
#' \code{contrasts_used_<mode>.<ext>}. One file per mode, because a multi-mode
#' config gives each mode its own contrasts.
#'
#' A mode without \code{files$contrasts}, or whose file is missing, is skipped
#' with a warning for the missing case: the snapshot must never fail a run.
#'
#' @param config Full pipeline config.
#' @param exec_dir The run's \code{execution_info} directory (must exist).
#' @return Character vector of the files written (possibly empty).
#' @examples
#' \dontrun{
#' write_contrasts_used(config, file.path(run_dir, "execution_info"))
#' # -> ".../execution_info/contrasts_used_proteomics.csv"
#' }
write_contrasts_used <- function(config, exec_dir) {
    written <- character(0)
    for (mode in names(config$modes)) {
        rel <- config$modes[[mode]]$files$contrasts
        if (!is.character(rel) || length(rel) != 1L || is.na(rel) || !nzchar(rel)) next
        src <- resolve_input_path(config, rel)
        if (!file.exists(src)) {
            warning("[execution_info] contrasts file for mode '", mode,
                    "' not found, not snapshotted: ", src, call. = FALSE)
            next
        }
        ext <- tolower(tools::file_ext(src))
        dest <- file.path(exec_dir, paste0("contrasts_used_", mode,
                                           if (nzchar(ext)) paste0(".", ext) else ""))
        if (isTRUE(file.copy(src, dest, overwrite = TRUE))) written <- c(written, dest)
    }
    written
}

# Helper for %||%
`%||%` <- function(x, y) {
    if (is.null(x)) y else x
}
