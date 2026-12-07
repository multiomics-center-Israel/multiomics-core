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
    if (!is.null(config$modes$metabolomics)) {
        validate_metabolomics_config(config$modes$metabolomics)
        # gmt_file: "auto" -> KEGG compound GMT of the organism (13_gmt_utils.R)
        if (exists("resolve_auto_gmt_config", mode = "function"))
            config <- resolve_auto_gmt_config(config)
    }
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

#' Extract primary color column name from config
#'
#' Handles both scalar and array config formats for effects$color.
#' Return n visually distinct, non-white colors from a base palette.
#'
#' When n exceeds the palette length, colors are interpolated via
#' colorRampPalette so no group ever receives NA or white.
#'
#' @param n      Number of colors needed.
#' @param base   Starting palette (character vector of hex colors).
#' @return Character vector of length n, guaranteed non-NA and non-white.
safe_palette <- function(n, base = c(
    "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
    "#A65628", "#F781BF", "#8DD3C7", "#BEBADA", "#FB8072",
    "#80B1D3", "#FDB462", "#B3DE69", "#FCCDE5", "#BC80BD",
    "#CCEBC5", "#FFED6F", "#1B9E77", "#D95F02", "#7570B3"
)) {
    if (n <= 0) return(character(0))
    if (n <= length(base)) return(base[seq_len(n)])
    grDevices::colorRampPalette(base)(n)
}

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
#' identifies the experimental group used for filtering, DE summaries,
#' commentary, and design-viability checks. Strict at every level: NULL, NA,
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

#' Copy the input files a run reads into its output folder (2026-12-07)
#'
#' For every metabolomics / lipidomics / proteomics / rna mode in the config,
#' copies files$data and files$metadata, as they are at the start of the run,
#' to <run_dir>/input_used/<mode>/, and the mummichog signal exports
#' (enrichment$mummichog$signal_files + everything in signal_dir) to
#' <run_dir>/input_used/<mode>/mummichog_signals/, and writes <run_dir>/input_used/checksums.tsv
#' (mode, role, original path, copied file, bytes, md5). The output folder then
#' holds the raw (pre-normalisation) values and the sample sheet the results
#' came from, so it is a complete, self-contained record of the run (the BCF
#' Data Hub ingests it from there). Never fails the run: a file that cannot be
#' found or copied is listed in checksums.tsv with a note, and a warning is given.
snapshot_input_files <- function(config, run_dir) {
    snap_dir <- file.path(run_dir, "input_used")
    dir.create(snap_dir, recursive = TRUE, showWarnings = FALSE)
    rows <- list()
    written <- character(0)
    for (m in names(config$modes)) {
        files <- config$modes[[m]]$files
        if (is.null(files)) next
        # (role, configured path, sub-folder under input_used/<mode>/)
        todo <- list()
        for (role in c("data", "metadata")) {
            rel <- files[[role]]
            if (is.null(rel) || !nzchar(as.character(rel)[1])) next
            todo[[length(todo) + 1]] <- list(role = role, rel = as.character(rel)[1], sub = "")
        }
        # Mummichog signal exports (Compound Discoverer Level 1-5 files). Every
        # configured file is kept, and every file in signal_dir -- including the
        # "All Candidates" exports the mummichog module itself skips.
        mcfg <- config$modes[[m]]$enrichment$mummichog
        if (!is.null(mcfg)) {
            sf <- as.character(unlist(mcfg$signal_files %||% character(0)))
            sd <- mcfg$signal_dir
            if (!is.null(sd) && length(sd) && nzchar(as.character(sd)[1])) {
                sd <- as.character(sd)[1]
                d <- if (dir.exists(sd)) sd else tryCatch(resolve_raw_path(config, sd), error = function(e) sd)
                if (dir.exists(d))
                    sf <- c(sf, list.files(d, pattern = "\\.(xlsx|xls|csv|tsv|txt)$",
                                           full.names = TRUE, ignore.case = TRUE))
            }
            sf <- unique(sf[!is.na(sf) & nzchar(trimws(sf))])
            for (f in sf)
                todo[[length(todo) + 1]] <- list(role = "mummichog_signal", rel = f, sub = "mummichog_signals")
        }
        for (item in todo) {
            role <- item$role
            rel  <- item$rel
            src <- tryCatch(resolve_raw_path(config, rel), error = function(e) rel)
            if (is.null(src) || !file.exists(src)) src <- rel
            note <- ""
            dest_rel <- NA_character_
            bytes <- NA_real_
            md5 <- NA_character_
            if (!file.exists(src)) {
                note <- "not found"
                warning(sprintf("input_used: %s %s not found: %s", m, role, rel))
            } else {
                rel_dir <- if (nzchar(item$sub)) file.path(m, item$sub) else m
                mode_dir <- file.path(snap_dir, rel_dir)
                dir.create(mode_dir, recursive = TRUE, showWarnings = FALSE)
                dest <- file.path(mode_dir, basename(src))
                ok <- tryCatch(file.copy(src, dest, overwrite = TRUE, copy.date = TRUE),
                               error = function(e) FALSE)
                if (isTRUE(ok)) {
                    dest_rel <- file.path(rel_dir, basename(src))
                    bytes <- file.size(dest)
                    md5 <- unname(tools::md5sum(dest))
                    written <- c(written, dest)
                } else {
                    note <- "copy failed"
                    warning(sprintf("input_used: could not copy %s %s: %s", m, role, src))
                }
            }
            rows[[length(rows) + 1]] <- data.frame(
                mode = m, role = role,
                original_path = normalizePath(src, winslash = "/", mustWork = FALSE),
                copied_file = dest_rel, bytes = bytes, md5 = md5, note = note,
                stringsAsFactors = FALSE
            )
        }
    }
    manifest <- file.path(snap_dir, "checksums.tsv")
    tab <- if (length(rows)) do.call(rbind, rows) else data.frame(
        mode = character(0), role = character(0), original_path = character(0),
        copied_file = character(0), bytes = numeric(0), md5 = character(0),
        note = character(0), stringsAsFactors = FALSE)
    utils::write.table(tab, manifest, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    c(written, manifest)
}

# Helper for %||%
`%||%` <- function(x, y) {
    if (is.null(x)) y else x
}


# ==== Group colours (2026-11-14) =============================================
#' Fix one colour per experimental group for the whole run
#'
#' Reads the metadata of each lipidomics / metabolomics mode once, and stores a
#' complete name -> colour map in config$modes$<mode>$effects$colors (colours
#' the user configured are kept). Every plot that honours effects$colors by
#' NAME then shows a group in the same colour, including 2-group (per-contrast)
#' plots. QC pools / blanks are grey. See resolve_group_colors()
#' (R/core/18_report_shared.R). Never fails: on any problem the config is
#' returned unchanged.
assign_group_colors <- function(config, modes = c("lipidomics", "metabolomics")) {
    for (m in intersect(modes, names(config$modes))) {
        mc <- config$modes[[m]]
        res <- tryCatch({
            meta_rel <- mc$files$metadata
            if (is.null(meta_rel) || !nzchar(meta_rel)) stop("no metadata")
            f <- resolve_raw_path(config, meta_rel)
            if (!file.exists(f)) f <- meta_rel
            meta <- read_table_auto(f)
            cond_col <- mc$de$condition_column %||% as.character(unlist(mc$effects$color))[1]
            if (is.null(cond_col) || !cond_col %in% names(meta)) stop("no group column")
            g <- trimws(as.character(meta[[cond_col]]))
            qc_col <- intersect(c("is_QC", "isQC", "is_qc"), names(meta))
            is_q <- if (length(qc_col))
                toupper(trimws(as.character(meta[[qc_col[1]]]))) %in% c("TRUE", "T", "1", "YES")
            else rep(FALSE, length(g))
            # a level counts as QC only if ALL its samples are flagged QC
            qc_lv <- unique(g[is_q])
            qc_lv <- qc_lv[vapply(qc_lv, function(l) all(is_q[g == l]), logical(1))]
            lv <- sort(unique(g[!is.na(g) & nzchar(g)]))
            resolve_group_colors(lv, mc$effects$colors, qc_levels = qc_lv)
        }, error = function(e) NULL)
        if (length(res)) {
            config$modes[[m]]$effects$colors <- as.list(res)
            message(sprintf("%s: group colours fixed for %d group(s): %s", m, length(res),
                            paste(sprintf("%s=%s", names(res), res), collapse = ", ")))
        }
    }
    config
}
