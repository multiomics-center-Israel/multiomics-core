# R/domain/metabolomics/06c_mummichog_common.R
#
# Helpers every part of the mummichog stage shares: the error prefix, column
# and feature-id resolution, config value checks, and the regrouping of the
# stage's flat file list by contrast.
#
# The stage is the MetaboAnalyst-compatible R engine (06j-06o, run by 05d). The
# pinned python mummichog 2.7.0 engine that used to live in this file was
# removed; its result trees are recognised here only so that they are refused
# with an explanation instead of being read, mixed with current results, or
# silently skipped (see `.mmc_is_python_result()`).


# The git tag on the last commit that changed the removed python engine. A
# result made with it can be reproduced only by checking this tag out. A tag,
# not a commit SHA, so the reference survives a history rewrite.
.MMC_PYTHON_ENGINE_TAG <- "mummichog-python-engine-last"

#' Signal a mummichog wrapper error with a consistent prefix
#' @param ... Parts of the message, pasted together.
#' @return Never returns; raises an error.
#' @noRd
.mmc_stop <- function(...) stop(paste0("[mummichog] ", ...), call. = FALSE)

#' Where to read about the removed python engine, in one sentence
#'
#' Shared by every refusal that concerns the python engine (config, stage,
#' result reader), so they all point to the same commit and documentation.
#'
#' @return A single character scalar.
#' @noRd
.mmc_python_removed_note <- function() {
  paste0("The pinned python mummichog engine was removed from this pipeline; ",
         "results it produced can be reproduced only with git tag ",
         .MMC_PYTHON_ENGINE_TAG, " (or an earlier commit). The ",
         "pipeline never deletes them. See docs/mummichog.md, section ",
         "'The python engine was removed'.")
}

#' Is a file a result of the removed python mummichog engine?
#'
#' The python stage wrote each contrast's result tree under
#' `mummichog_pinned/<contrast>/v2/`, holding its `mcg_pathwayanalysis_*` and
#' `mcg_modularanalysis_*` tables. No file of the R engine matches either rule.
#'
#' @param paths Character vector of file paths.
#' @return Logical vector, TRUE where the path is a python engine result.
#' @noRd
.mmc_is_python_result <- function(paths) {
  norm <- gsub("\\\\", "/", as.character(paths))
  grepl("/mummichog_pinned/[^/]+/v2/", norm) |
    grepl("^mcg_(pathway|modular)analysis.*\\.tsv$", basename(norm))
}

#' Find the first matching column name in a data.frame
#'
#' Tries exact candidates first, then a case-insensitive regex fallback. Used to
#' locate messy m/z and retention-time columns (e.g. "m/z", "RT [min]").
#'
#' @param df         A data.frame.
#' @param candidates Character vector of exact column names to try, in order.
#' @param regex      Fallback regex matched case-insensitively against names.
#' @return The matched column name, or NULL if none matched.
#' @noRd
.mmc_find_col <- function(df, candidates, regex = NULL) {
  hit <- candidates[candidates %in% names(df)]
  if (length(hit) > 0) return(hit[[1]])
  if (!is.null(regex)) {
    idx <- grep(regex, names(df), ignore.case = TRUE)
    if (length(idx) > 0) return(names(df)[idx[1]])
  }
  NULL
}

#' Resolve the feature id of every row of a metabolomics feature table
#'
#' One rule for every consumer of the ids the mummichog stage works with: an
#' explicit `feature_id` column, else `Metabolite`, else the row names. The stage
#' (05d) gives these ids to the engine with each peak, and the evidence layer
#' (06f) keys the dataset's annotations by the same ids to join them back, so
#' both must resolve them the same way.
#'
#' @param row_data Feature annotation table (`pre$row_data`).
#' @return Vector of feature ids, one per row of `row_data`.
mmc_feature_ids <- function(row_data) {
  src <- mmc_feature_id_source(row_data)
  if (is.na(src)) rownames(row_data) else row_data[[src]]
}

#' Name the column the mummichog feature ids come from
#'
#' The single place the id precedence of `mmc_feature_ids()` is written down:
#' `feature_id`, else `Metabolite`, else the row names. Consumers that must
#' know *where* the ids came from (e.g. to avoid reading the id column back as
#' an annotation) ask this instead of re-deriving the order.
#'
#' @param row_data Feature annotation table (`pre$row_data`).
#' @return `"feature_id"` or `"Metabolite"`, or `NA_character_` when the ids
#'   are the row names.
mmc_feature_id_source <- function(row_data) {
  for (cl in c("feature_id", "Metabolite")) {
    if (cl %in% names(row_data)) return(cl)
  }
  NA_character_
}

#' Coerce a config flag to a single logical (TRUE/FALSE), or fail loudly
#'
#' NULL passes through (unset). Accepts a real logical scalar, 0/1, and the usual
#' boolean spellings (true/false, t/f, yes/no, on/off) — YAML normally yields a
#' logical, but a QUOTED value or a typo arrives as a string. Anything
#' unrecognised is a hard error rather than a silent default, so a bad
#' `force_primary_ion` can never quietly relax the primary-ion rule.
#'
#' @param x   The raw config value.
#' @param key Config key name, for the error message.
#' @return TRUE/FALSE, or NULL when `x` is NULL.
#' @noRd
.mmc_as_flag <- function(x, key = "value") {
  if (is.null(x)) return(NULL)
  if (is.logical(x) && length(x) == 1L && !is.na(x)) return(x)
  v <- tolower(trimws(as.character(x)))
  if (length(v) == 1L && !is.na(v)) {
    if (v %in% c("true", "t", "yes", "y", "on", "1"))  return(TRUE)
    if (v %in% c("false", "f", "no", "n", "off", "0")) return(FALSE)
  }
  .mmc_stop("'", key, "' must be true or false; got '",
            paste(as.character(x), collapse = ", "), "'.")
}

#' Validate a seed or count setting and return it as an integer
#'
#' Checked BEFORE any coercion: as.integer() would turn 1.5 into 1 and a
#' character "7" into 7 without a word, and a run would then claim a setting it
#' was never given. Negative values are refused.
#'
#' @param x   The value (a whole number, 0 to .Machine$integer.max).
#' @param key Name to quote in the error message.
#' @return `x` as a single integer.
#' @noRd
.mmc_as_seed <- function(x, key = "seed") {
  ok <- is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x) &&
    x == round(x) && x >= 0 && x <= .Machine$integer.max
  if (!ok) {
    .mmc_stop("'", key, "' must be a single whole number between 0 and ",
              .Machine$integer.max, "; got '",
              paste(format(x), collapse = ", "), "' (", class(x)[1], ").")
  }
  as.integer(x)
}


# ==== result readers ========================================================

#' Read per-contrast mummichog pathway tables from a flat file list
#'
#' The per-contrast stage writes each contrast's outputs under
#' `mummichog_pinned/<contrast>/metaboanalyst/` and tracks every file in one
#' flat `format = "file"` target. This regroups that flat list by contrast —
#' via `group_mummichog_files_by_contrast()`, which the evidence layer shares —
#' and reads each contrast's pathway table with `read_mummichog_ma_pathways()`
#' (06n), so the report can render one section per contrast without the stage
#' having to hold the tables in memory.
#'
#' A file list that holds results of the removed python engine stops with an
#' explanation: those results can no longer be read, and skipping them would
#' make a report that silently lacks the contrasts they cover.
#'
#' @param files Character vector of mummichog output files across all contrasts.
#' @return A named list keyed by the original contrast label (recovered from the
#'   stage's `contrasts.tsv` map; falls back to the sanitised subdir name when
#'   the map is absent), each a pathway data frame. Contrasts that produced no
#'   pathway table (e.g. a contrast recorded as failed) are omitted, so the
#'   report simply shows no section for them; an empty list results when
#'   `files` is empty or none live under `mummichog_pinned/`.
read_mummichog_pathways_by_contrast <- function(files) {
  py <- files[.mmc_is_python_result(files)]
  if (length(py) > 0L) {
    .mmc_stop("the mummichog files given to the report include ", length(py),
              " result file(s) of the removed python engine (e.g. '",
              basename(py[[1]]), "'). They cannot be read or rebuilt into a ",
              "report by this version, and they are not mixed with R-engine ",
              "results. ", .mmc_python_removed_note())
  }
  groups <- group_mummichog_files_by_contrast(files)
  out <- list()
  for (label in names(groups)) {
    ma <- read_mummichog_ma_pathways(groups[[label]])
    if (!is.null(ma)) out[[label]] <- ma
  }
  out
}


#' Group a flat mummichog file list by contrast
#'
#' The per-contrast stage tracks every file across all contrasts in ONE
#' `format = "file"` target. This regroups that flat list by contrast directory
#' — the path segment directly under `mummichog_pinned/` — and restores the
#' original DE contrast labels from the stage's `contrasts.tsv` map. The pathway
#' read-back above and the supporting-evidence layer both need that grouping,
#' so it lives in exactly one place.
#'
#' @param files Character vector of mummichog output files across all contrasts.
#' @return A named list keyed by the original contrast label (falling back to the
#'   sanitised subdir name when the map is absent), each the character vector of
#'   that contrast's files. Empty list when `files` is empty or nothing lives
#'   under `mummichog_pinned/`.
group_mummichog_files_by_contrast <- function(files) {
  if (length(files) == 0) return(list())
  # Tolerate Windows backslash separators (some paths come from normalizePath(),
  # which uses "\\" there): match on a "/"-normalised copy, read from originals.
  norm <- gsub("\\\\", "/", files)

  # Recover original contrast labels from the sanitised-dir -> contrast map the
  # stage writes, so report tabs/subtitles show the real DE contrast name rather
  # than the sanitised directory token. Absent map -> fall back to the dir name.
  label_of <- function(dir) dir
  is_map   <- grepl("/mummichog_pinned/contrasts\\.tsv$", norm)
  if (any(is_map)) {
    m <- tryCatch(readr::read_tsv(files[is_map][[1]], show_col_types = FALSE),
                  error = function(e) NULL)
    if (!is.null(m) && all(c("dir", "contrast") %in% names(m))) {
      lut <- stats::setNames(as.character(m$contrast), as.character(m$dir))
      label_of <- function(dir) if (!is.na(lut[dir])) unname(lut[dir]) else dir
    }
  }

  # Contrast dir = the path segment immediately under mummichog_pinned/.
  pat   <- ".*/mummichog_pinned/([^/]+)/.*"
  under <- grepl(pat, norm)
  if (!any(under)) return(list())
  keep     <- files[under]                 # original paths, for reading
  contrast <- sub(pat, "\\1", norm[under])

  out <- list()
  for (dir in unique(contrast)) {
    out[[label_of(dir)]] <- keep[contrast == dir]
  }
  out
}


#' The feature populations behind a mummichog run, for its run record
#'
#' Read from the preprocessing object the stage was given, so the record states
#' what was analysed and not what the config asked for. The levels are those of
#' `multi_level` input; other formats carry none.
#'
#' @param pre Preprocessing object the stage runs on (`metab_mummichog_pre`).
#' @return `list(levels, source_files, unlevelled_files, main_levels,
#'   main_unlevelled_files, independent)`: the identification levels and level
#'   files mummichog's features come from (and which of those files carry no
#'   level), the same two for the main analysis, and whether mummichog was
#'   normalized and tested on a population of its own (TRUE) or uses the main
#'   analysis's results (FALSE).
#' @examples
#' mmc_population_record(list(info = list(population = list(levels = 1:2))))
mmc_population_record <- function(pre) {
  own  <- pre$info$population
  main <- pre$info$main_population
  # Without a population of its own, mummichog's features are the main ones.
  shown_main <- if (is.null(main)) own else main
  list(levels                = own$levels,
       source_files          = own$source_files,
       unlevelled_files      = own$unlevelled_files,
       main_levels           = shown_main$levels,
       main_unlevelled_files = shown_main$unlevelled_files,
       independent           = !is.null(main))
}
