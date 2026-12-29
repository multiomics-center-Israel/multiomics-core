# R/domain/metabolomics/00_inputs.R
#
# Loading and parsing metabolomics inputs.
# Supports:
#   - "cd_raw"          : Compound Discoverer wide export (Area: columns)
#   - "processed_wide"  : Already-processed wide table (clean sample columns)
#   - "multi_level"     : Batch-load multiple Level_*.xlsx from a directory;
#                         each file is parsed with a shared per-file format
#                         (cfg$input[["level_format"]]: "cd_raw" | "processed_wide")
#                         and merged into a single expr_raw / row_data contract.
#                         input.analysis_levels and
#                         enrichment.mummichog.analysis_levels choose which
#                         identification levels the main analysis and
#                         mummichog use (resolve_metab_analysis_levels()).
#
# Reuses: resolve_raw_path, read_table_auto, check_has_cols, check_all_in,
#         coerce_df_to_numeric_matrix, assert_numeric_matrix, assert_meta_contract
# NOTE on strict indexing:
#   All config key accesses that could be subject to R's partial-matching rules
#   (e.g. files[["data"]] vs files[["data_dir"]]) use [[ ]] with an explicit
#   is.null() guard.  Never use $ for these keys.


# ---- public entry point -----------------------------------------------------

#' Load metabolomics inputs from config
#'
#' For single-file formats ("cd_raw", "processed_wide", "long"),
#' \code{inp$data} is a single data.frame — identical to the previous behaviour.
#'
#' For the "multi_level" format, \code{inp$data} is a named list of data.frames,
#' one per level file (e.g., \code{list(Level_1 = df, Level_2 = df, ...)}).
#' \code{mod_met_raw()} remains the single dispatch point that handles the
#' structural difference.
#'
#' @param config Full pipeline config (list).
#' @return list with: data (data.frame or named list), metadata (data.frame or NULL),
#'         format
load_metabolomics_inputs <- function(config) {
  inputs <- load_omics_inputs(config, mode = "metabolomics")
  
  cfg <- config$modes$metabolomics
  fmt <- cfg$input[["format"]] %||% "cd_raw"
  
  # multi-level stays metabolomics-specific
  if (fmt == "multi_level") {
    data_dir <- cfg$files[["data_dir"]]
    if (is.null(data_dir) || !nzchar(data_dir)) {
      stop("metabolomics: files$data_dir is required when format = 'multi_level'")
    }
    
    abs_dir <- resolve_raw_path(config, data_dir)
    if (!dir.exists(abs_dir)) {
      stop("Metabolomics data directory not found: ", abs_dir)
    }
    
    pattern <- cfg$input[["level_pattern"]] %||% "\\.xlsx$"
    data_list <- read_multi_level_dir(
      abs_dir,
      pattern = pattern,
      sheet = cfg$input[["sheet"]]
    )
    
    inputs$data <- data_list
    inputs$format <- fmt
    return(inputs)
  }
  
  # single-file path
  if (is.null(inputs$data)) {
    data_path <- cfg$files[["data"]]
    if (is.null(data_path) || !nzchar(data_path)) {
      stop("metabolomics config$files$data is required")
    }
    
    abs_data <- resolve_raw_path(config, data_path)
    if (!file.exists(abs_data)) {
      stop("Metabolomics data file not found: ", abs_data)
    }
    
    inputs$data <- read_metab_file(abs_data, sheet = cfg$input[["sheet"]])
  }
  
  # group-row handling stays here
  if (isTRUE(cfg$input$has_group_row) && nrow(inputs$data) > 0) {
    group_row <- inputs$data[1, , drop = FALSE]
    inputs$data <- inputs$data[-1, , drop = FALSE]
    rownames(inputs$data) <- NULL
    
    if (is.null(inputs$metadata)) {
      id_cfg      <- cfg$id_columns %||% list()
      annot_cols  <- id_cfg$annotation_cols %||% character(0)
      sample_cols <- setdiff(colnames(inputs$data), annot_cols)
      
      cond_col <- cfg$de$condition_column %||%
        cfg$effects$color %||% "condition"
      
      meta <- data.frame(sample_id = sample_cols, stringsAsFactors = FALSE)
      meta[[cond_col]] <- as.character(unlist(group_row[1, sample_cols]))
      inputs$metadata <- meta
    }
  }
  
  inputs$format <- fmt
  inputs
}

# Internal: read optional metadata file (shared by single-file and multi_level paths)
.load_optional_metadata <- function(config, files) {
  meta_path <- files[["metadata"]]
  if (is.null(meta_path) || !nzchar(meta_path)) return(NULL)
  abs_meta <- resolve_raw_path(config, meta_path)
  if (!file.exists(abs_meta)) stop("Metadata file not found: ", abs_meta)
  read_table_auto(abs_meta)
}

# Internal: read optional sample_map file (shared by single-file and multi_level paths)
.load_optional_sample_map <- function(config, files) {
  sm_path <- files[["sample_map"]]
  if (is.null(sm_path) || !nzchar(sm_path)) return(NULL)
  abs_sm <- resolve_raw_path(config, sm_path)
  if (!file.exists(abs_sm)) stop("Sample map file not found: ", abs_sm)
  read_table_auto(abs_sm)
}


#' Validate metabolomics config (called by validate_config dispatch)
#' Uses [[ ]] strict indexing throughout to prevent R's partial-matching from
#' resolving files[["data"]] to files[["data_dir"]] (or vice versa) when only
#' one of the two keys is present.
validate_metabolomics_config <- function(cfg) {
  assert_one_of(cfg$input[["format"]], "input$format",
                c("cd_raw", "processed_wide", "long", "multi_level"))
  
  fmt          <- cfg$input[["format"]] %||% "cd_raw"
  data_val     <- cfg$files[["data"]]
  data_dir_val <- cfg$files[["data_dir"]]
  
  has_data     <- !is.null(data_val)     && nzchar(data_val)
  has_data_dir <- !is.null(data_dir_val) && nzchar(data_dir_val)
  # Mutual exclusivity: files$data and files$data_dir cannot both be set
  if (has_data && has_data_dir) {
    stop("metabolomics: files$data and files$data_dir are mutually exclusive; ",
         "set only one depending on format ('multi_level' uses data_dir, ",
         "all others use data)")
  }
  
  if (fmt == "multi_level") {
    if (!has_data_dir)
      stop("metabolomics: files$data_dir is required when format = 'multi_level'")
    assert_one_of(cfg$input[["level_format"]], "input$level_format",
                  c("cd_raw", "processed_wide"))
  } else {
    if (!has_data)
      stop("metabolomics: files$data is required")
  }

  # The feature populations (stops here on a value that is not a level list).
  levels <- resolve_metab_analysis_levels(cfg)
  if (fmt != "multi_level" &&
      (!is.null(levels$main) || !is.null(levels$mummichog))) {
    stop("metabolomics: input$analysis_levels and ",
         "enrichment$mummichog$analysis_levels select identification levels, ",
         "which only input$format = 'multi_level' has (one file per level). ",
         "With format '", fmt, "', remove them or set them to \"all\".")
  }
  # A mummichog population of its own gets its own normalization and DE, so
  # the pipeline has to be the one computing DE. Checked on the selections as
  # written: the files are not loaded yet, so two spellings of one selection
  # are refused here too, and the message says how to write it as one.
  if (levels$mummichog_differs && isTRUE(cfg$enrichment$mummichog$enabled)) {
    de_tables <- unlist(cfg$files[["de_table"]])
    if (length(de_tables) > 0 && all(nzchar(de_tables))) {
      stop("metabolomics: enrichment$mummichog$analysis_levels differs from ",
           "input$analysis_levels, so mummichog needs differential abundance ",
           "computed on its own features, but files$de_table supplies ",
           "pre-computed DE tables. Remove enrichment$mummichog$analysis_levels ",
           "(mummichog then uses the main analysis), or remove files$de_table.")
    }
    if (isTRUE(cfg$de$skip) || identical(cfg$de$enabled, FALSE)) {
      stop("metabolomics: enrichment$mummichog$analysis_levels differs from ",
           "input$analysis_levels, so mummichog needs differential abundance ",
           "computed on its own features, but DE is switched off (de$skip / ",
           "de$enabled). Enable DE, or disable mummichog.")
    }
  }
  
  # If sample_map is provided, map_from and map_to must also be set
  if (!is.null(cfg$files[["sample_map"]]) && nzchar(cfg$files[["sample_map"]] %||% "")) {
    if (is.null(cfg$id_columns$map_from) || is.null(cfg$id_columns$map_to))
      stop("metabolomics: id_columns$map_from and id_columns$map_to are required ",
           "when files$sample_map is set")
  }
  
  # The pre-cleanup `normalization:` block was consolidated into `preprocessing:`.
  # A lingering `normalization:` block is now silently ignored by the rest of the
  # pipeline (which reads `preprocessing`), so reject it loudly rather than let
  # stale sample_norm/transform/scaling/pseudocount settings be dropped and the
  # analysis quietly run on defaults.
  if (!is.null(cfg$normalization)) {
    stop("metabolomics config still has a 'normalization:' block, which is no longer read.\n",
         "Normalization settings now live under 'preprocessing:'.\n",
         "  - Move sample_norm, transform, scaling and pseudocount into 'preprocessing:'.\n",
         "  - Then delete the old 'normalization:' block.\n",
         "Leaving it in place would silently fall back to defaults and change your results.")
  }

  # The DE metabolite network step was removed. A config that asked for it would
  # otherwise run without it and without a word. A warning, not an error: the
  # rest of the analysis is unaffected by the key.
  if (isTRUE(cfg[["enrichment"]][["run_network"]])) {
    warning("metabolomics: enrichment$run_network is set to true, but the DE ",
            "metabolite network step has been removed from the pipeline. ",
            "No network is built and the report has no network section. ",
            "Delete 'run_network' from the config to silence this warning.",
            call. = FALSE)
  }

  # Which samples are QC must be stated, not inferred: fail here, before any
  # computation, when the two QC keys are absent or only half set.
  metab_qc_flag_mask(NULL, cfg[["qc"]])

  norm <- cfg$preprocessing
  if (!is.null(norm)) {
    assert_one_of(norm$sample_norm, "preprocessing$sample_norm",
                  c("none", "sum", "median", "pqn", "is"),
                  allow_null = TRUE)
    # Keep in sync with transform_metab() in 01_normalization.R.
    assert_one_of(norm$transform, "preprocessing$transform",
                  c("none", "log2", "log10", "glog10"),
                  allow_null = TRUE)
    assert_one_of(norm$scaling, "preprocessing$scaling",
                  c("none", "center", "auto", "pareto", "range"),
                  allow_null = TRUE)

    # LOESS drift correction is opt-in: apply_drift_correction() runs it only
    # for an explicit TRUE. A quoted "true" would therefore leave it off without
    # a word, and a bare `drift_correction: true` would fail deep in the run.
    dc <- norm[["drift_correction"]]
    if (!is.null(dc)) {
      if (!is.list(dc)) {
        stop("preprocessing$drift_correction must be a block of settings ",
             "(for example with 'enabled: true' on the next, indented line), ",
             "not a single value.")
      }
      assert_scalar_bool(dc[["enabled"]], "preprocessing$drift_correction$enabled",
                         allow_null = TRUE)
    }
  }

  # Paired differential analysis: column, method, transform and the
  # pre-computed tables rule. Same default transform as the preprocessing.
  metab_de_pairing(cfg, cfg$preprocessing$transform %||% "log2")
  invisible(TRUE)
}


# ---- file reader ------------------------------------------------------------

#' Read metabolomics data file (xlsx or csv/tsv)
#' @param path Absolute file path.
#' @param sheet Sheet name or index for xlsx (optional).
#' @return data.frame
read_metab_file <- function(path, sheet = NULL) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("xlsx", "xls")) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Package 'readxl' is required to read Excel files.")
    }
    df <- if (!is.null(sheet)) {
      readxl::read_excel(path, sheet = sheet)
    } else {
      readxl::read_excel(path)
    }
    as.data.frame(df)
  } else {
    read_table_auto(path)
  }
}


# ---- format-specific parsers ------------------------------------------------

#' Parse Compound Discoverer raw export → expr_raw + row_data + meta
#'
#' @param data_df Raw CD data.frame.
#' @param cfg     metabolomics mode config.
#' @return list(expr_raw, row_data, sample_map, sample_ids)
parse_cd_raw <- function(data_df, cfg) {
  id_cfg   <- cfg$id_columns
  parse_cfg <- cfg$parsing %||% list()
  
  area_prefix <- parse_cfg$cd_area_prefix %||% "Area:"
  
  # 1) Identify Area: columns
  all_cols <- colnames(data_df)
  area_mask <- grepl(paste0("^", escapeRegex(area_prefix)), all_cols)
  area_cols <- all_cols[area_mask]
  
  if (length(area_cols) == 0) {
    stop(sprintf(
      "No columns matching prefix '%s' found. Available columns: %s",
      area_prefix, paste(head(all_cols, 20), collapse = ", ")
    ))
  }
  
  # 2) Parse sample IDs from Area: column names
  #    Default regex: "Area:\\s*(.+?)\\.raw\\s*\\(F\\d+\\)"
  #    Captures the sample name between "Area: " and ".raw (Fn)"
  sample_regex <- parse_cfg$cd_sample_regex %||%
    paste0(escapeRegex(area_prefix), "\\s*(.+?)\\.raw\\s*\\(F\\d+\\)")
  
  sample_ids <- vapply(area_cols, function(col) {
    m <- regmatches(col, regexec(sample_regex, col))[[1]]
    if (length(m) >= 2) m[2] else NA_character_
  }, character(1), USE.NAMES = FALSE)
  
  failed <- is.na(sample_ids)
  if (all(failed)) {
    stop("Could not parse any sample IDs from Area: columns using regex: ", sample_regex,
         "\nExample columns: ", paste(head(area_cols, 5), collapse = ", "))
  }
  if (any(failed)) {
    warning("Could not parse sample ID from: ",
            paste(area_cols[failed], collapse = ", "), " — dropping these columns.")
    area_cols  <- area_cols[!failed]
    sample_ids <- sample_ids[!failed]
  }
  
  # Check for duplicate sample IDs
  if (anyDuplicated(sample_ids) > 0) {
    dups <- unique(sample_ids[duplicated(sample_ids)])
    stop("Duplicate sample IDs parsed from Area: columns: ",
         paste(dups, collapse = ", "))
  }
  
  # 3) Build sample_map (original CD name → clean sample_id)
  sample_map <- data.frame(
    cd_column = area_cols,
    sample_id = sample_ids,
    stringsAsFactors = FALSE
  )
  
  # 4) Build expression matrix
  expr_df <- data_df[, area_cols, drop = FALSE]
  colnames(expr_df) <- sample_ids
  
  # 5) Build feature_id
  feat_ids <- build_feature_ids(data_df, id_cfg)
  
  expr_raw <- coerce_df_to_numeric_matrix(expr_df, rownames_vec = feat_ids,
                                          name = "cd_raw_expr")
  
  # 6) Row data (annotations)
  annot_cols <- setdiff(all_cols[!area_mask], character(0))
  row_data <- data_df[, annot_cols, drop = FALSE]
  row_data$feature_id <- feat_ids
  
  list(
    expr_raw    = expr_raw,
    row_data    = row_data,
    sample_map  = sample_map,
    sample_ids  = sample_ids
  )
}


#' Parse processed wide table → expr_raw + row_data (META-ONLY)
#'
#' This version relies ONLY on metadata to identify sample columns.
#' It does NOT use config heuristics / annotation_cols / numeric inference.
#'
#' Required:
#'   - meta must be provided
#'   - meta must contain the sample id column (cfg$effects$samples or "sample_id")
#'   - processed data must contain columns matching those sample IDs
#'
#' @param data_df Processed data.frame (wide).
#' @param cfg     metabolomics mode config.
#' @param meta    Metadata data.frame (REQUIRED).
#' @return list(expr_raw, row_data, sample_ids)
#' Parse processed wide table → expr_raw + row_data (META-ONLY, minimal)
parse_processed_wide <- function(data_df, cfg, meta) {
  
  if (is.null(meta)) {
    stop("processed_wide: metadata is required (meta = NULL).")
  }
  
  sample_col <- cfg$effects$samples %||% "sample_id"
  if (!sample_col %in% colnames(meta)) {
    stop("processed_wide: metadata is missing column '", sample_col, "'.")
  }
  
  sample_ids <- as.character(meta[[sample_col]])
  sample_ids <- sample_ids[nzchar(sample_ids)]
  
  if (anyDuplicated(sample_ids)) {
    stop(
      "processed_wide: duplicated sample IDs in metadata: ",
      paste(unique(sample_ids[duplicated(sample_ids)]), collapse = ", ")
    )
  }
  
  df_cols     <- colnames(data_df)
  sample_cols <- intersect(df_cols, sample_ids)
  
  missing <- setdiff(sample_ids, df_cols)
  extra   <- setdiff(sample_cols, sample_ids)
  
  if (length(sample_cols) == 0) {
    stop(
      "processed_wide: none of the metadata sample IDs were found in data columns.\n",
      "Example metadata IDs: ", paste(head(sample_ids, 5), collapse = ", ")
    )
  }
  
  if (length(missing) > 0) {
    stop(
      "processed_wide: samples in metadata missing from data: ",
      paste(missing, collapse = ", ")
    )
  }
  
  # Build feature IDs
  feat_ids <- build_feature_ids(data_df, cfg$id_columns)
  orig_id  <- attr(feat_ids, "original_id")
  
  expr_df  <- data_df[, sample_cols, drop = FALSE]
  expr_raw <- coerce_df_to_numeric_matrix(
    expr_df,
    rownames_vec = feat_ids,
    name = "processed_wide_expr"
  )
  
  # Everything else = annotation
  row_data <- data_df[, setdiff(df_cols, sample_cols), drop = FALSE]
  row_data$feature_id  <- feat_ids
  row_data$original_id <- orig_id
  
  list(
    expr_raw   = expr_raw,
    row_data   = row_data,
    sample_ids = sample_cols
  )
}


# ---- multi_level helpers ----------------------------------------------------

#' Read the identification level from a level file's name
#'
#' The level is the number after the word "level", wherever it stands in the
#' name and however it is separated: \code{"Level_1"}, \code{"Level 1
#' Compounds"}, \code{"level-2 putative"} and \code{"Batch3 Level 4"} give 1,
#' 1, 2 and 4. "level" must start a word, so \code{"sublevel2"} has no level.
#'
#' @param level_names Character vector of file labels (file names without the
#'   extension), as \code{read_multi_level_dir()} names its result.
#' @return Integer vector, one per name; \code{NA} where the name has no level.
#' @examples
#' parse_identification_level(c("Level_1", "Level 2 Compounds", "notes"))
parse_identification_level <- function(level_names) {
  level_names <- as.character(level_names)
  hits <- regmatches(level_names,
                     regexec("(?:^|[^[:alpha:]])level[ _-]*([0-9]+)",
                             level_names, ignore.case = TRUE, perl = TRUE))
  vapply(hits, function(h) if (length(h) >= 2L) as.integer(h[2]) else NA_integer_,
         integer(1))
}


#' Identification levels of the main-analysis and mummichog feature populations
#'
#' The one reader of \code{input.analysis_levels} and
#' \code{enrichment.mummichog.analysis_levels}; everything that needs to know
#' which features an analysis uses, or whether mummichog has features of its
#' own, asks here.
#'
#' \itemize{
#'   \item \code{input.analysis_levels} absent, \code{null} or \code{"all"}:
#'         the main analysis uses every loaded file (the behaviour before the
#'         key existed). A list such as \code{[1, 2]} keeps those levels.
#'   \item \code{enrichment.mummichog.analysis_levels} absent or \code{null}:
#'         mummichog uses the main analysis's features and results.
#'         \code{"all"} is every loaded file; a list is those levels.
#' }
#'
#' @param cfg metabolomics mode config.
#' @return list with \code{main} and \code{mummichog}, each \code{NULL} (every
#'   loaded file) or a sorted integer vector of levels, and
#'   \code{mummichog_differs}: TRUE when the two are not written as the same
#'   selection. Two selections written differently can still pick the same
#'   files (\code{[1, 2]} and \code{"all"} on a folder holding levels 1 and 2);
#'   whether mummichog really has features of its own is decided on the loaded
#'   files, by \code{metab_mummichog_selects_other_files()}.
#' @examples
#' cfg <- list(input = list(analysis_levels = c(1, 2)),
#'             enrichment = list(mummichog = list(analysis_levels = "all")))
#' resolve_metab_analysis_levels(cfg)$mummichog_differs   # TRUE
resolve_metab_analysis_levels <- function(cfg) {
  read_levels <- function(x, key) {
    if (is.null(x)) return(NULL)
    x <- unlist(x)
    if (length(x) == 1L && identical(tolower(as.character(x)), "all")) return(NULL)
    # Numbers or text only: as.numeric(TRUE) is 1, which would read
    # `analysis_levels: true` as level 1.
    lv <- if (is.numeric(x) || is.character(x)) suppressWarnings(as.numeric(x))
    if (length(lv) == 0L || anyNA(lv) || any(lv < 1) || any(lv != round(lv)) ||
        any(lv > .Machine$integer.max)) {
      stop("metabolomics: ", key, " must be \"all\" or a list of ",
           "identification levels such as [1, 2]; got '",
           paste(as.character(x), collapse = ", "), "'.", call. = FALSE)
    }
    sort(unique(as.integer(lv)))
  }
  input_cfg <- cfg$input
  mummi_cfg <- cfg$enrichment$mummichog
  main <- read_levels(if (is.list(input_cfg)) input_cfg[["analysis_levels"]],
                      "input$analysis_levels")
  mummi_raw <- if (is.list(mummi_cfg)) mummi_cfg[["analysis_levels"]]
  mummichog <- if (is.null(mummi_raw)) main else
    read_levels(mummi_raw, "enrichment$mummichog$analysis_levels")
  list(main = main, mummichog = mummichog,
       mummichog_differs = !identical(main, mummichog))
}


#' Keep the level files of the requested identification levels
#'
#' Selecting whole files, before they are parsed and merged, makes the selected
#' population exactly what a directory holding only those files would give:
#' the files left out contribute no feature, annotation column or sample check.
#'
#' @param level_data_list Named list from \code{read_multi_level_dir()}.
#' @param levels Integer vector of levels to keep, or \code{NULL} for every
#'   file (\code{resolve_metab_analysis_levels()}).
#' @return \code{level_data_list}, restricted to the files of those levels, in
#'   the same order.
#' @examples
#' files <- list("Level 1 Compounds" = list(), "Level_2" = list())
#' names(select_metab_level_files(files, 2L))   # "Level_2"
select_metab_level_files <- function(level_data_list, levels) {
  if (is.null(levels)) return(level_data_list)
  file_levels <- parse_identification_level(names(level_data_list))
  if (anyNA(file_levels)) {
    stop("metabolomics: analysis_levels selects files by identification ",
         "level, but these files have no level in their name: ",
         paste0("'", names(level_data_list)[is.na(file_levels)], "'",
                collapse = ", "),
         ". Name each file with its level (for example 'Level 1 Compounds'), ",
         "move the others out of files$data_dir, or set analysis_levels to ",
         "\"all\".", call. = FALSE)
  }
  absent <- setdiff(levels, file_levels)
  if (length(absent) > 0) {
    stop("metabolomics: analysis_levels asks for identification level(s) ",
         paste(absent, collapse = ", "), ", but files$data_dir holds level(s) ",
         paste(sort(unique(file_levels)), collapse = ", "),
         ". Check the list against the file names.", call. = FALSE)
  }
  level_data_list[file_levels %in% levels]
}


#' Whether mummichog's level selection picks other files than the main one
#'
#' Decided on the loaded files, not on how the two config keys are written, so
#' two spellings of the same selection are one population: nothing is computed
#' twice, and nothing is reported as a population of its own that is not.
#'
#' @param cfg metabolomics mode config.
#' @param level_data_list Named list from \code{read_multi_level_dir()}
#'   (\code{metab_inputs$data}). Not read when the two selections are written
#'   the same.
#' @return TRUE when the mummichog selection keeps a different set of level
#'   files than the main selection; FALSE when they keep the same files.
#' @examples
#' files <- list(Level_1 = list(), Level_2 = list())
#' cfg <- list(input = list(analysis_levels = c(1, 2)),
#'             enrichment = list(mummichog = list(analysis_levels = "all")))
#' metab_mummichog_selects_other_files(cfg, files)   # FALSE: the same two files
metab_mummichog_selects_other_files <- function(cfg, level_data_list) {
  levels <- resolve_metab_analysis_levels(cfg)
  if (!levels$mummichog_differs) return(FALSE)
  !identical(names(select_metab_level_files(level_data_list, levels$main)),
             names(select_metab_level_files(level_data_list, levels$mummichog)))
}


#' Describe a feature population by its identification levels
#'
#' One wording for the report, the mummichog workbook and the Shiny payload.
#' Level files without a level in their name are part of a population when no
#' levels are selected, so they are named rather than left out.
#'
#' @param levels Identification levels of the population (may be empty).
#' @param unlevelled_files Labels of its level files that carry no level.
#' @return One string such as \code{"1, 2"} or \code{"1, 2; files without a
#'   level: extra"}; \code{NA} when the population has neither, as for
#'   single-file input.
#' @examples
#' metab_population_label(1:2)
#' metab_population_label(1:2, "extra")
metab_population_label <- function(levels, unlevelled_files = NULL) {
  levels     <- unlist(levels)
  unlevelled <- unlist(unlevelled_files)
  parts <- c(
    if (length(levels) > 0) paste(levels, collapse = ", "),
    if (length(unlevelled) > 0)
      paste0("files without a level: ", paste(unlevelled, collapse = ", ")))
  if (length(parts) == 0) NA_character_ else paste(parts, collapse = "; ")
}


#' Enumerate and read all level files from a directory
#'
#' Files are sorted alphanumerically so Level_1 < Level_2 < Level_10.
#' Each file is read via \code{read_metab_file()}.
#'
#' @param dir_path Absolute path to the directory containing level files.
#' @param pattern  Regex to filter filenames (default: \code{"\\.xlsx$"}).
#' @param sheet    Excel sheet name/index (passed to \code{read_metab_file}).
#' @return Named list of \code{list(data_df, level_name, file_path)}, one per file.
#'         Names equal the level names (filename without extension).
read_multi_level_dir <- function(dir_path, pattern = "\\.xlsx$", sheet = NULL) {
  paths <- sort(list.files(dir_path, pattern = pattern,
                           full.names = TRUE, recursive = FALSE))
  if (length(paths) == 0)
    stop("No files matching pattern '", pattern, "' found in: ", dir_path)
  
  level_names <- tools::file_path_sans_ext(basename(paths))
  
  result <- lapply(seq_along(paths), function(i) {
    list(
      data_df    = read_metab_file(paths[i], sheet = sheet),
      level_name = level_names[i],
      file_path  = paths[i]
    )
  })
  names(result) <- level_names
  result
}


#' Parse a multi-level directory input into the canonical contract
#'
#' Dispatches each per-level data frame to \code{parse_cd_raw()} or
#' \code{parse_processed_wide()} (controlled by \code{cfg$input[["level_format"]]}),
#' validates that all levels share the same sample set, then calls
#' \code{merge_level_parsed()} to produce a single merged output whose structure
#' is identical to a single-file parse result.
#'
#' @param level_data_list Named list returned by \code{read_multi_level_dir()}.
#'        Names are used as level labels (e.g., \code{"Level_1"}).
#' @param cfg  metabolomics mode config.
#' @param meta Optional metadata data.frame (required for \code{"processed_wide"}).
#' @return \code{list(expr_raw, row_data, sample_ids, sample_map)} — identical
#'         contract to \code{parse_cd_raw()}.
parse_multi_level <- function(level_data_list, cfg, meta) {
  
  level_format <- cfg$input[["level_format"]]
  if (is.null(level_format) || !nzchar(level_format))
    stop("parse_multi_level: cfg$input$level_format is required")
  
  level_names <- names(level_data_list)
  
  # Parse each level file with the shared per-file format
  parsed_levels <- lapply(level_data_list, function(item) {
    switch(level_format,
           cd_raw         = parse_cd_raw(item$data_df, cfg),
           processed_wide = parse_processed_wide(item$data_df, cfg, meta),
           stop("parse_multi_level: unsupported level_format '", level_format, "'")
    )
  })
  names(parsed_levels) <- level_names
  
  # Validate that all levels expose the same sample set
  ref_ids <- sort(parsed_levels[[1]]$sample_ids)
  for (i in seq_along(parsed_levels)[-1]) {
    lv_ids <- sort(parsed_levels[[i]]$sample_ids)
    if (!identical(ref_ids, lv_ids)) {
      stop(sprintf(
        paste0("parse_multi_level: sample mismatch between '%s' and '%s'.\n",
               "  '%s' samples: %s\n",
               "  '%s' samples: %s"),
        level_names[1], level_names[i],
        level_names[1], paste(ref_ids, collapse = ", "),
        level_names[i], paste(lv_ids,  collapse = ", ")
      ))
    }
  }
  
  merge_level_parsed(parsed_levels, level_names)
}


#' Merge per-level parse results into a single contract-conformant output
#'
#' Data-contract guarantees:
#' \enumerate{
#'   \item \code{expr_raw} rows are prefixed with \code{"<prefix>__"} to ensure
#'         cross-level uniqueness. The prefix is the canonical
#'         \code{"Level_<n>"} whenever the file name carries an identification
#'         level (\code{parse_identification_level()}) that no other file
#'         shares, so the ID does not depend on the descriptive part of the
#'         file name: \code{"Level_1.xlsx"} and \code{"Level 1 Compounds.xlsx"}
#'         both give \code{"Level_1__..."}. A file without a level in its name,
#'         or one of several files of the same level, keeps its full file label
#'         as the prefix, which stays unique. The part after the prefix is the
#'         per-file ID from \code{build_feature_ids()}, unchanged.
#'   \item \code{row_data} column order is always:
#'         \code{c("feature_id", "Source_File", "feature_id_orig", <remaining annotation cols>)}.
#'         Remaining columns are the deterministic union of annotation columns
#'         across all levels (sorted by first appearance via \code{Reduce(union, ...)}).
#'   \item \code{feature_id_orig} is mandatory: it preserves the pre-prefix
#'         identifier so downstream code can always recover the raw source ID.
#'   \item Annotation columns absent in a given level are filled with \code{NA}.
#'   \item \code{sample_ids} is the reference column order from level 1 (all
#'         levels are reordered to match before merging).
#' }
#'
#' @param parsed_levels Named list of per-level parse results (each a list with
#'        keys \code{expr_raw}, \code{row_data}, \code{sample_ids}, \code{sample_map}).
#' @param level_names   Character vector of level labels, same length and order
#'        as \code{parsed_levels}.
#' @return \code{list(expr_raw, row_data, sample_ids, sample_map)}.
merge_level_parsed <- function(parsed_levels, level_names) {
  ref_ids <- parsed_levels[[1]]$sample_ids   # canonical column order (level 1)
  
  # Collect all annotation column names across all levels.
  # "feature_id" is included (it exists in every p$row_data); the fixed_cols
  # block below re-positions it at the front alongside the two new columns.
  all_annot_cols <- Reduce(union, lapply(parsed_levels, function(p) colnames(p$row_data)))
  
  # Deterministic column ordering:
  #   1. feature_id        (prefixed with level label, e.g. "Level_1__...")
  #   2. Source_File       (original level label, e.g. "Level_1")
  #   3. feature_id_orig   (pre-prefix feature id)
  #   4. remaining annotation columns in union order
  fixed_cols <- c("feature_id", "Source_File", "feature_id_orig")
  remaining_cols <- setdiff(c(all_annot_cols, "identification_level"), fixed_cols)
  final_col_order <- c(fixed_cols, remaining_cols)
  
  expr_list <- vector("list", length(parsed_levels))
  rd_list   <- vector("list", length(parsed_levels))
  sm_list   <- vector("list", length(parsed_levels))

  # Canonical ID prefix: "Level_<n>" when exactly one file carries level n, so
  # the ID is the same whatever else the file is called. Otherwise the file
  # label, as before: two files of one level (say, one per polarity) would
  # collide under a shared prefix, and a file without a level has no other.
  file_levels  <- parse_identification_level(level_names)
  shared_level <- file_levels %in% file_levels[duplicated(file_levels)]
  id_prefix    <- ifelse(is.na(file_levels) | shared_level,
                         level_names, paste0("Level_", file_levels))

  for (i in seq_along(parsed_levels)) {
    p  <- parsed_levels[[i]]
    lv <- level_names[i]
    
    expr_mat <- p$expr_raw[, ref_ids, drop = FALSE]
    
    prefixed_ids <- paste0(id_prefix[i], "__", rownames(expr_mat))
    rownames(expr_mat) <- prefixed_ids
    expr_list[[i]] <- expr_mat
    
    rd <- p$row_data
    
    raw_ids <- rd$feature_id
    rd$feature_id <- prefixed_ids
    rd$feature_id_orig <- prefixed_ids
    rd$Source_File <- lv
    rd$identification_level <- file_levels[i]
    
    # Fill annotation columns absent in this level
    for (col in setdiff(final_col_order, colnames(rd))) {
      rd[[col]] <- NA
    }
    
    stopifnot(identical(rownames(expr_mat), rd$feature_id))
    # Apply deterministic column ordering
    rd_list[[i]] <- rd[, final_col_order, drop = FALSE]
    
    # ── sample_map (cd_raw only; NULL for processed_wide) ────────────────
    sm_list[[i]] <- p$sample_map
  }
  
  expr_raw <- do.call(rbind, expr_list)
  row_data <- do.call(rbind, rd_list)
  rownames(row_data) <- row_data$feature_id
  
  # ── Deduplication: one representative per feature_id ─────────────────────
  # Sort: lowest identification_level first (NA treated as Inf = worst),
  # then by original row position for deterministic tie-breaking.
  # After sorting, the first occurrence of each feature_id is "best".
  row_data$.sort_level <- ifelse(
    is.na(row_data$identification_level),
    Inf,
    as.numeric(row_data$identification_level)
  )
  row_data$.row_idx <- seq_len(nrow(row_data))
  
  o          <- order(row_data$feature_id,
                      row_data$.sort_level,
                      row_data$.row_idx)
  rd_sorted  <- row_data[o, , drop = FALSE]
  is_dup     <- duplicated(rd_sorted$feature_id)
  kept_rows  <- rd_sorted[!is_dup, , drop = FALSE]
  dropped    <- rd_sorted[ is_dup, , drop = FALSE]
  
  # ── Audit log with provenance columns ────────────────────────────────────
  dup_log <- NULL
  if (nrow(dropped) > 0) {
    kept_lookup <- data.frame(
      feature_id                = kept_rows$feature_id,
      kept_Source_File          = kept_rows$Source_File,
      kept_identification_level = kept_rows$identification_level,
      stringsAsFactors          = FALSE
    )
    
    dup_log <- merge(dropped, kept_lookup, by = "feature_id", all.x = TRUE)
    
    dup_log$drop_reason <- ifelse(
      is.na(dup_log$identification_level) &
        !is.na(dup_log$kept_identification_level),
      "missing_level_lost_to_numeric",
      ifelse(
        !is.na(dup_log$identification_level) &
          !is.na(dup_log$kept_identification_level) &
          dup_log$identification_level == dup_log$kept_identification_level,
        "tie_same_level_kept_first",
        "higher_identification_level"
      )
    )
    
    # Lead columns first, then remaining annotation columns, drop helpers
    
    log_lead <- c("feature_id", "Source_File", "feature_id_orig", "identification_level",
                  "Name", "drop_reason", "kept_Source_File", "kept_identification_level")
    log_lead    <- intersect(log_lead, colnames(dup_log))
    log_rest    <- setdiff(colnames(dup_log),
                           c(log_lead, ".sort_level", ".row_idx"))
    dup_log     <- dup_log[, c(log_lead, log_rest), drop = FALSE]
  }
  
  # Strip helper columns; rebuild row_data and filter expr_raw.
  # After deduplication feature_id is unique — use it as the sole rowname
  # for both objects (no level prefix needed).
  kept_rows$.sort_level <- NULL
  kept_rows$.row_idx    <- NULL
  row_data              <- kept_rows
  expr_raw              <- expr_raw[row_data$feature_id, , drop = FALSE]
  rownames(expr_raw)    <- row_data$feature_id
  rownames(row_data)    <- row_data$feature_id
  
  n_kept    <- nrow(row_data)
  n_dropped <- if (is.null(dup_log)) 0L else nrow(dup_log)
  message("Deduplication complete: Kept ", n_kept, " unique features, removed ",
          n_dropped, " duplicates (see duplicate_log attribute for details).")
  
  # Deduplicated sample_map (identical across levels for cd_raw)
  non_null_maps <- Filter(Negate(is.null), sm_list)
  sample_map    <- if (length(non_null_maps) > 0) unique(do.call(rbind, non_null_maps)) else NULL
  
  out <- list(
    expr_raw   = expr_raw,
    row_data   = row_data,
    sample_ids = ref_ids,
    sample_map = sample_map
  )
  attr(out, "duplicate_log") <- dup_log
  out
  
}


# ---- helpers ----------------------------------------------------------------

#' Build feature IDs from config rules
#'
#' Constructs IDs in the form \code{RT[rt]_MZ[mz]} from the \code{rt_col} and
#' \code{mz_col} values, each rounded to 2 decimals; IDs that collide after
#' rounding are made unique with a \code{_dup} suffix. Per-row fallback to
#' \code{name_col} or a generic \code{feature_N} index when either coordinate
#' is missing.
#'
#' The researcher's own ID is attached to the returned vector as the
#' \code{original_id} attribute: from \code{feature_id_col} when that column is
#' set and present (values copied as-is, \code{NA} kept); otherwise from
#' \code{name_col}, with empty or \code{NA} names replaced by \code{feature_N};
#' otherwise \code{feature_N} for every row. An absent configured column is
#' never an error, it just moves to the next option.
#'
#' @param data_df Wide data.frame, one row per feature.
#' @param id_cfg  The \code{id_columns} config block (\code{name_col},
#'   \code{mz_col}, \code{rt_col}, optional \code{feature_id_col}).
#' @return Character vector of unique feature IDs, one per row of
#'   \code{data_df}, with attribute \code{original_id}.
build_feature_ids <- function(data_df, id_cfg) {
  name_col <- id_cfg$name_col %||% "Name"
  mz_col   <- id_cfg$mz_col   %||% "m/z"
  rt_col   <- id_cfg$rt_col   %||% "RT [min]"
  fid_col  <- id_cfg$feature_id_col
  
  nr     <- nrow(data_df)
  has_mz <- mz_col %in% colnames(data_df)
  has_rt <- rt_col %in% colnames(data_df)
  has_nm <- name_col %in% colnames(data_df)
  
  # Vectorised RT[rt]_MZ[mz] builder; per-row fallback when a coordinate is NA
  make_rt_mz_ids <- function() {
    mz_vals <- if (has_mz) round(as.numeric(data_df[[mz_col]]), 2) else rep(NA_real_, nr)
    rt_vals <- if (has_rt) round(as.numeric(data_df[[rt_col]]), 2) else rep(NA_real_, nr)
    both_ok <- !is.na(mz_vals) & !is.na(rt_vals)
    
    fallback <- if (has_nm) {
      nm <- as.character(data_df[[name_col]])
      ifelse(is.na(nm) | nm == "", paste0("feature_", seq_len(nr)), nm)
    } else {
      paste0("feature_", seq_len(nr))
    }
    
    ifelse(both_ok,
           paste0("RT", as.character(rt_vals), "_MZ", as.character(mz_vals)),
           fallback)
  }
  
  if (!is.null(fid_col) && fid_col %in% colnames(data_df)) {
    original_id <- as.character(data_df[[fid_col]])
    ids <- make.unique(make_rt_mz_ids(), sep = "_dup")
    attr(ids, "original_id") <- original_id
    return(ids)
  }
  
  # Constructed path
  original_id <- if (has_nm) {
    nm <- as.character(data_df[[name_col]])
    ifelse(is.na(nm) | nm == "", paste0("feature_", seq_len(nr)), nm)
  } else {
    paste0("feature_", seq_len(nr))
  }
  
  ids <- make.unique(make_rt_mz_ids(), sep = "_dup")
  attr(ids, "original_id") <- original_id
  ids
}




#' Annotate row_data with a KEGG column from an HMDB → KEGG mapping file
#'
#' Adds (or fills) a \code{KEGG} column on \code{row_data} by looking up the
#' HMDB ID for each feature in a TSV with columns \code{HMDB} and \code{KEGG}.
#' If \code{row_data} already has a \code{KEGG} column, only NA / blank entries
#' are filled — pre-existing IDs are preserved. No-op when \code{mapping_file}
#' is NULL/missing or no HMDB-like column is present.
#'
#' @param row_data data.frame of feature annotations.
#' @param mapping_file Path to TSV with HMDB and KEGG columns (or NULL).
#' @return row_data with a \code{KEGG} column populated where possible.
add_kegg_from_hmdb <- function(row_data, mapping_file) {
    if (is.null(row_data)) return(row_data)

    hmdb_col <- intersect(c("HMDB", "HMDB_ID", "HMDB ID", "hmdb_id"),
                          colnames(row_data))[1]
    if (is.na(hmdb_col)) return(row_data)

    map_vec <- read_hmdb_kegg_map(mapping_file)
    if (is.null(map_vec)) return(row_data)

    looked_up <- map_vec[as.character(row_data[[hmdb_col]])]

    existing <- if ("KEGG" %in% colnames(row_data))
        as.character(row_data$KEGG) else rep(NA_character_, nrow(row_data))
    needs_fill <- is.na(existing) | !nzchar(existing)
    existing[needs_fill] <- looked_up[needs_fill]
    row_data$KEGG <- existing

    n_filled <- sum(!is.na(looked_up[needs_fill]))
    message(sprintf("add_kegg_from_hmdb: populated KEGG for %d/%d features",
                    n_filled, nrow(row_data)))
    row_data
}


#' Sanitize the KEGG annotation column and split out ChemSpider IDs
#'
#' Some Compound Discoverer exports put ChemSpider IDs (shape \code{CSID\\d+},
#' e.g. \code{CSID900000}) in the same \code{KEGG} column as real KEGG compound
#' IDs (shape \code{C\\d{5}}, e.g. \code{C00031}). Leaving them there inflates any
#' naive "KEGG coverage" count that treats a non-empty cell as a KEGG hit. This
#' keeps only valid KEGG compound IDs in \code{KEGG} (extracting the first
#' \code{C\\d{5}} when a cell embeds one, e.g. \code{"cpd:C00031"} or
#' \code{"C00031;C00267"}), and routes whole-cell \code{CSID\\d+} values into a
#' separate \code{ChemSpider} column (created immediately after \code{KEGG}).
#'
#' This does NOT change the enrichment universe: enrichment already matched KEGG
#' via \code{grepl("C[0-9]{5}", ...)}, which a \code{CSID} id never satisfies, so
#' those ids were already ignored. The fix is to the annotation table itself (and
#' any coverage count read from it), not to the statistics.
#'
#' A value that is neither a KEGG nor a ChemSpider id is dropped from \code{KEGG}
#' and reported (not silently discarded). Any pre-existing \code{ChemSpider}
#' column is preserved (routed ids only fill gaps).
#'
#' The same cleaning applies, in place and under its own name, to each
#' alternative KEGG column in \code{.METAB_KEGG_ALIASES} (\code{KEGG_ID},
#' \code{KEGG ID}, \code{kegg}, \code{kegg_id}). No column is renamed here;
#' \code{canonicalize_kegg_column()} does that afterwards. When several are
#' present, a feature's CSID is routed from the first of them, in that order,
#' that carries one.
#'
#' @param row_data data.frame of feature annotations (may lack a KEGG column).
#' @return \code{row_data} with its KEGG column(s) cleaned and a
#'   \code{ChemSpider} column placed after the first of them. No-op when no
#'   supported KEGG column is present.
clean_kegg_chemspider <- function(row_data) {
    if (is.null(row_data)) return(row_data)
    kegg_cols <- intersect(c("KEGG", .METAB_KEGG_ALIASES), colnames(row_data))
    if (length(kegg_cols) == 0) return(row_data)

    # Valid KEGG compound id embedded anywhere in the cell; take the first match.
    # CSID ids contain no C-followed-by-5-digits run, so they are excluded here.
    # The lookahead rejects a longer digit run: "C000311" is not C00031, and
    # truncating it would silently name a different compound.
    kegg_re <- "C[0-9]{5}(?![0-9])"

    # Non-destructive: keep any pre-existing ChemSpider values, fill gaps only.
    prev <- rep(NA_character_, nrow(row_data))
    if ("ChemSpider" %in% colnames(row_data)) {
        prev <- trimws(as.character(row_data$ChemSpider))
        prev[is.na(prev) | prev %in% c("NA", "")] <- NA_character_
    }
    chemspider <- prev

    n_valid <- 0L
    n_other <- 0L
    for (col in kegg_cols) {
        raw <- trimws(as.character(row_data[[col]]))
        raw[is.na(raw) | raw %in% c("NA", "")] <- NA_character_

        has_kegg <- !is.na(raw) & grepl(kegg_re, raw, perl = TRUE)
        # Extract the matched token itself rather than sub() away the rest: "."
        # does not match a newline, so a line-separated Excel cell would
        # otherwise keep its prefix or suffix.
        kegg <- rep(NA_character_, length(raw))
        kegg[has_kegg] <- regmatches(raw[has_kegg],
                                     regexpr(kegg_re, raw[has_kegg], perl = TRUE))

        # ChemSpider ids: a whole-cell CSID<digits>.
        is_csid <- !is.na(raw) & grepl("^CSID[0-9]+$", raw)
        fill    <- is_csid & is.na(chemspider)
        chemspider[fill] <- raw[fill]

        n_valid <- n_valid + sum(!is.na(kegg))
        n_other <- n_other + sum(!is.na(raw) & !has_kegg & !is_csid)
        row_data[[col]] <- kegg
    }

    # Count only CSIDs this call moved into an empty ChemSpider slot, so a
    # second pass, or a curated ChemSpider column, is not reported as routed.
    n_routed <- sum(is.na(prev) & !is.na(chemspider))

    row_data$ChemSpider <- chemspider
    # Place ChemSpider immediately after the first KEGG column.
    nm  <- colnames(row_data)
    nm  <- nm[nm != "ChemSpider"]
    nm  <- append(nm, "ChemSpider", after = match(kegg_cols[1], nm))
    row_data <- row_data[, nm, drop = FALSE]

    message(sprintf(
        "clean_kegg_chemspider: %d valid KEGG, %d ChemSpider routed, %d other dropped (%s)",
        n_valid, n_routed, n_other, paste(kegg_cols, collapse = ", ")))
    row_data
}


#' Column names read as the KEGG compound column besides \code{KEGG} itself
#'
#' The one list of accepted spellings, in preference order. Read by
#' \code{clean_kegg_chemspider()} and \code{canonicalize_kegg_column()}; every
#' other consumer reads the canonical \code{KEGG} column.
#' @noRd
.METAB_KEGG_ALIASES <- c("KEGG_ID", "KEGG ID", "kegg", "kegg_id")


#' Resolve the accepted KEGG column spellings into one \code{KEGG} column
#'
#' Input tables name the KEGG compound column in several ways, but the HMDB
#' fill, enrichment and the report's KEGG mapping all
#' read \code{KEGG}. This makes that column the single source:
#' \itemize{
#'   \item With no \code{KEGG} column, the first alias present (in
#'     \code{.METAB_KEGG_ALIASES} order) is renamed to \code{KEGG}.
#'   \item Every remaining alias then fills \code{KEGG} cells that are empty,
#'     in the same order. A non-empty \code{KEGG} value is never overwritten.
#'   \item Where \code{KEGG} and an alias both hold a value and they differ,
#'     \code{KEGG} is kept and the conflict is reported in one warning per
#'     alias.
#' }
#' Remaining alias columns are left in place: they still carry the source
#' values, and nothing downstream is assumed not to read them.
#'
#' Values are compared as text, so run this after
#' \code{clean_kegg_chemspider()}, which reduces every KEGG-like cell to a bare
#' \code{C#####} id or \code{NA}; otherwise \code{"cpd:C00031"} and
#' \code{"C00031"} would be reported as a conflict.
#'
#' @param row_data data.frame of feature annotations (may have no KEGG column).
#' @return \code{row_data} with a \code{KEGG} column when any accepted KEGG
#'   column was present; unchanged otherwise.
#' @examples
#' rd <- data.frame(feature_id = c("F1", "F2"), KEGG_ID = c("C00031", NA))
#' canonicalize_kegg_column(rd)
canonicalize_kegg_column <- function(row_data) {
    if (is.null(row_data)) return(row_data)
    aliases <- intersect(.METAB_KEGG_ALIASES, colnames(row_data))
    if (length(aliases) == 0) return(row_data)

    if (!"KEGG" %in% colnames(row_data)) {
        colnames(row_data)[colnames(row_data) == aliases[1]] <- "KEGG"
        message("canonicalize_kegg_column: renamed '", aliases[1], "' to 'KEGG'")
        aliases <- aliases[-1]
    }
    if (length(aliases) == 0) return(row_data)

    is_blank <- function(x) is.na(x) | x %in% c("", "NA")
    kegg <- trimws(as.character(row_data$KEGG))
    ids  <- if ("feature_id" %in% colnames(row_data))
        as.character(row_data$feature_id) else as.character(seq_len(nrow(row_data)))

    for (col in aliases) {
        alt   <- trimws(as.character(row_data[[col]]))
        fill  <- is_blank(kegg) & !is_blank(alt)
        clash <- !is_blank(kegg) & !is_blank(alt) & kegg != alt

        if (any(clash)) {
            shown <- utils::head(which(clash), 5)
            warning(sprintf(
                "canonicalize_kegg_column: %d feature(s) have a KEGG id that differs from '%s'; kept the KEGG value. e.g. %s",
                sum(clash), col,
                paste0(ids[shown], " (KEGG ", kegg[shown], " vs ", alt[shown], ")",
                       collapse = "; ")),
                call. = FALSE)
        }
        if (any(fill)) {
            kegg[fill] <- alt[fill]
            message(sprintf("canonicalize_kegg_column: filled %d empty KEGG cell(s) from '%s'",
                            sum(fill), col))
        }
    }

    kegg[is_blank(kegg)] <- NA_character_
    row_data$KEGG <- kegg
    row_data
}


#' Build minimal metadata when no metadata file is provided
#'
#' Infers is_QC and is_blank flags from sample names.
build_minimal_meta <- function(sample_ids) {
  meta <- data.frame(
    sample_id = sample_ids,
    is_QC     = grepl("^QC", sample_ids, ignore.case = TRUE),
    is_blank  = grepl("^Blank", sample_ids, ignore.case = TRUE),
    stringsAsFactors = FALSE
  )
  
  # Create a simple group variable for QC plots
  meta$sample_type <- ifelse(meta$is_blank, "Blank",
                             ifelse(meta$is_QC, "QC", "Sample"))
  meta
}


#' Escape special regex characters in a string
escapeRegex <- function(string) {
  gsub("([\\[\\]\\{\\}\\(\\)\\^\\$\\.\\*\\+\\?\\|\\\\])", "\\\\\\1", string)
}

#' Extract sample filter rules for metabolomics
get_sample_filter_rules_metab <- function(cfg) {
  sf <- cfg$sample_filter
  if (is.null(sf) || !isTRUE(sf$enabled)) return(NULL)
  sf$rules %||% NULL
}


#' Apply simple sample filtering
#'
#' Supports rules like exclude_blanks=TRUE and exclude_qc=TRUE, which read the
#' TRUE/FALSE metadata columns \code{is_blank} and \code{is_QC} through
#' \code{read_flag()}. A rule whose column has a missing or unreadable value
#' stops the run.
#' @param sample_ids Sample ids, in the row order of \code{meta}.
#' @param meta       Sample metadata data.frame.
#' @param rules      The \code{sample_filter$rules} list.
#' @param sample_col Metadata column holding the sample ids.
#' @return Character vector of sample IDs to keep.
apply_sample_filter_metab <- function(sample_ids, meta, rules, sample_col) {
  keep <- rep(TRUE, length(sample_ids))
  
  # An exclusion rule acts on a flag column. A value that is missing or is not
  # a flag cannot say whether its sample should go, so the run stops rather
  # than keep that sample without saying so.
  flagged <- function(column) {
    flag <- read_flag(meta[[column]])
    if (anyNA(flag)) {
      stop(sprintf(paste0(
        "sample_filter: metadata column '%s' must hold TRUE or FALSE for every ",
        "sample (\"TRUE\"/\"FALSE\" or 1/0 are read too), but %d of %d value(s) ",
        "are missing or not a flag. Complete the column, or turn the rule that ",
        "reads it off."), column, sum(is.na(flag)), length(flag)), call. = FALSE)
    }
    flag
  }
  if (isTRUE(rules$exclude_blanks) && "is_blank" %in% colnames(meta)) {
    keep <- keep & !flagged("is_blank")
  }
  
  if (isTRUE(rules$exclude_qc) && "is_QC" %in% colnames(meta)) {
    keep <- keep & !flagged("is_QC")
  }
  
  # Explicit exclude list
  if (!is.null(rules$exclude_samples)) {
    keep <- keep & !(sample_ids %in% rules$exclude_samples)
  }
  
  sample_ids[keep]
}


#' Flag the pooled-QC samples named by the explicit QC config
#'
#' The single reader of \code{qc.qc_flag_column} and \code{qc.qc_flag_value}.
#' Differential abundance, QEA/ssGSEA, clustering, the QC suite's "without QC"
#' subset and the "without QC" diagnostics all take their QC samples from it,
#' so they cannot disagree about which samples are QC.
#'
#' Both keys must be written in the config. With values they name the QC
#' samples; with two explicit \code{null}s they state that the experiment has
#' none. A key that is absent is an error, never "no QC": guessing that would
#' let QC samples into the statistical test of a config that predates the keys.
#'
#' A sample is QC when its value in the configured column equals the configured
#' value, ignoring case and surrounding spaces. Nothing else is inspected: not
#' sample names, not group names, not an \code{is_QC} column that is not the
#' configured one.
#'
#' It only reads: it says nothing when no sample matches, because its callers
#' are often handed a subset of the samples. \code{mod_met_raw()}, which sees
#' every loaded sample once per run, is where that is reported.
#'
#' It deliberately does not cover the separately configured readers:
#' \code{sample_filter.rules.exclude_qc} (the literal \code{is_QC} column) and
#' \code{preprocessing.drift_correction.qc_flag_col}.
#'
#' @param meta   Sample metadata data.frame, or NULL to validate \code{qc_cfg}
#'   alone, before any metadata is loaded.
#' @param qc_cfg The \code{qc:} block of the metabolomics config.
#' @return Logical vector with one value per row of \code{meta}, in its row
#'   order (TRUE = QC sample; a missing value is FALSE). Invisible NULL when
#'   \code{meta} is NULL.
#' @examples
#' meta <- data.frame(sample_id = c("S1", "S2", "P1"),
#'                    treatment = c("A", "pool_A", "QC"))
#' metab_qc_flag_mask(meta, list(qc_flag_column = "treatment", qc_flag_value = "QC"))
#' metab_qc_flag_mask(meta, list(qc_flag_column = NULL, qc_flag_value = NULL))
metab_qc_flag_mask <- function(meta, qc_cfg) {
  how_to <- paste0(
    "Write both keys under modes.metabolomics.qc, in one of two ways.\n",
    "  With pooled QC samples (the metadata column and the value marking them):\n",
    "    qc:\n",
    "      qc_flag_column: \"treatment\"\n",
    "      qc_flag_value: \"QC\"\n",
    "  Without QC samples (say so explicitly):\n",
    "    qc:\n",
    "      qc_flag_column: null\n",
    "      qc_flag_value: null"
  )
  keys    <- c("qc_flag_column", "qc_flag_value")
  missing <- setdiff(keys, names(qc_cfg))
  if (length(missing) > 0L) {
    stop("metabolomics config: qc.", paste(missing, collapse = " and qc."),
         " ", if (length(missing) == 1L) "is" else "are", " not set. ",
         "A missing key is not read as 'no QC samples', because that could ",
         "put QC samples into the differential-abundance test unnoticed.\n",
         how_to, call. = FALSE)
  }

  column <- qc_cfg[["qc_flag_column"]]
  value  <- qc_cfg[["qc_flag_value"]]
  if (is.null(column) != is.null(value)) {
    stop("metabolomics config: qc.qc_flag_column and qc.qc_flag_value must be ",
         "set together or both be null, but only qc.",
         if (is.null(column)) "qc_flag_value" else "qc_flag_column",
         " has a value.\n", how_to, call. = FALSE)
  }

  # A vector here would be recycled against the samples and select the wrong
  # ones without a word, so anything but one column name and one value stops.
  is_one <- function(x) is.atomic(x) && length(x) == 1L && !is.na(x) &&
    nzchar(trimws(as.character(x)))
  if (!is.null(column) && !(is.character(column) && is_one(column) && is_one(value))) {
    stop("metabolomics config: qc.qc_flag_column must be the name of one ",
         "metadata column and qc.qc_flag_value a single value.\n", how_to,
         call. = FALSE)
  }

  if (is.null(meta)) return(invisible(NULL))
  if (is.null(column)) return(rep(FALSE, nrow(meta)))

  if (!column %in% colnames(meta)) {
    stop(sprintf(paste0(
      "metabolomics: qc.qc_flag_column is '%s', but the sample metadata has no ",
      "such column. Available columns: %s. Point qc_flag_column at the column ",
      "that marks the pooled QC samples, or set both QC keys to null if this ",
      "experiment has none."),
      column, paste(colnames(meta), collapse = ", ")), call. = FALSE)
  }

  wanted <- tolower(trimws(as.character(value)))
  found  <- tolower(trimws(as.character(meta[[column]])))
  !is.na(found) & found == wanted
}
