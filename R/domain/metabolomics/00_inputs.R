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
  
  # group-row handling stays here. Since 2026-10-01 the row is detected from
  # the data (first cell "Label"/"Group"/...) instead of trusting
  # has_group_row: with the flag set on a file without that row, the first
  # feature used to be dropped silently. Groups come from the metadata.
  .fc <- if (nrow(inputs$data) > 0) trimws(as.character(inputs$data[1, 1])) else ""
  .has_grp <- isTRUE(grepl("^(label|group|class|condition)s?$", .fc, ignore.case = TRUE))
  if (isTRUE(cfg$input$has_group_row) && !.has_grp)
    message("metabolomics: has_group_row is set but row 1 is a feature ('", .fc, "') -- kept as data")
  if (.has_grp && nrow(inputs$data) > 0) {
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

  # If no contrasts file was provided but the YAML has inline `de.contrasts`
  # strings (the wizard's default), build the contrasts data.frame here so
  # run_metabolomics_de's Factor-column validator has something to chew on.
  # Each string "A - B" becomes one row: Contrast_name = "A_vs_B",
  # Factor = condition_column, Numerator = "A", Denominator = "B".
  if (is.null(inputs$contrasts)) {
    ctr_strs <- cfg$de$contrasts
    if (!is.null(ctr_strs) && length(ctr_strs) > 0) {
      if (is.list(ctr_strs)) ctr_strs <- unlist(ctr_strs, use.names = FALSE)
      condition_col <- cfg$de$condition_column %||%
                       cfg$effects$color %||% "condition"
      rows <- lapply(ctr_strs, function(s) {
        # Split only on a hyphen surrounded by whitespace (" - "). Group names
        # themselves may contain bare hyphens ("Ctrl_Anti-Oligo", "HFD-Control"),
        # so the delimiter is disambiguated by the required surrounding spaces.
        parts <- strsplit(s, "\\s+-\\s+", fixed = FALSE)[[1]]
        if (length(parts) < 2) return(NULL)
        num <- trimws(parts[1]); den <- trimws(parts[length(parts)])
        data.frame(
          Contrast_name = paste0(num, "_vs_", den),
          Factor        = condition_col,
          Numerator     = num,
          Denominator   = den,
          stringsAsFactors = FALSE
        )
      })
      rows <- rows[!vapply(rows, is.null, logical(1))]
      if (length(rows) > 0) {
        inputs$contrasts <- do.call(rbind, rows)
        message(sprintf(
          "metabolomics: built %d-row contrast table from inline de$contrasts (Factor=%s)",
          nrow(inputs$contrasts), condition_col
        ))
      }
    }
  }

  inputs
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

    # If sample_map is provided, map_from and map_to must also be set
    if (!is.null(cfg$files[["sample_map"]]) && nzchar(cfg$files[["sample_map"]] %||% "")) {
        if (is.null(cfg$id_columns$map_from) || is.null(cfg$id_columns$map_to))
            stop("metabolomics: id_columns$map_from and id_columns$map_to are required ",
                 "when files$sample_map is set")
    }

    norm <- cfg$normalization
    if (!is.null(norm)) {
        assert_one_of(norm$sample_norm, "normalization$sample_norm",
                      c("none", "sum", "median", "pqn", "is",
                        "eigenms", "eigenms_forced", "bio_factor"),
                      allow_null = TRUE)
        assert_one_of(norm$transform, "normalization$transform",
                      c("none", "log2", "log10"),
                      allow_null = TRUE)
        assert_one_of(norm$scaling, "normalization$scaling",
                      c("none", "center", "auto", "pareto", "range"),
                      allow_null = TRUE)
        assert_one_of(norm$na_policy, "normalization$na_policy",
                      c("keep", "zero", "min_half", "lod"),
                      allow_null = TRUE)
    }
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
#' @param config  config.
#' @return list(expr_raw, row_data, sample_map, sample_ids)
parse_cd_raw <- function(data_df, config) {
   
    cfg       <- config$modes$metabolomics
    id_cfg    <- cfg$id_columns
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
    feat_ids <- build_feature_ids(data_df, id_cfg, config)

    expr_raw <- coerce_df_to_numeric_matrix(expr_df, rownames_vec = feat_ids,
                                             name = "cd_raw_expr")

    # 6) Row data (annotations)
    annot_cols <- setdiff(all_cols[!area_mask], character(0))
    row_data <- data_df[, annot_cols, drop = FALSE]
    row_data$feature_id <- feat_ids
    row_data <- annotate_hmdb_names(row_data, config)
    row_data <- annotate_identification_level(row_data, id_cfg)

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
#' @param config     config.
#' @param meta    Metadata data.frame (REQUIRED).
#' @return list(expr_raw, row_data, sample_ids)
#' Parse processed wide table → expr_raw + row_data (META-ONLY, minimal)
parse_processed_wide <- function(data_df, config, meta) {
    cfg        <- config$modes$metabolomics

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
    feat_ids <- build_feature_ids(data_df, cfg$id_columns, config)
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
    row_data <- annotate_hmdb_names(row_data, config)
    row_data <- annotate_identification_level(row_data, cfg$id_columns)

    list(
        expr_raw   = expr_raw,
        row_data   = row_data,
        sample_ids = sample_cols
    )
}


# ---- multi_level helpers ----------------------------------------------------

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


#' Normalize CD-raw column names to clean sample IDs
#'
#' Strips "Area: " / "Norm. Area: " prefixes and ".raw (Fnn)" suffixes
#' from data.frame column names. Only touches columns that match the
#' CD-raw pattern; annotation columns are left untouched.
#'
#' @param df data.frame with possibly mixed column name styles.
#' @return data.frame with cleaned column names.
.normalize_cd_area_colnames <- function(df) {
    cn <- colnames(df)
    # Pattern: optional "Norm. " + "Area: " prefix, then sample name,
    # then optional ".raw" + optional " (Fnn)" suffix
    cd_pattern <- "^(Norm[.]\\s*)?Area:\\s*(.+?)([.]raw)?\\s*(\\(F\\d+\\))?$"
    is_cd <- grepl(cd_pattern, cn, perl = TRUE)
    if (!any(is_cd)) return(df)

    clean <- sub(cd_pattern, "\\2", cn, perl = TRUE)
    # Only apply to columns that matched, keep annotation columns unchanged
    cn[is_cd] <- trimws(clean[is_cd])
    colnames(df) <- cn

    # Drop blank/procedure blank columns that may only appear in CD-raw levels
    blank_cols <- grepl("(?i)^(procedure[_]?)?blank", cn)
    if (any(blank_cols)) {
        message("  Dropping ", sum(blank_cols), " blank column(s): ",
                paste(cn[blank_cols], collapse = ", "))
        df <- df[, !blank_cols, drop = FALSE]
    }

    df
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
#' @param config   config.
#' @param meta Optional metadata data.frame (required for \code{"processed_wide"}).
#' @return \code{list(expr_raw, row_data, sample_ids, sample_map)} — identical
#'         contract to \code{parse_cd_raw()}.
parse_multi_level <- function(level_data_list, config, meta) {
  
    cfg        <- config$modes$metabolomics
    level_format <- cfg$input[["level_format"]]
    if (is.null(level_format) || !nzchar(level_format))
        stop("parse_multi_level: cfg$input$level_format is required")

    level_names <- names(level_data_list)

    # Parse each level file with the shared per-file format.
    # Some levels may have CD-raw style column names (e.g.
    # "Norm. Area: Sample.raw (F1)") even when level_format = "processed_wide".
    # Normalize these columns to clean sample names before parsing.
    parsed_levels <- lapply(level_data_list, function(item) {
        df <- .normalize_cd_area_colnames(item$data_df)
        switch(level_format,
            cd_raw         = parse_cd_raw(df, config),
            processed_wide = parse_processed_wide(df, config, meta),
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
#'   \item \code{expr_raw} rows are prefixed with \code{"<Level>__"} to ensure
#'         cross-level uniqueness.  IDs are in \code{RT[rt]_MZ[mz]} format using
#'         the raw (unrounded) coordinates from \code{build_feature_ids()};
#'         no rounding is applied here.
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

    for (i in seq_along(parsed_levels)) {
        p  <- parsed_levels[[i]]
        lv <- level_names[i]
        
        expr_mat <- p$expr_raw[, ref_ids, drop = FALSE]
        
        prefixed_ids <- paste0(lv, "__", rownames(expr_mat))
        rownames(expr_mat) <- prefixed_ids
        expr_list[[i]] <- expr_mat
        
        rd <- p$row_data
        
        raw_ids <- rd$feature_id
        rd$feature_id <- prefixed_ids
        rd$feature_id_orig <- prefixed_ids
        rd$Source_File <- lv
        rd$identification_level <- suppressWarnings(
          as.integer(sub("^Level_(\\d+)$", "\\1", lv, perl = TRUE))
        )

        # ── Expression matrix ────────────────────────────────────────────────
        # Reorder columns to canonical ref_ids order; prefix rownames with the
        # level label to guarantee cross-level uniqueness after rbind.
        # expr_mat                <- p$expr_raw[, ref_ids, drop = FALSE]
        # rownames(expr_mat)      <- paste0(lv, "__", rownames(expr_mat))
        # expr_list[[i]]          <- expr_mat
        # 
        # # ── row_data ─────────────────────────────────────────────────────────
        # rd <- p$row_data
        # 
        # rd$feature_id <- paste0(lv, "__", rd$feature_id)
        # rd$feature_id_orig <- rd$feature_id
        # 
        # rd$feature_id <- paste0(lv, "__", rd$feature_id)
        # rd$Source_File <- lv
        # rd$identification_level <- suppressWarnings(
        #   as.integer(sub("^Level_(\\d+)$", "\\1", lv, perl = TRUE))
        # )
        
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
#' Constructs IDs in the form \code{RT[rt]_MZ[mz]} using the raw (unrounded)
#' numeric values from \code{rt_col} and \code{mz_col}.  Per-row fallback to
#' \code{name_col} or a generic index when either coordinate is missing.
#'
#' When \code{feature_id_col} is present the unmodified source string is
#' attached as an attribute on the returned vector:
#' \describe{
#'   \item{\code{original_id}}{Character vector of the raw source strings.}
#' }
#'
#' @param data_df  Source data frame.
#' @param id_cfg   id_columns sub-config.
#' @param config   (Optional) full pipeline config.  When provided, enables
#'                 HMDB → compound name resolution via the bundled lookup table
#'                 at \code{resolve_raw_path(config, "hmdb_compound_names.tsv")}.
#'                 When NULL, HMDB resolution is silently skipped.
build_feature_ids <- function(data_df, id_cfg, config = NULL) {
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
    mz_vals <- if (has_mz) as.numeric(data_df[[mz_col]]) else rep(NA_real_, nr)
    rt_vals <- if (has_rt) as.numeric(data_df[[rt_col]]) else rep(NA_real_, nr)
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
    raw_names <- as.character(data_df[[fid_col]])
    raw_names <- ifelse(is.na(raw_names) | raw_names == "",
                        make_rt_mz_ids(), raw_names)
    ids <- make.unique(raw_names, sep = "_dup")
    orig <- make_rt_mz_ids()
    # Resolve HMDB IDs to compound names if original_id is just "feature_N"
    if (!is.null(config) &&
        all(grepl("^feature_\\d+$", orig[!is.na(orig)]))) {
      hmdb_lookup <- resolve_raw_path(config, "hmdb_compound_names.tsv")
      if (file.exists(hmdb_lookup)) {
        hmdb_db <- tryCatch(
          utils::read.delim(hmdb_lookup, stringsAsFactors = FALSE),
          error = function(e) NULL
        )
        if (!is.null(hmdb_db) && all(c("HMDB", "Name") %in% colnames(hmdb_db))) {
          idx <- match(ids, hmdb_db$HMDB)
          resolved <- hmdb_db$Name[idx]
          has_name <- !is.na(resolved) & resolved != ""
          orig[has_name] <- resolved[has_name]
          # Keep HMDB ID for unresolved
          orig[!has_name] <- ids[!has_name]
          message("  Resolved ", sum(has_name), "/", length(ids),
                  " HMDB IDs to compound names")
        }
      }
    }
    attr(ids, "original_id") <- orig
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


#' Resolve effective metabolomics sample-filter settings (mode-aware defaults)
#'
#' Policy (project requirement): QC/pool samples must appear in the QC
#' diagnostics but not in the biological report.  The mechanism is the two-phase
#' filter (keep pools through normalization + QC, drop them from
#' \code{met_corrected} onward).  Because the web wizard writes fixed,
#' non-editable placeholders (\code{sample_filter.enabled: false},
#' \code{rules.exclude_qc: false}, and no \code{exclude_after_norm}), those
#' defaults are decided here in code instead:
#'
#' \itemize{
#'   \item \strong{Full Analysis} (\code{preprocessing$chosen_norm} set to a real
#'         method): \code{exclude_after_norm = TRUE} and \code{exclude_qc = TRUE}
#'         — pools kept for normalization + QC diagnostics, then removed.
#'   \item \strong{QC-Only / Review} (\code{chosen_norm} is null/"null"/"none"):
#'         both \code{FALSE} — pools retained everywhere in the QC report.
#' }
#'
#' \code{exclude_blanks} defaults to TRUE, and any \code{exclude_samples} list is
#' preserved.  Filtering is always treated as enabled so these defaults take
#' effect regardless of the wizard's \code{enabled: false} placeholder.
#'
#' @param cfg_mode The metabolomics mode config
#'   (\code{config$modes$metabolomics}).
#' @return list(enabled = TRUE, exclude_after_norm = <logical>, rules = <list>).
resolve_sample_filter_metab <- function(cfg_mode) {
  sf    <- cfg_mode$sample_filter %||% list()
  rules <- sf$rules %||% list()

  cn <- cfg_mode$preprocessing$chosen_norm
  qc_only <- is.null(cn) ||
    (is.character(cn) && tolower(trimws(cn)) %in% c("", "null", "none", "na"))

  if (qc_only) {
    exclude_after_norm <- FALSE
    rules$exclude_qc   <- FALSE
  } else {
    exclude_after_norm <- TRUE
    rules$exclude_qc   <- TRUE
  }

  if (is.null(rules$exclude_blanks)) rules$exclude_blanks <- TRUE

  message(sprintf(
    "resolve_sample_filter_metab: mode=%s -> exclude_after_norm=%s, exclude_qc=%s",
    if (qc_only) "QC-Only" else "Full", exclude_after_norm, rules$exclude_qc
  ))

  list(enabled = TRUE, exclude_after_norm = exclude_after_norm, rules = rules)
}


#' Apply simple sample filtering
#'
#' Supports rules like exclude_blanks=TRUE and exclude_qc=TRUE.
#' @return Character vector of sample IDs to keep.
apply_sample_filter_metab <- function(sample_ids, meta, rules, sample_col) {
  keep <- rep(TRUE, length(sample_ids))
  
  if (isTRUE(rules$exclude_blanks) && "is_blank" %in% colnames(meta)) {
    keep <- keep & !meta$is_blank
  }
  
  if (isTRUE(rules$exclude_qc) && "is_QC" %in% colnames(meta)) {
    keep <- keep & !meta$is_QC
  }
  
  # Explicit exclude list
  if (!is.null(rules$exclude_samples)) {
    keep <- keep & !(sample_ids %in% rules$exclude_samples)
  }
  
  sample_ids[keep]
}

#' Annotate row_data with a per-feature Schymanski identification level
#'
#' Detects a "Level" column (Compound Discoverer exports that carry per-row
#' identification confidence, e.g. Schymanski levels 1-5) and standardizes it
#' into \code{row_data$identification_level} (integer, NA when absent/unparseable).
#' This is the same column name already produced for the "multi_level" input
#' format (one level per file, derived from the filename) — using the same
#' name here means every downstream consumer (filter_by_level(), the report,
#' DE, enrichment) can treat both input styles identically.
#'
#' A no-op (identification_level left absent) when no level column is found —
#' existing configs without a Level column are completely unaffected.
#'
#' @param row_data data.frame with feature annotations.
#' @param id_cfg   id_columns sub-config (may contain \code{level_col} override).
#' @return row_data, with identification_level added when a level column is found.
annotate_identification_level <- function(row_data, id_cfg) {
  if ("identification_level" %in% colnames(row_data)) return(row_data)

  level_col <- id_cfg$level_col
  if (is.null(level_col)) {
    candidates <- colnames(row_data)[tolower(colnames(row_data)) %in%
                                        c("level", "identification level", "id_level",
                                          "schymanski_level", "schymanski level")]
    if (length(candidates) == 0) return(row_data)
    level_col <- candidates[1]
  }
  if (!level_col %in% colnames(row_data)) return(row_data)

  raw <- suppressWarnings(as.integer(trimws(as.character(row_data[[level_col]]))))
  n_total <- length(raw)
  n_valid <- sum(!is.na(raw) & raw %in% 1:5)
  raw[!is.na(raw) & !(raw %in% 1:5)] <- NA_integer_

  message(sprintf("metabolomics: parsed identification_level from column '%s' (%d/%d rows valid, levels 1-5)",
                  level_col, n_valid, n_total))

  row_data$identification_level <- raw
  row_data
}


#' Filter a vector of feature_ids down to a set of identification levels
#'
#' Central helper used by every report section / DE call that needs to
#' restrict analysis to specific Schymanski identification levels (e.g.
#' levels 1 & 2 only). When \code{row_data} has no identification_level
#' column (older inputs, or configs without a Level column), this is a no-op
#' and returns \code{feature_ids} unchanged — restricting by level is only
#' possible when the data actually carries that information.
#'
#' @param row_data    data.frame with feature_id + identification_level columns.
#' @param feature_ids Character vector of feature IDs to filter.
#' @param levels      "all" / NULL (no filtering), or an integer vector of
#'                     levels to keep (e.g. \code{c(1, 2)}).
#' @return Character vector: the subset of feature_ids passing the filter,
#'         in their original relative order.
filter_by_level <- function(row_data, feature_ids, levels) {
  if (is.null(levels) || identical(levels, "all")) return(feature_ids)
  if (is.null(row_data) || !"identification_level" %in% colnames(row_data)) return(feature_ids)

  levels <- as.integer(unlist(levels))
  keep_ids <- row_data$feature_id[row_data$identification_level %in% levels]
  feature_ids[feature_ids %in% keep_ids]
}


#' Annotate row_data with metabolite names from HMDB lookup table
#'
#' If row_data already has a populated Name column, this is a no-op.
#' Otherwise, looks up feature IDs in the bundled HMDB compound names table
#' at {project$dir}/data/hmdb_compound_names.tsv.
#' For non-HMDB feature IDs (already human-readable names), uses the ID itself.
#'
#' @param row_data  data.frame with at least a feature_id column.
#' @param config    Full pipeline config (for project$dir path).
#' @return row_data with a Name column populated.
annotate_hmdb_names <- function(row_data, config) {
  # Skip if Name column already exists and is mostly populated
  if ("Name" %in% colnames(row_data)) {
    n_populated <- sum(!is.na(row_data$Name) & nzchar(trimws(row_data$Name)))
    if (n_populated > nrow(row_data) * 0.5) return(row_data)
  }
  
  feat_ids <- as.character(row_data$feature_id)
  is_hmdb <- grepl("^HMDB[0-9]+$", feat_ids)
  
  # For non-HMDB IDs, the feature ID is itself a name
  names_out <- ifelse(is_hmdb, NA_character_, feat_ids)
  
  # Look for bundled lookup table
  lookup_path <- resolve_raw_path(config, "hmdb_compound_names.tsv")
  
  if (file.exists(lookup_path)) {
    lookup <- utils::read.delim(lookup_path, stringsAsFactors = FALSE)
    if (all(c("HMDB", "Name") %in% colnames(lookup))) {
      lut <- stats::setNames(lookup$Name, lookup$HMDB)
      hmdb_ids <- feat_ids[is_hmdb]
      matched <- lut[hmdb_ids]
      names_out[is_hmdb] <- ifelse(is.na(matched), hmdb_ids, matched)
      n_annotated <- sum(!is.na(matched))
      n_hmdb <- sum(is_hmdb)
      message(sprintf("metabolomics: annotated %d/%d HMDB features with compound names.",
                      n_annotated, n_hmdb))
    }
  } else {
    # No lookup available — use HMDB IDs as-is
    names_out[is_hmdb] <- feat_ids[is_hmdb]
  }
  
  row_data$Name <- names_out
  row_data
}