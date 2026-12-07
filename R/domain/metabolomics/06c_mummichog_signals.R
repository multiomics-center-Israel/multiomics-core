# R/domain/metabolomics/06c_mummichog_signals.R
#
# Mummichog "all signals" input (added 2026-11-18).
#
# The main pipeline runs on the curated / validated metabolite file. Mummichog
# does not need identifications -- it needs every detected signal (m/z, RT,
# Reference Ion). When enrichment$mummichog$signal_files (or signal_dir) is
# set, this module:
#   1. reads the Compound Discoverer level exports (Level 1 Compounds,
#      Level 2-4 "Best Candidates", Level 5 Compounds -- "All Candidates" files
#      are always skipped), tags every row with its Level (from the filename),
#   2. merges them and removes signals present in more than one level
#      (same m/z + RT -> keep the best = lowest level),
#   3. writes mummichog_signals.csv (+ a duplicate log),
#   4. runs the SAME preprocessing (sample filter, detection filter, chosen
#      normalisation, log) and limma DE as the main pipeline on this signal set,
# and returns list(pre, de_res) that the enrichment module feeds to mummichog
# instead of the validated-file DE. Everything else in the pipeline is
# unaffected. With no signal files configured it returns NULL and mummichog
# keeps its previous behaviour (runs on the main data file).
#
# Config (under modes$metabolomics$enrichment$mummichog):
#   signal_files: [ "path/Level 1 Compounds.xlsx", ... ]   # optional
#   signal_dir:   "path/to/Arranged"                        # optional
#   signal_rt_tol: 0.02   # min, RT tolerance for cross-level duplicates
#   signal_mz_ppm: 5      # ppm, m/z tolerance for cross-level duplicates


#' Resolve the configured mummichog signal files (absolute paths)
#' @return character vector (possibly empty)
resolve_mummichog_signal_files <- function(config) {
    mcfg  <- config$modes$metabolomics$enrichment$mummichog %||% list()
    files <- as.character(unlist(mcfg$signal_files %||% character(0)))
    files <- files[!is.na(files) & nzchar(trimws(files))]

    sdir <- mcfg$signal_dir
    if (!is.null(sdir) && length(sdir) && nzchar(sdir)) {
        d <- if (dir.exists(sdir)) sdir else resolve_raw_path(config, sdir)
        if (dir.exists(d)) {
            files <- c(files, list.files(d, pattern = "\\.(xlsx|xls|csv|tsv|txt)$",
                                         full.names = TRUE, ignore.case = TRUE))
        } else {
            warning("mummichog signals: signal_dir not found: ", sdir)
        }
    }
    if (length(files) == 0) return(character(0))

    files <- vapply(files, function(f) {
        if (file.exists(f)) normalizePath(f, mustWork = FALSE)
        else resolve_raw_path(config, f)
    }, character(1), USE.NAMES = FALSE)

    miss <- files[!file.exists(files)]
    if (length(miss))
        warning("mummichog signals: file(s) not found, skipped: ",
                paste(basename(miss), collapse = ", "))
    files <- files[file.exists(files)]

    b <- basename(files)
    keep <- !grepl("all[ _.-]*candidates", b, ignore.case = TRUE) &  # never the All-Candidates exports
            !startsWith(b, "~$")                                     # Excel lock files
    unique(files[keep])
}


#' Level number from a file name ("Level 3 Compounds Best Candidates.xlsx" -> 3)
.signal_level_from_name <- function(path) {
    b <- tolower(basename(path))
    if (!grepl("level[ _.-]*[0-9]", b)) return(NA_integer_)
    as.integer(sub(".*?level[ _.-]*([0-9]).*", "\\1", b, perl = TRUE))
}


#' Read + merge the level files into one wide table with a Level column
#'
#' @return data.frame (annotation columns + sample columns + Level,
#'         Levels_found) with attribute "duplicate_log".
build_mummichog_signal_table <- function(files, config) {
    id_cfg <- config$modes$metabolomics$id_columns %||% list()
    mz_col <- id_cfg$mz_col %||% "m/z"
    rt_col <- id_cfg$rt_col %||% "RT [min]"
    mcfg   <- config$modes$metabolomics$enrichment$mummichog %||% list()
    rt_tol <- as.numeric(mcfg$signal_rt_tol %||% 0.02)
    mz_ppm <- as.numeric(mcfg$signal_mz_ppm %||% 5)

    parts <- lapply(seq_along(files), function(i) {
        f  <- files[i]
        df <- read_metab_file(f)
        df <- .normalize_cd_area_colnames(df)
        if (!all(c(mz_col, rt_col) %in% colnames(df))) {
            warning("mummichog signals: '", basename(f), "' has no '", mz_col,
                    "' / '", rt_col, "' column -- skipped")
            return(NULL)
        }
        lvl <- .signal_level_from_name(f)
        if ("Level" %in% colnames(df) && is.na(lvl)) {
            lvl_vec <- suppressWarnings(as.integer(df$Level))
        } else {
            lvl_vec <- rep(lvl, nrow(df))
        }
        # Merged features have RT like "1.337_2.301" -> use the first value
        rt_raw <- as.character(df[[rt_col]])
        n_merged <- sum(grepl("_", rt_raw), na.rm = TRUE)
        if (n_merged > 0)
            message("mummichog signals: ", basename(f), ": ", n_merged,
                    " merged-RT value(s) (e.g. '", rt_raw[grepl("_", rt_raw)][1],
                    "') -> first RT used")
        df[[rt_col]] <- suppressWarnings(as.numeric(sub("_.*$", "", rt_raw)))
        df[[mz_col]] <- suppressWarnings(as.numeric(as.character(df[[mz_col]])))
        df$Level       <- lvl_vec
        df$Source_File <- basename(f)
        df$.file_idx   <- i
        df$.row_idx    <- seq_len(nrow(df))
        message("mummichog signals: ", basename(f), " -> ", nrow(df),
                " signals (Level ", ifelse(is.na(lvl), "?", lvl), ")")
        df
    })
    parts <- Filter(Negate(is.null), parts)
    if (length(parts) == 0) stop("mummichog signals: no usable signal files")

    # Union of columns; a column missing from one file (e.g. HMDB/KEGG/CAS,
    # only in Level 1) is filled with NA.
    all_cols <- Reduce(union, lapply(parts, colnames))
    parts <- lapply(parts, function(df) {
        for (cc in setdiff(all_cols, colnames(df))) df[[cc]] <- NA
        df[, all_cols, drop = FALSE]
    })
    sig <- do.call(rbind, parts)
    sig <- sig[!is.na(sig[[mz_col]]), , drop = FALSE]

    # ---- cross-level duplicates: same m/z (ppm) and RT (min) ------------------
    # best level first (NA last), then file / row order
    o   <- order(ifelse(is.na(sig$Level), Inf, sig$Level), sig$.file_idx, sig$.row_idx)
    sig <- sig[o, , drop = FALSE]
    n   <- nrow(sig)
    keep_of <- rep(NA_integer_, n)     # index (in sig) of the row each row duplicates
    mz <- sig[[mz_col]]; rt <- sig[[rt_col]]
    kept_idx <- integer(0)
    for (i in seq_len(n)) {
        if (length(kept_idx)) {
            hit <- kept_idx[abs(mz[kept_idx] - mz[i]) <= mz[i] * mz_ppm * 1e-6 &
                            (is.na(rt[i]) | is.na(rt[kept_idx]) |
                             abs(rt[kept_idx] - rt[i]) <= rt_tol)]
            # only a duplicate when it comes from a DIFFERENT file (within one
            # export, CD already reports distinct features)
            hit <- hit[sig$.file_idx[hit] != sig$.file_idx[i]]
            if (length(hit)) { keep_of[i] <- hit[1]; next }
        }
        kept_idx <- c(kept_idx, i)
    }
    is_dup <- !is.na(keep_of)

    # Levels_found: every level a kept signal appeared in (e.g. "1;3")
    lv_found <- as.character(sig$Level)
    for (k in kept_idx) {
        d <- which(keep_of == k)
        if (length(d)) lv_found[k] <- paste(sort(unique(sig$Level[c(k, d)])), collapse = ";")
    }
    sig$Levels_found <- lv_found

    dup_log <- NULL
    if (any(is_dup)) {
        dup_log <- data.frame(
            Name           = if ("Name" %in% colnames(sig)) sig$Name[is_dup] else NA,
            mz             = mz[is_dup],
            RT             = rt[is_dup],
            Level          = sig$Level[is_dup],
            Source_File    = sig$Source_File[is_dup],
            kept_Name      = if ("Name" %in% colnames(sig)) sig$Name[keep_of[is_dup]] else NA,
            kept_Level     = sig$Level[keep_of[is_dup]],
            kept_Source    = sig$Source_File[keep_of[is_dup]],
            stringsAsFactors = FALSE
        )
    }

    out <- sig[!is_dup, , drop = FALSE]
    out <- out[order(out$.file_idx, out$.row_idx), , drop = FALSE]
    out$.file_idx <- NULL; out$.row_idx <- NULL
    rownames(out) <- NULL

    tab <- table(factor(out$Level, levels = sort(unique(out$Level))), useNA = "ifany")
    message("mummichog signals: ", nrow(out), " unique signals (",
            paste0("L", names(tab), "=", as.integer(tab), collapse = ", "), "); ",
            sum(is_dup), " cross-level duplicate(s) removed")
    attr(out, "duplicate_log") <- dup_log
    out
}


#' Build the mummichog signal set and run preprocessing + DE on it
#'
#' @param config  Full pipeline config.
#' @param inputs  metab_inputs (metadata, contrasts, sample_map are reused).
#' @param out_dir Metabolomics output dir.
#' @return NULL when no signal files are configured, else
#'         list(pre, de_res, signals, files, n_by_level, csv).
build_mummichog_signal_set <- function(config, inputs, out_dir) {
    mcfg <- config$modes$metabolomics$enrichment$mummichog %||% list()
    enr  <- config$modes$metabolomics$enrichment %||% list()
    if (!isTRUE(enr$run_enrichment) || !isTRUE(mcfg$enabled)) return(NULL)

    files <- resolve_mummichog_signal_files(config)
    if (length(files) == 0) return(NULL)
    message("mummichog signals: building signal set from ", length(files), " file(s)")

    sig <- build_mummichog_signal_table(files, config)

    sig_dir <- file.path(out_dir, "mummichog_enrichment")
    dir.create(sig_dir, recursive = TRUE, showWarnings = FALSE)
    csv <- file.path(sig_dir, "mummichog_signals.csv")
    utils::write.csv(sig, csv, row.names = FALSE, na = "")
    dl <- attr(sig, "duplicate_log")
    if (!is.null(dl))
        utils::write.csv(dl, file.path(sig_dir, "mummichog_signals_duplicates_removed.csv"),
                         row.names = FALSE, na = "")
    message("mummichog signals: written ", csv)

    # ---- same preprocessing as the main pipeline -------------------------------
    cfg_sig <- config
    cfg_sig$modes$metabolomics$input$format        <- "processed_wide"
    cfg_sig$modes$metabolomics$input$has_group_row <- FALSE
    cfg_sig$modes$metabolomics$id_columns$level_col <- "Level"

    inp <- inputs
    inp$data   <- sig
    inp$format <- "processed_wide"

    work_dir <- file.path(sig_dir, "signals_preprocessing")
    dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)

    raw      <- mod_met_raw(inp, cfg_sig)
    filtered <- mod_met_filtered(raw, cfg_sig)
    logged   <- mod_met_log(filtered, cfg_sig)

    chosen <- tolower(cfg_sig$modes$metabolomics$preprocessing$chosen_norm %||% "pqn")
    norm <- switch(chosen,
        tss            = list(tss    = mod_met_normalize_linear(filtered, "tss", cfg_sig)),
        pqn            = list(pqn    = mod_met_normalize_linear(filtered, "pqn", cfg_sig)),
        median         = list(median = mod_met_normalize_log(logged, cfg_sig)),
        eigenms        = list(eig    = mod_met_normalize_eigenms(filtered, cfg_sig)),
        eigenms_forced = list(eigf   = mod_met_normalize_eigenms_forced(filtered, cfg_sig)),
        bio_factor     = list(bio    = mod_met_normalize_bio_factor(filtered, cfg_sig)),
        stop("mummichog signals: unknown chosen_norm '", chosen, "'")
    )
    corrected <- mod_met_corrected(
        norm_tss            = norm$tss,
        norm_median         = norm$median,
        norm_pqn            = norm$pqn,
        logged              = logged,
        meta                = logged$meta,
        out_dir             = work_dir,
        config              = cfg_sig,
        norm_eigenms        = norm$eig,
        norm_eigenms_forced = norm$eigf,
        norm_bio_factor     = norm$bio
    )

    bio_ids <- colnames(corrected$mat)
    .to_bio <- function(m) m[, bio_ids[bio_ids %in% colnames(m)], drop = FALSE]
    pre <- list(
        expr_raw  = .to_bio(raw$expr_raw),
        expr_filt = .to_bio(filtered$mat),
        expr_log  = .to_bio(logged$mat),
        expr_work = corrected$mat,
        meta      = corrected$meta,
        row_data  = corrected$row_data,
        info      = list(mode = "metabolomics",
                         n_features_raw  = nrow(raw$expr_raw),
                         n_features_filt = nrow(filtered$mat),
                         n_samples       = ncol(corrected$mat))
    )
    message("mummichog signals: ", nrow(raw$expr_raw), " signals -> ",
            nrow(filtered$mat), " after detection filter; ", ncol(corrected$mat),
            " samples")

    de_res <- run_metabolomics_de(pre, cfg_sig, inputs$contrasts)

    lv <- pre$row_data$identification_level %||% pre$row_data$Level
    n_by_level <- if (!is.null(lv)) table(Level = lv, useNA = "ifany") else NULL

    list(pre        = pre,
         de_res     = de_res,
         files      = basename(files),
         n_signals  = nrow(sig),
         n_filtered = nrow(filtered$mat),
         n_by_level = n_by_level,
         csv        = csv)
}
