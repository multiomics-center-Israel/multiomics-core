# R/domain/metabolomics/03_differential.R
#
# Differential expression analysis for metabolomics data.
# Supports limma, Welch t-test, and Wilcoxon rank-sum methods.
#
# Operates on the standard pre-processing contract (expr_work, meta).
# Returns a wide-format summary_df compatible with the DE contract.
#
# Contrast loading follows the RNA/proteomics standard: structured table from
# files$contrasts (CSV/TSV with Contrast_name, Factor, Numerator, Denominator)
# loaded via load_omics_inputs(config, mode = "metabolomics").
#
# Reuses: assert_numeric_matrix, assert_one_of, normalize_contrast_name, %||%


# ---- local helpers -----------------------------------------------------------

#' Vectorised logical coercion (NA -> FALSE)
#' @keywords internal
isTRUE_vec <- function(x) {
  out <- as.logical(x)
  out[is.na(out)] <- FALSE
  out
}


#' Resolve the metadata column that defines sample pairing/blocking (or NULL)
#'
#' Honors an explicit \code{de$pairing_column} (or \code{de$pair_column});
#' otherwise auto-detects a conventionally named column
#' (\code{pair_id} / \code{pair} / \code{pairing}). Returns NULL when none is
#' present — which yields the standard unpaired analysis.
#' @keywords internal
resolve_pairing_column_metab <- function(de_cfg, meta) {
  cols  <- colnames(meta)
  norm  <- function(x) gsub("[^a-z0-9]", "", tolower(x))   # Pair_id / pair id / PAIR-ID -> "pairid"
  explicit <- de_cfg$pairing_column %||% de_cfg$pair_column
  if (!is.null(explicit) && nzchar(explicit)) {
    if (explicit %in% cols) return(explicit)
    ci <- cols[norm(cols) == norm(explicit)]
    if (length(ci) > 0) return(ci[1])
    warning("DE: pairing_column '", explicit,
            "' not found in metadata; running unpaired.")
    return(NULL)
  }
  # auto-detect: pair_id / pair / pairing, ignoring case, spaces, "_" and "-"
  for (cand in c("pairid", "pair", "pairing")) {
    hit <- cols[norm(cols) == cand]
    if (length(hit) > 0) return(hit[1])
  }
  # Something that looks like a pairing column was NOT recognised: say so
  # instead of silently analysing a paired experiment as unpaired.
  maybe <- cols[grepl("pair|subject|donor|patient", cols, ignore.case = TRUE)]
  if (length(maybe) > 0)
    warning("DE: metadata column(s) '", paste(maybe, collapse = "', '"),
            "' may define a paired design but are not used for pairing. ",
            "Name the column pair_id, or set de: pairing_column: \"", maybe[1],
            "\" in the config. Running unpaired.", call. = FALSE)
  NULL
}


#' Is a pairing vector a valid, crossed (non-confounded) block for these groups?
#'
#' Requires: no missing pair labels, >= 2 distinct blocks, >= 2 conditions, and
#' every block present in >= 2 conditions (pairing crossed with condition, not
#' nested/confounded). Returns FALSE (=> fall back to unpaired) whenever a paired
#' design would be invalid — e.g. an unpaired ND-vs-MM subset where the MM
#' samples carry no pair label, or an all-three-groups run where MM samples are
#' unpaired singletons.
#' @keywords internal
.pairing_block_valid <- function(pair_vals, condition) {
  pv <- trimws(as.character(pair_vals))
  if (any(is.na(pv) | !nzchar(pv))) return(FALSE)
  if (length(unique(pv)) < 2) return(FALSE)
  tab <- table(pv, as.character(condition))
  if (ncol(tab) < 2) return(FALSE)
  spans <- rowSums(tab > 0)
  if (any(spans < 2)) return(FALSE)
  TRUE
}


#' Filter a matrix + metadata to biological samples only (exclude QC/blanks)
#'
#' Removes samples whose \code{condition_col} value matches "qc" or "blank"
#' (case-insensitive), plus any rows flagged by \code{is_QC} or \code{is_blank}
#' metadata columns.
#'
#' @param mat           Numeric matrix (features x samples).
#' @param meta          data.frame with at least \code{sample_col} and
#'                      \code{condition_col}.
#' @param condition_col Column in meta identifying experimental groups.
#' @param sample_col    Column in meta identifying sample IDs.
#' @param label         Character label for log messages.
#' @return list(mat, meta, condition) — filtered matrix, metadata, and factor.
#' @keywords internal
filter_to_biological <- function(mat, meta, condition_col, sample_col,
                                 label = "metabolomics") {
  is_bio <- identify_biological_samples(meta, condition_col, sample_col)

  n_excluded <- sum(!is_bio)
  if (n_excluded > 0L) {
    message(sprintf(
      "%s: excluding %d non-biological sample(s) (QC/blank); retaining %d",
      label, n_excluded, sum(is_bio)
    ))
    keep_ids <- meta[[sample_col]][is_bio]
    mat  <- mat[, keep_ids, drop = FALSE]
    meta <- meta[is_bio, , drop = FALSE]
  }

  list(mat = mat, meta = meta, condition = factor(meta[[condition_col]]))
}

#' Identify which samples are biological (i.e. not QC/blank)
#'
#' Shared detection logic used by \code{filter_to_biological()} and by any
#' report/summary code that lists experimental groups or contrasts — QC and
#' blank samples are only ever relevant to the dedicated QC diagnostics
#' section, and should never appear as a comparison group elsewhere (exec
#' summary group counts, pipeline summary, PowerPoint, etc.).
#'
#' @param meta          data.frame with at least \code{sample_col} and
#'                      \code{condition_col}.
#' @param condition_col Column in meta identifying experimental groups.
#' @param sample_col    Column in meta identifying sample IDs.
#' @return Logical vector, one entry per row of \code{meta}; TRUE = biological.
#' @keywords internal
identify_biological_samples <- function(meta, condition_col, sample_col) {
  condition_vals <- trimws(as.character(meta[[condition_col]]))
  sample_vals    <- trimws(as.character(meta[[sample_col]]))

  is_qc_or_blank_condition <- grepl("(^|_)(qc|blank|blanks)($|_)",
                                    condition_vals, ignore.case = TRUE)
  is_qc_sample <- grepl("^QC", sample_vals, ignore.case = TRUE)

  is_bio <- !(is_qc_or_blank_condition | is_qc_sample)

  if ("is_QC" %in% colnames(meta))
    is_bio <- is_bio & !isTRUE_vec(meta[["is_QC"]])
  if ("is_blank" %in% colnames(meta))
    is_bio <- is_bio & !isTRUE_vec(meta[["is_blank"]])

  is_bio
}

# ---- pre-computed DE loader --------------------------------------------------

#' Load pre-computed metabolomics DE tables from config$files$de_table
#'
#' Reads CSV files with columns: FC, log2(FC), raw.pval, -log10(p).
#' Builds a summary_df conforming to the DE contract.
#'
#' @param config Full pipeline config.
#' @return list conforming to the DE contract: summary_df, method, de_tables
load_precomputed_metabolomics_de <- function(config) {
  cfg <- config$modes$metabolomics
  de_cfg <- cfg$de %||% list()
  
  de_files <- cfg$files$de_table
  if (is.list(de_files)) de_files <- unlist(de_files)
  
  padj_cutoff <- de_cfg$p_cutoff %||% 0.05
  linear_fc   <- de_cfg$linear_fc_cutoff %||% 1.5
  log2fc_cut  <- log2(linear_fc)
  
  # Derive contrast labels from file names
  contrast_labels <- vapply(de_files, function(f) {
    bn <- tools::file_path_sans_ext(basename(f))
    sub("^de_", "", bn)
  }, character(1), USE.NAMES = FALSE)
  
  de_tables <- list()
  for (i in seq_along(de_files)) {
    abs_path <- resolve_raw_path(config, de_files[i])
    if (!file.exists(abs_path)) {
      stop("Pre-computed DE table not found: ", abs_path)
    }
    
    raw <- read_table_auto(abs_path)
    
    # Map columns to standard names
    cn <- colnames(raw)
    
    # Feature IDs: unnamed first column (readr: "...1", base R: "X", or "")
    id_col_idx <- match(TRUE, cn %in% c("...1", "", "X", "V1"))
    feat_ids <- if (!is.na(id_col_idx)) {
      as.character(raw[[id_col_idx]])
    } else {
      rownames(raw)
    }
    
    # logFC: try common column name variants
    logfc_col <- cn[cn %in% c("log2(FC)", "log2.FC.", "logFC", "log2FC")][1]
    logfc_vals <- if (!is.na(logfc_col)) as.numeric(raw[[logfc_col]]) else NA_real_
    
    # P-value: try common column name variants
    pval_col <- cn[cn %in% c("raw.pval", "P.Value", "pvalue", "PValue", "p.value")][1]
    pval_vals <- if (!is.na(pval_col)) as.numeric(raw[[pval_col]]) else NA_real_
    
    tbl <- data.frame(
      feature_id = feat_ids,
      logFC      = logfc_vals,
      P.Value    = pval_vals,
      stringsAsFactors = FALSE
    )
    tbl$AveExpr <- NA_real_
    tbl$adj.P.Val <- stats::p.adjust(tbl$P.Value, method = "BH")
    
    de_tables[[contrast_labels[i]]] <- tbl
    message("  Loaded ", nrow(tbl), " features from ", basename(de_files[i]),
            " (label: ", contrast_labels[i], ")")
  }
  
  # Build summary_df with full outer join (tables may have different features)
  all_features <- unique(unlist(lapply(de_tables, function(t) t$feature_id)))
  summary_df <- data.frame(feature_id = all_features, stringsAsFactors = FALSE)
  
  for (ctr in names(de_tables)) {
    tbl <- de_tables[[ctr]]
    idx <- match(summary_df$feature_id, tbl$feature_id)
    
    # Signed linear FC from logFC (same transform as build_de_summary)
    lfc <- tbl$logFC[idx]
    linear_fc_signed <- ifelse(lfc >= 0, 2^lfc, -(2^abs(lfc)))
    
    summary_df[[paste0("linearFC.", ctr)]] <- signif(linear_fc_signed, 3)
    summary_df[[paste0("AveExpr.", ctr)]]  <- tbl$AveExpr[idx]
    summary_df[[paste0("pvalue.", ctr)]]   <- tbl$P.Value[idx]
    summary_df[[paste0("padj.", ctr)]]     <- tbl$adj.P.Val[idx]
    
    pass <- as.integer(
      !is.na(tbl$adj.P.Val[idx]) &
        tbl$adj.P.Val[idx] < padj_cutoff &
        abs(tbl$logFC[idx]) >= log2fc_cut
    )
    summary_df[[paste0("pass.", ctr)]] <- pass
  }
  
  summary_df <- add_pass_any_contrast(summary_df, pass_prefix = "^pass\\.")
  
  message("metabolomics precomputed DE: ", nrow(summary_df), " features, ",
          sum(summary_df$pass_any_contrast == 1, na.rm = TRUE), " significant")
  
  list(
    summary_df = summary_df,
    method     = "precomputed",
    de_tables  = de_tables,
    de_model   = NULL
  )
}


# ---- public entry point -----------------------------------------------------

#' Run metabolomics differential analysis
#'
#' @param pre            List from preprocess_metabolomics() (pre contract).
#' @param config         Full pipeline config.
#' @param feature_subset Optional character vector of feature_ids to restrict
#'                        the fit to (e.g. identification levels 1 & 2 only,
#'                        via \code{filter_by_level()}). When NULL/unset, all
#'                        features are used — identical to prior behavior.
#'                        Restricting here means the BH/FDR correction is
#'                        computed over just this subset, not the full feature
#'                        set — a *different*, independent fit, not a
#'                        post-hoc filter of a shared adj.P.Val.
#' @return list conforming to the DE contract:
#'   summary_df, method, de_tables (per-contrast list), de_model
run_metabolomics_de <- function(pre, config, contrast_table, feature_subset = NULL) {
  cfg <- config$modes$metabolomics
  de_cfg <- cfg$de %||% list()

  method <- tolower(de_cfg$method %||% "limma")
  assert_one_of(method, "de$method", c("limma", "t_test", "t_test_equal", "wilcoxon"))

  condition_col <- de_cfg$condition_column %||% cfg$effects$color %||% "sample_type"
  sample_col <- cfg$effects$samples %||% "sample_id"

  # Use the current DE-ready metabolomics matrix.
  # In the current pipeline this is expr_work
  # (normalized + transformed + optional drift correction; no feature scaling).
  mat_for_test <- pre$expr_work

  if (!is.null(feature_subset)) {
    keep <- rownames(mat_for_test) %in% feature_subset
    if (sum(keep) == 0) {
      stop("run_metabolomics_de: feature_subset matched 0 of ", nrow(mat_for_test),
           " features — nothing to test.")
    }
    mat_for_test <- mat_for_test[keep, , drop = FALSE]
  }
  meta <- pre$meta
  assert_numeric_matrix(mat_for_test, "metab_expr_for_test")
  
  # Align metadata to matrix columns
  meta <- meta[match(colnames(mat_for_test), meta[[sample_col]]), , drop = FALSE]
  
  # ---- Filter to biological samples only (exclude QC/blanks) ----
  bio <- filter_to_biological(mat_for_test, meta, condition_col, sample_col,
                              label = "metabolomics DE")
  mat_for_test <- bio$mat
  meta         <- bio$meta
  condition    <- bio$condition

  # ---- Resolve optional paired/blocked design ----
  # A pairing column (e.g. 'pair_id') switches limma to a blocked design
  # (~ 0 + condition + pair) and t-test/Wilcoxon to their paired variants — but
  # only when the pairing is a valid crossed block for the groups in THIS run
  # (complete labels, >=2 blocks, each block spanning >=2 conditions). Otherwise
  # it silently falls back to unpaired, so mixed runs (ND vs MM, or all three
  # groups) behave correctly with the very same metadata file.
  pair_vec      <- NULL
  paired_active <- FALSE
  pair_col      <- resolve_pairing_column_metab(de_cfg, meta)
  if (!is.null(pair_col)) {
    if (.pairing_block_valid(meta[[pair_col]], condition)) {
      pair_vec      <- factor(make.names(as.character(meta[[pair_col]])))
      paired_active <- TRUE
      message(sprintf(
        "metabolomics DE: PAIRED design via '%s' (%d pairs, %d samples).",
        pair_col, nlevels(pair_vec), length(pair_vec)
      ))
    } else {
      message(sprintf(
        "metabolomics DE: pairing column '%s' present but not a valid crossed block for these groups -> running UNPAIRED.",
        pair_col
      ))
    }
  }

  # Thresholds for significance flags
  padj_cutoff <- de_cfg$p_cutoff %||% 0.05
  linear_fc   <- de_cfg$linear_fc_cutoff %||% 1.5
  log2fc_cut  <- log2(linear_fc)
  
  # limma::treat() parameters — derived from user config
  lfc_threshold <- log2(as.numeric(de_cfg$linear_fc_cutoff %||% 1.5))
  robust_ebayes <- isTRUE(de_cfg$robust_ebayes)
  
  # Run DE — limma fits all contrasts at once (same pattern as proteomics);
  # t_test / wilcoxon use a per-contrast loop.
  de_tables <- list()
  de_model  <- NULL
  design          <- NULL
  contrast_matrix <- NULL
  contrast_formulas <- NULL
  
  if (method == "limma") {
    if (!requireNamespace("limma", quietly = TRUE)) {
      stop("Package 'limma' is required for limma DE.")
    }
    
    # -- Validate Factor column (same pattern as proteomics) --
    factor_col <- unique(contrast_table$Factor)
    if (length(factor_col) != 1 || factor_col != condition_col) {
      stop(sprintf(
        "All contrasts must use the same Factor column matching condition_col. Got Factor='%s', expected='%s'",
        paste(factor_col, collapse = ", "), condition_col
      ))
    }
    
    # -- Safe factor levels (same as proteomics) --
    raw_levels  <- levels(condition)
    safe_levels <- make.names(raw_levels)
    levels(condition) <- safe_levels
    
    # -- Design matrix (once); add the pairing block when a paired design is active --
    if (paired_active) {
      # Blocked / repeated-measures design: condition effect adjusted for pair.
      # `0 + condition` puts the condition columns first, so rename only those;
      # the trailing pair columns are nuisance coefficients.
      design <- stats::model.matrix(~ 0 + condition + pair_vec)
      colnames(design)[seq_along(safe_levels)] <- safe_levels
    } else {
      design <- stats::model.matrix(~ 0 + condition)
      colnames(design) <- safe_levels
    }
    
    # -- All contrast formulas at once (same API as proteomics) --
    safe_num <- make.names(contrast_table$Numerator)
    safe_den <- make.names(contrast_table$Denominator)
    contrast_names <- vapply(contrast_table$Contrast_name,
                             normalize_contrast_name, character(1))
    contrast_formulas <- setNames(
      paste(safe_num, safe_den, sep = " - "),
      contrast_names
    )
    
    contrast_matrix <- limma::makeContrasts(contrasts = contrast_formulas,
                                            levels = design)
    colnames(contrast_matrix) <- names(contrast_formulas)
    
    # -- Single fit for all contrasts --
    fit  <- limma::lmFit(mat_for_test, design)
    fit2 <- limma::contrasts.fit(fit, contrast_matrix)
    # treat() tests against an LFC threshold (different null hypothesis
    # from eBayes); intentionally kept for metabolomics
    fit2 <- limma::eBayes(fit2)
    de_model <- fit2
    
    # -- Extract per-contrast tables --
    for (cn in colnames(contrast_matrix)) {
      message("metabolomics DE [limma]: ", cn)
      tt <- limma::topTreat(fit2, coef = cn, number = Inf, sort.by = "none")
      de_tables[[cn]] <- data.frame(
        feature_id = rownames(tt),
        Contrast   = cn,
        logFC      = tt$logFC,
        AveExpr    = tt$AveExpr,
        t          = tt$t,
        P.Value    = tt$P.Value,
        adj.P.Val  = tt$adj.P.Val,
        # B placeholder — treat() does not produce the B-statistic
        # (log-odds of DE); set to NA for schema compatibility
        B          = NA_real_,
        stringsAsFactors = FALSE
      )
    }
  } else {
    # t_test / wilcoxon: per-contrast loop
    for (i in seq_len(nrow(contrast_table))) {
      ctr_name    <- normalize_contrast_name(contrast_table$Contrast_name[i])
      numerator   <- as.character(contrast_table$Numerator[i])
      denominator <- as.character(contrast_table$Denominator[i])
      
      message("metabolomics DE [", method, "]: ", ctr_name,
              " (", numerator, " vs ", denominator, ")")
      
      tbl <- switch(method,
                    t_test       = de_t_test(mat_for_test, condition, numerator, denominator,
                                             pair = pair_vec, paired = paired_active),
                    t_test_equal = de_t_test_equal(mat_for_test, condition, numerator, denominator,
                                                   pair = pair_vec, paired = paired_active),
                    wilcoxon     = de_wilcoxon(mat_for_test, condition, numerator, denominator,
                                               pair = pair_vec, paired = paired_active)
      )
      tbl$Contrast <- ctr_name
      de_tables[[ctr_name]] <- tbl
    }
  }
  
  # Build wide summary_df
  summary_df <- build_de_summary(de_tables, padj_cutoff, log2fc_cut)
  
  message("metabolomics DE complete: ", nrow(summary_df), " features, ",
          sum(summary_df$pass_any_contrast == 1, na.rm = TRUE), " significant")
  
  list(
    summary_df        = summary_df,
    method            = method,
    de_tables         = de_tables,
    de_model          = de_model,
    design            = design,
    contrast_formulas = contrast_formulas,
    contrast_matrix   = contrast_matrix,
    paired            = paired_active,
    pairing_column    = if (paired_active) pair_col else NULL,
    n_pairs           = if (paired_active) nlevels(pair_vec) else NA_integer_
  )
}


# ---- nonparametric / parametric two-group test (shared) --------------------

#' Per-feature two-group test (shared logic for t-test and Wilcoxon)
#'
#' @param mat          Numeric matrix (features x samples) for statistical test.
#' @param condition    Factor of conditions.
#' @param numerator    Character: numerator group level.
#' @param denominator  Character: denominator group level.
#' @param mat_for_fc   Optional pre-scaling matrix for logFC computation.
#' @param test_fn      Function(vals_B, vals_A) returning list(statistic, p.value).
#' @return data.frame with feature_id, logFC, AveExpr, statistic, P.Value, adj.P.Val.
de_two_group <- function(mat, condition, numerator, denominator, mat_for_fc = NULL, test_fn,
                         pair = NULL) {
  idx_A <- which(condition == denominator)
  idx_B <- which(condition == numerator)

  if (length(idx_A) == 0 || length(idx_B) == 0) {
    stop("No samples for one of the groups in contrast: ",
         numerator, " vs ", denominator)
  }

  # Paired alignment: order both groups by shared pair label so that column i of
  # the numerator group corresponds to column i of the denominator group (as the
  # paired t/Wilcoxon test requires). Pairs missing from either group are dropped.
  if (!is.null(pair)) {
    pa <- trimws(as.character(pair))[idx_A]
    pb <- trimws(as.character(pair))[idx_B]
    common <- intersect(pa, pb)
    common <- common[!is.na(common) & nzchar(common)]
    if (length(common) < 2) {
      stop("paired test: fewer than 2 complete pairs for contrast ",
           numerator, " vs ", denominator)
    }
    idx_A <- idx_A[match(common, pa)]
    idx_B <- idx_B[match(common, pb)]
  }

  fc_mat <- if (!is.null(mat_for_fc)) mat_for_fc else mat
  
  res <- data.frame(
    feature_id = rownames(mat),
    logFC      = NA_real_,
    AveExpr    = NA_real_,
    statistic  = NA_real_,
    P.Value    = NA_real_,
    stringsAsFactors = FALSE
  )
  
  for (i in seq_len(nrow(mat))) {
    fc_A <- fc_mat[i, idx_A]
    fc_B <- fc_mat[i, idx_B]
    res$logFC[i]   <- mean(fc_B, na.rm = TRUE) - mean(fc_A, na.rm = TRUE)
    res$AveExpr[i] <- mean(c(fc_A, fc_B), na.rm = TRUE)
    
    tt <- tryCatch(
      test_fn(mat[i, idx_B], mat[i, idx_A]),
      error = function(e) NULL
    )
    if (!is.null(tt)) {
      res$statistic[i] <- tt$statistic
      res$P.Value[i]   <- tt$p.value
    }
  }
  
  res$adj.P.Val <- stats::p.adjust(res$P.Value, method = "BH")
  res
}


# ---- t-test ----------------------------------------------------------------

#' Run Welch t-tests per feature on a single contrast
#'
#' @param mat         Numeric matrix (features x samples).
#' @param condition   Factor of conditions.
#' @param numerator   Character: numerator group level.
#' @param denominator Character: denominator group level.
#' @param mat_for_fc  Optional pre-scaling matrix for logFC override.
de_t_test <- function(mat, condition, numerator, denominator = NULL, mat_for_fc = NULL,
                      pair = NULL, paired = FALSE) {
  if (is.null(denominator)) {
    parts       <- strsplit(numerator, " - ")[[1]]
    numerator   <- trimws(parts[1])
    denominator <- trimws(parts[2])
  }
  de_two_group(mat, condition, numerator, denominator, mat_for_fc,
               test_fn = function(b, a) stats::t.test(b, a, var.equal = FALSE, paired = isTRUE(paired)),
               pair = if (isTRUE(paired)) pair else NULL)
}


#' Run equal-variance (Student) t-tests per feature on a single contrast
#'
#' Accepts either a contrast string ("A - B") or separate numerator/denominator.
#' @param mat         Numeric matrix (features x samples).
#' @param condition   Factor of conditions.
#' @param numerator   Contrast string "Num - Den", or numerator group level.
#' @param denominator Character: denominator group level (NULL to parse numerator).
#' @param mat_for_fc  Optional pre-scaling matrix for logFC override.
de_t_test_equal <- function(mat, condition, numerator, denominator = NULL, mat_for_fc = NULL,
                            pair = NULL, paired = FALSE) {
  if (is.null(denominator)) {
    parts       <- strsplit(numerator, " - ")[[1]]
    numerator   <- trimws(parts[1])
    denominator <- trimws(parts[2])
  }
  de_two_group(mat, condition, numerator, denominator, mat_for_fc,
               test_fn = function(b, a) stats::t.test(b, a, var.equal = TRUE, paired = isTRUE(paired)),
               pair = if (isTRUE(paired)) pair else NULL)
}


# ---- wilcoxon --------------------------------------------------------------

#' Run Wilcoxon rank-sum tests per feature on a single contrast
#'
#' Accepts either a contrast string ("A - B") or separate numerator/denominator.
#' @param mat         Numeric matrix (features x samples).
#' @param condition   Factor of conditions.
#' @param numerator   Contrast string "Num - Den", or numerator group level.
#' @param denominator Character: denominator group level (NULL to parse numerator).
#' @param mat_for_fc  Optional pre-scaling matrix for logFC override.
de_wilcoxon <- function(mat, condition, numerator, denominator = NULL, mat_for_fc = NULL,
                        pair = NULL, paired = FALSE) {
  if (is.null(denominator)) {
    parts       <- strsplit(numerator, " - ")[[1]]
    numerator   <- trimws(parts[1])
    denominator <- trimws(parts[2])
  }
  de_two_group(mat, condition, numerator, denominator, mat_for_fc,
               test_fn = function(b, a) stats::wilcox.test(b, a, exact = FALSE, paired = isTRUE(paired)),
               pair = if (isTRUE(paired)) pair else NULL)
}


# ---- limma (contrast-string API for lipidomics) ----------------------------

#' Run limma DE for a single contrast string
#'
#' Accepts "Numerator - Denominator" as a single string.
#' Returns a data.frame matching the de_two_group schema, with an `fit`
#' attribute holding the limma MArrayLM object.
#'
#' @param mat        Numeric matrix (features x samples).
#' @param condition  Factor of conditions aligned to mat columns.
#' @param contrast   Character: "Numerator - Denominator".
#' @param mat_for_fc Optional raw matrix for logFC computation (pre-scaling).
#' @param pair       Optional pairing/blocking vector aligned to the columns of
#'                   \code{mat} (e.g. subject id). When given, the design is
#'                   \code{~ 0 + condition + pair} (condition effect adjusted for
#'                   pair); the caller must have checked the block is valid
#'                   (see \code{.pairing_block_valid()}).
de_limma <- function(mat, condition, contrast, mat_for_fc = NULL, pair = NULL) {
  if (!requireNamespace("limma", quietly = TRUE))
    stop("Package 'limma' is required for limma DE.")

  parts       <- strsplit(contrast, " - ")[[1]]
  numerator   <- trimws(parts[1])
  denominator <- trimws(parts[2])

  raw_levels  <- levels(condition)
  safe_levels <- make.names(raw_levels)
  cond_safe   <- factor(make.names(as.character(condition)), levels = safe_levels)

  safe_num <- make.names(numerator)
  safe_den <- make.names(denominator)

  if (!is.null(pair)) {
    pair_f <- factor(make.names(as.character(pair)))
    design <- stats::model.matrix(~ 0 + cond_safe + pair_f)
    colnames(design)[seq_along(safe_levels)] <- safe_levels
  } else {
    design <- stats::model.matrix(~ 0 + cond_safe)
    colnames(design) <- safe_levels
  }

  contrast_formula <- paste(safe_num, safe_den, sep = " - ")
  contrast_matrix  <- limma::makeContrasts(contrasts = contrast_formula, levels = design)

  fit  <- limma::lmFit(mat, design)
  fit2 <- limma::contrasts.fit(fit, contrast_matrix)
  fit2 <- limma::eBayes(fit2)

  tt <- limma::topTable(fit2, coef = 1, number = Inf, sort.by = "none")

  # Override logFC with raw-matrix fold-change when mat_for_fc is provided
  if (!is.null(mat_for_fc)) {
    idx_num <- which(condition == numerator)
    idx_den <- which(condition == denominator)
    if (length(idx_num) > 0 && length(idx_den) > 0) {
      tt$logFC <- rowMeans(mat_for_fc[rownames(tt), idx_num, drop = FALSE], na.rm = TRUE) -
                  rowMeans(mat_for_fc[rownames(tt), idx_den, drop = FALSE], na.rm = TRUE)
    }
  }

  result <- data.frame(
    feature_id = rownames(tt),
    Contrast   = make_contrast_label(contrast),
    logFC      = tt$logFC,
    AveExpr    = tt$AveExpr,
    t          = tt$t,
    P.Value    = tt$P.Value,
    adj.P.Val  = tt$adj.P.Val,
    B          = if ("B" %in% colnames(tt)) tt$B else NA_real_,
    stringsAsFactors = FALSE
  )
  attr(result, "fit") <- fit2
  result
}


# ---- summary builder -------------------------------------------------------

#' Build wide summary_df from per-contrast DE tables
#'
#' Column naming follows the RNA-style contract (no `.imputs.` infix):
#'   linearFC.<cn>, pvalue.<cn>, padj.<cn>, pass.<cn>, AveExpr.<cn>
#'
#' @param de_tables Named list of per-contrast data.frames.
#' @param padj_cutoff Numeric, adjusted p-value threshold.
#' @param log2fc_cut  Numeric, absolute log2 FC threshold.
#' @return Wide data.frame with feature_id + per-contrast columns + pass flags.
make_contrast_label <- function(contrast) normalize_contrast_name(contrast)

build_de_summary <- function(de_tables, padj_cutoff, log2fc_cut) {
  contrast_names <- names(de_tables)
  first <- de_tables[[1]]
  
  summary_df <- data.frame(
    feature_id = first$feature_id,
    stringsAsFactors = FALSE
  )
  
  for (ctr in contrast_names) {
    tbl <- de_tables[[ctr]]
    
    # Signed linear FC: preserves directionality from limma logFC
    lfc <- tbl$logFC
    linear_fc_signed <- ifelse(lfc >= 0, 2^lfc, -(2^abs(lfc)))
    
    summary_df[[paste0("linearFC.", ctr)]] <- signif(linear_fc_signed, 3)
    summary_df[[paste0("AveExpr.", ctr)]]  <- tbl$AveExpr
    summary_df[[paste0("pvalue.", ctr)]]   <- tbl$P.Value
    summary_df[[paste0("padj.", ctr)]]     <- tbl$adj.P.Val
    
    # Significance flag (logic unchanged — same thresholds, same test)
    pass <- as.integer(
      !is.na(tbl$adj.P.Val) &
        tbl$adj.P.Val < padj_cutoff &
        abs(tbl$logFC) >= log2fc_cut
    )
    summary_df[[paste0("pass.", ctr)]] <- pass
  }
  
  # Aggregate pass flag across contrasts (reuse shared helper)
  summary_df <- add_pass_any_contrast(summary_df, pass_prefix = "^pass\\.")
  
  summary_df
}


#' Extract a per-contrast DE table from summary_df for plotting
#'
#' Reads aligned column names (linearFC., pvalue., padj.) from summary_df
#' and returns logFC (back-computed) for plot_volcano / plot_ma compatibility.
#'
#' @param summary_df Wide DE summary.
#' @param contrast   Contrast label (e.g. "2024_vs_2013").
#' @return data.frame suitable for plot_volcano / plot_ma.
extract_contrast_table <- function(summary_df, contrast) {
  linear_fc <- summary_df[[paste0("linearFC.", contrast)]]
  # Back-compute logFC from signed linearFC for plotting
  logfc <- ifelse(linear_fc >= 0, log2(linear_fc), -log2(abs(linear_fc)))
  
  data.frame(
    feature_id = summary_df$feature_id,
    logFC      = logfc,
    AveExpr    = summary_df[[paste0("AveExpr.", contrast)]],
    P.Value    = summary_df[[paste0("pvalue.", contrast)]],
    adj.P.Val  = summary_df[[paste0("padj.", contrast)]],
    stringsAsFactors = FALSE
  )
}

# ---- fold change on the tested scale ---------------------------------------
# Ported from Dor's 1a02753 (origin/fix/metab-de-fold-change-and-transform).
# Currently used by lipidomics DE only; local metabolomics DE already takes the
# fold change from the tested matrix.

#' Express a tested-matrix logFC in log2 units
#'
#' de_limma() / de_two_group() called with \code{mat_for_fc = NULL} return the
#' group-mean difference on the SAME matrix the test ran on -- the only fold
#' change whose sign is guaranteed to agree with the test statistic. Its unit
#' is whatever the tested matrix carries:
#' \itemize{
#'   \item \code{log2} -- already log2; returned unchanged.
#'   \item \code{log10} / \code{glog10} -- multiplied by \code{log2(10)}.
#'   \item \code{none} -- linear; the log2 ratio of the group means is taken.
#' }
#' AveExpr is carried through the same conversion so it stays on one scale
#' with logFC.
#'
#' @param tbl          DE table from de_limma() / de_two_group().
#' @param transform    Transform the tested matrix carries.
#' @param mat          The matrix the test ran on.
#' @param condition    Factor of conditions, aligned to the columns of \code{mat}.
#' @param contrast_str Character, e.g. "B - A".
#' @return \code{tbl} with logFC and AveExpr in log2 units.
fc_to_log2_units <- function(tbl, transform, mat, condition, contrast_str) {
  transform <- tolower(transform %||% "log2")
  if (transform %in% c("log10", "glog10")) {
    tbl$logFC   <- tbl$logFC   * log2(10)
    tbl$AveExpr <- tbl$AveExpr * log2(10)
  } else if (transform == "none") {
    parts <- trimws(strsplit(contrast_str, " - ")[[1]])
    idx_A <- which(condition == parts[2])
    idx_B <- which(condition == parts[1])
    mA <- rowMeans(mat[tbl$feature_id, idx_A, drop = FALSE], na.rm = TRUE)
    mB <- rowMeans(mat[tbl$feature_id, idx_B, drop = FALSE], na.rm = TRUE)
    mA[!is.finite(mA) | mA <= 0] <- 1e-10
    mB[!is.finite(mB) | mB <= 0] <- 1e-10
    tbl$logFC   <- log2(mB / mA)
    tbl$AveExpr <- log2((mA + mB) / 2)
  }
  tbl
}
