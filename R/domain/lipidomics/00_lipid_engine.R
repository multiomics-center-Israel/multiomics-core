# R/domain/lipidomics/00_lipid_engine.R
#
# The lipidomics pipeline was built on the shared metabolomics DE / normalization /
# feature-selection helpers as they were in this branch (paired designs, numerator/
# denominator contrasts, level filtering, bio-factor and EigenMS normalization).
# main has since rewritten those metabolomics helpers with different signatures, so
# the versions lipidomics relies on are kept here under a lipid_ prefix. Metabolomics
# keeps using its own (main) versions; nothing here is called by metabolomics.


# (from R/domain/metabolomics/03_differential.R)
#' Is a pairing vector a valid, crossed (non-confounded) block for these groups?
#'
#' Requires: no missing pair labels, >= 2 distinct blocks, >= 2 conditions, and
#' every block present in >= 2 conditions (pairing crossed with condition, not
#' nested/confounded). Returns FALSE (=> fall back to unpaired) whenever a paired
#' design would be invalid — e.g. an unpaired ND-vs-MM subset where the MM
#' samples carry no pair label, or an all-three-groups run where MM samples are
#' unpaired singletons.
#' @keywords internal
.lipid_pairing_block_valid <- function(pair_vals, condition) {
  pv <- trimws(as.character(pair_vals))
  if (any(is.na(pv) | !nzchar(pv))) return(FALSE)
  if (length(unique(pv)) < 2) return(FALSE)
  tab <- table(pv, as.character(condition))
  if (ncol(tab) < 2) return(FALSE)
  spans <- rowSums(tab > 0)
  if (any(spans < 2)) return(FALSE)
  TRUE
}


# (from R/domain/metabolomics/03_differential.R)
lipid_build_de_summary <- function(de_tables, padj_cutoff, log2fc_cut) {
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


# (from R/domain/metabolomics/05_outputs_legacy.R)
#' Build Final Results Table for Metabolomics
#'
#' Mirrors the proteomics structure via build_final_results_generic():
#'   feature_id | annotations | expression | DE stats | pass_any_contrast
#'
#' Required contract columns: feature_id, linearFC.<cn>, pvalue.<cn>,
#' padj.<cn>, upDown.<cn>, manual_cutoffs.<cn>, pass_any_contrast.
#'
#' Metabolomics-specific extras (from row_data): compound name, RT, m/z,
#' HMDB ID, molecular formula, etc.
#'
#' @param pre Preprocessing results (requires expr_work, row_data).
#' @param summary_df DE summary with aligned column naming (linearFC., padj., pass.).
#' @param contrast_labels Character vector of contrast labels.
#' @param row_data Optional feature annotation data.frame. Defaults to pre$row_data.
#' @param feature_id_col Name of ID column (default "feature_id").
#' @return A data.frame matching the proteomics final_results structure.
lipid_build_final_results_metabolomics <- function(
    pre,
    summary_df,
    contrast_labels,
    row_data       = NULL,
    feature_id_col = "feature_id"
) {
    # Wrap contrast labels into contrasts_df for the generic API
    contrasts_df <- data.frame(
        Contrast_name = contrast_labels,
        stringsAsFactors = FALSE
    )

    # Build annotation column mapping from row_data
    rd <- row_data %||% pre$row_data
    annot_cols <- NULL
    if (!is.null(rd)) {
        available <- setdiff(colnames(rd), feature_id_col)
        if (length(available) > 0) {
            annot_cols <- setNames(available, available)
        }
    }

    build_final_results_generic(
        summary_df     = summary_df,
        expr_df        = pre$expr_work,
        contrasts_df   = contrasts_df,
        feature_id_col = feature_id_col,
        annot_cols     = annot_cols,
        row_data       = rd,
        fc_is_signed   = TRUE,
        mode           = "metabolomics"
    )
}


# (from R/domain/metabolomics/03_differential.R)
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
#'                   (see \code{.lipid_pairing_block_valid()}).
lipid_de_limma <- function(mat, condition, contrast, mat_for_fc = NULL, pair = NULL) {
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
    Contrast   = lipid_make_contrast_label(contrast),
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


# (from R/domain/metabolomics/03_differential.R)
#' Run Welch t-tests per feature on a single contrast
#'
#' @param mat         Numeric matrix (features x samples).
#' @param condition   Factor of conditions.
#' @param numerator   Character: numerator group level.
#' @param denominator Character: denominator group level.
#' @param mat_for_fc  Optional pre-scaling matrix for logFC override.
lipid_de_t_test <- function(mat, condition, numerator, denominator = NULL, mat_for_fc = NULL,
                      pair = NULL, paired = FALSE) {
  if (is.null(denominator)) {
    parts       <- strsplit(numerator, " - ")[[1]]
    numerator   <- trimws(parts[1])
    denominator <- trimws(parts[2])
  }
  lipid_de_two_group(mat, condition, numerator, denominator, mat_for_fc,
               test_fn = function(b, a) stats::t.test(b, a, var.equal = FALSE, paired = isTRUE(paired)),
               pair = if (isTRUE(paired)) pair else NULL)
}


# (from R/domain/metabolomics/03_differential.R)
#' Run equal-variance (Student) t-tests per feature on a single contrast
#'
#' Accepts either a contrast string ("A - B") or separate numerator/denominator.
#' @param mat         Numeric matrix (features x samples).
#' @param condition   Factor of conditions.
#' @param numerator   Contrast string "Num - Den", or numerator group level.
#' @param denominator Character: denominator group level (NULL to parse numerator).
#' @param mat_for_fc  Optional pre-scaling matrix for logFC override.
lipid_de_t_test_equal <- function(mat, condition, numerator, denominator = NULL, mat_for_fc = NULL,
                            pair = NULL, paired = FALSE) {
  if (is.null(denominator)) {
    parts       <- strsplit(numerator, " - ")[[1]]
    numerator   <- trimws(parts[1])
    denominator <- trimws(parts[2])
  }
  lipid_de_two_group(mat, condition, numerator, denominator, mat_for_fc,
               test_fn = function(b, a) stats::t.test(b, a, var.equal = TRUE, paired = isTRUE(paired)),
               pair = if (isTRUE(paired)) pair else NULL)
}


# (from R/domain/metabolomics/03_differential.R)
#' Per-feature two-group test (shared logic for t-test and Wilcoxon)
#'
#' @param mat          Numeric matrix (features x samples) for statistical test.
#' @param condition    Factor of conditions.
#' @param numerator    Character: numerator group level.
#' @param denominator  Character: denominator group level.
#' @param mat_for_fc   Optional pre-scaling matrix for logFC computation.
#' @param test_fn      Function(vals_B, vals_A) returning list(statistic, p.value).
#' @return data.frame with feature_id, logFC, AveExpr, statistic, P.Value, adj.P.Val.
lipid_de_two_group <- function(mat, condition, numerator, denominator, mat_for_fc = NULL, test_fn,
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


# (from R/domain/metabolomics/03_differential.R)
#' Run Wilcoxon rank-sum tests per feature on a single contrast
#'
#' Accepts either a contrast string ("A - B") or separate numerator/denominator.
#' @param mat         Numeric matrix (features x samples).
#' @param condition   Factor of conditions.
#' @param numerator   Contrast string "Num - Den", or numerator group level.
#' @param denominator Character: denominator group level (NULL to parse numerator).
#' @param mat_for_fc  Optional pre-scaling matrix for logFC override.
lipid_de_wilcoxon <- function(mat, condition, numerator, denominator = NULL, mat_for_fc = NULL,
                        pair = NULL, paired = FALSE) {
  if (is.null(denominator)) {
    parts       <- strsplit(numerator, " - ")[[1]]
    numerator   <- trimws(parts[1])
    denominator <- trimws(parts[2])
  }
  lipid_de_two_group(mat, condition, numerator, denominator, mat_for_fc,
               test_fn = function(b, a) stats::wilcox.test(b, a, exact = FALSE, paired = isTRUE(paired)),
               pair = if (isTRUE(paired)) pair else NULL)
}


# (from R/domain/metabolomics/03_differential.R)
#' Express a tested-matrix logFC in log2 units
#'
#' lipid_de_limma() / lipid_de_two_group() called with \code{mat_for_fc = NULL} return the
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
#' @param tbl          DE table from lipid_de_limma() / lipid_de_two_group().
#' @param transform    Transform the tested matrix carries.
#' @param mat          The matrix the test ran on.
#' @param condition    Factor of conditions, aligned to the columns of \code{mat}.
#' @param contrast_str Character, e.g. "B - A".
#' @return \code{tbl} with logFC and AveExpr in log2 units.
lipid_fc_to_log2_units <- function(tbl, transform, mat, condition, contrast_str) {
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


# (from R/domain/metabolomics/00_inputs.R)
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
lipid_filter_by_level <- function(row_data, feature_ids, levels) {
  if (is.null(levels) || identical(levels, "all")) return(feature_ids)
  if (is.null(row_data) || !"identification_level" %in% colnames(row_data)) return(feature_ids)

  levels <- as.integer(unlist(levels))
  keep_ids <- row_data$feature_id[row_data$identification_level %in% levels]
  feature_ids[feature_ids %in% keep_ids]
}


# (from R/domain/metabolomics/03_differential.R)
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
lipid_filter_to_biological <- function(mat, meta, condition_col, sample_col,
                                 label = "metabolomics") {
  is_bio <- lipid_identify_biological_samples(meta, condition_col, sample_col)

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


# (from R/domain/metabolomics/03_differential.R)
#' Identify which samples are biological (i.e. not QC/blank)
#'
#' Shared detection logic used by \code{lipid_filter_to_biological()} and by any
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
lipid_identify_biological_samples <- function(meta, condition_col, sample_col) {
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


# (from R/domain/metabolomics/03_differential.R)
#' Build wide summary_df from per-contrast DE tables
#'
#' Column naming follows the RNA-style contract (no `.imputs.` infix):
#'   linearFC.<cn>, pvalue.<cn>, padj.<cn>, pass.<cn>, AveExpr.<cn>
#'
#' @param de_tables Named list of per-contrast data.frames.
#' @param padj_cutoff Numeric, adjusted p-value threshold.
#' @param log2fc_cut  Numeric, absolute log2 FC threshold.
#' @return Wide data.frame with feature_id + per-contrast columns + pass flags.
lipid_make_contrast_label <- function(contrast) normalize_contrast_name(contrast)


# (from R/domain/metabolomics/01_normalization.R)
#' Biological-factor normalization
#'
#' Divide each sample column by a per-sample numeric value (e.g., mg of total
#' protein) read from a metadata column. Used when intensities should be
#' normalized to a measured biological covariate rather than to a
#' sample-level statistic.
#'
#' @param mat        Numeric matrix (features x samples).
#' @param meta       data.frame with per-sample rows; must contain
#'                   `factor_col` and a sample-id column matching colnames(mat)
#'                   (or be in the same row order as colnames(mat)).
#' @param factor_col Name of the column in meta with per-sample numeric values.
#' @return Normalized matrix.
lipid_norm_biological_factor <- function(mat, meta, factor_col) {
    if (is.null(meta) || is.null(factor_col) || !nzchar(factor_col)) {
        stop("biological_factor normalization requires both meta and ",
             "biological_factor_col to be set in config.")
    }
    if (!factor_col %in% colnames(meta)) {
        stop("biological_factor: column '", factor_col,
             "' not found in metadata.")
    }

    # Match meta rows to sample column order via a sample-id column when present
    sample_cols <- intersect(c("sample_id", "SampleID", "Sample.ID", "sample"),
                             colnames(meta))
    if (length(sample_cols) > 0) {
        idx <- match(colnames(mat), meta[[sample_cols[1]]])
        if (any(is.na(idx))) {
            missing <- colnames(mat)[is.na(idx)]
            stop("biological_factor: samples missing from meta: ",
                 paste(utils::head(missing, 5), collapse = ", "))
        }
        factors <- as.numeric(meta[[factor_col]][idx])
    } else {
        if (nrow(meta) != ncol(mat)) {
            stop("biological_factor: cannot align meta to samples; ",
                 "no sample-id column found and row count mismatch.")
        }
        factors <- as.numeric(meta[[factor_col]])
    }

    if (any(is.na(factors)) || any(factors <= 0)) {
        bad <- colnames(mat)[is.na(factors) | factors <= 0]
        stop("biological_factor: invalid (NA or non-positive) values for ",
             "samples: ", paste(utils::head(bad, 5), collapse = ", "))
    }

    # Scale the factors to a mean of 1 so the normalization is SCALE-PRESERVING.
    # Dividing by the raw biomass (e.g. millions of cells) would shrink every
    # intensity to a tiny number, after which the downstream log2 pseudocount
    # would dominate and distort the low end. Using a relative factor
    # (biomass_i / mean(biomass)) keeps intensities on their original scale.
    # This is only a global constant (mean(biomass)) different from dividing by
    # the raw count, so all group differences / fold-changes are identical.
    factors <- factors / mean(factors)

    sweep(mat, 2, factors, FUN = "/")
}


# (from R/domain/metabolomics/01_normalization.R)
#' EigenMS normalization (Eigenvector-based normalization)
#'
#' Uses the ProteoMM Bioconductor package (Karpievitch et al., 2009, 2014) to
#' perform EigenMS normalization via SVD on residuals from a group-aware linear
#' model, identifying and removing systematic technical bias while preserving
#' biological signal.
#'
#' References:
#'   Karpievitch YV et al. (2009) Bioinformatics — original EigenMS method.
#'   Karpievitch YV et al. (2014) PLoS ONE — EigenMS for metabolomics.
#'
#' @param mat    Numeric matrix (features x samples), log-scale or linear.
#' @param groups Character/factor vector of group labels per sample.
#' @return Normalized numeric matrix (same dimensions).
lipid_norm_eigenms <- function(mat, groups = NULL) {
    if (is.null(groups)) {
        warning("norm_eigenms: groups not provided — falling back to PQN normalization.")
        return(norm_pqn(mat))
    }

    if (!requireNamespace("ProteoMM", quietly = TRUE)) {
        stop("norm_eigenms requires the ProteoMM Bioconductor package.\n",
             "Install with: BiocManager::install('ProteoMM')")
    }

    groups <- as.factor(groups)
    if (length(groups) != ncol(mat)) {
        stop("norm_eigenms: length(groups) must equal ncol(mat)")
    }

    # ProteoMM requires rownames
    if (is.null(rownames(mat))) rownames(mat) <- paste0("feat_", seq_len(nrow(mat)))
    if (is.null(colnames(mat))) colnames(mat) <- paste0("S", seq_len(ncol(mat)))

    # prot.info: data.frame with at least one column of feature IDs
    prot_info <- data.frame(id = rownames(mat), stringsAsFactors = FALSE)

    # Suppress ProteoMM's built-in plotting (it calls par/plot internally)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)

    # Step 1: Identify eigentrends (SVD + parallel analysis)
    set.seed(12345)  # reproducibility as recommended by ProteoMM
    rv <- suppressWarnings(suppressMessages(
        ProteoMM::eig_norm1(m = mat, treatment = groups, prot.info = prot_info)
    ))

    n_eigentrends <- rv$h.c
    message(sprintf("lipid_norm_eigenms (ProteoMM): found %d significant eigentrend(s)",
                    n_eigentrends))
    # Store eigentrend count as attribute for downstream reporting
    attr_info <- list(n_eigentrends = n_eigentrends, method = "ProteoMM_bootstrap")

    if (n_eigentrends == 0) {
        message("norm_eigenms: no significant systematic bias detected — returning original data.")
        attr(mat, "eigenms_info") <- attr_info
        return(mat)
    }

    # Step 2: Normalize by removing identified eigentrends
    res <- suppressWarnings(suppressMessages(
        ProteoMM::eig_norm2(rv)
    ))

    # res$norm_m is the normalized matrix (features x samples) with row/colnames
    mat_norm <- res$norm_m

    # Ensure output has same dimensions and names as input
    # ProteoMM may drop features that are entirely NA in any group
    if (nrow(mat_norm) == nrow(mat)) {
        rownames(mat_norm) <- rownames(mat)
        colnames(mat_norm) <- colnames(mat)
        attr(mat_norm, "eigenms_info") <- attr_info
        return(mat_norm)
    }

    # If ProteoMM dropped some features, map back to original dimensions
    mat_out <- mat
    shared <- intersect(rownames(mat_norm), rownames(mat))
    if (length(shared) > 0) {
        mat_out[shared, ] <- mat_norm[shared, ]
    }
    # Features not returned by ProteoMM keep their original values
    n_kept <- length(shared)
    if (n_kept < nrow(mat)) {
        message(sprintf("norm_eigenms: ProteoMM normalized %d/%d features; %d kept original values.",
                        n_kept, nrow(mat), nrow(mat) - n_kept))
    }
    attr(mat_out, "eigenms_info") <- attr_info
    mat_out
}


# (from R/domain/metabolomics/01_normalization.R)
#' Apply sample normalization
#'
#' @param mat     Numeric matrix (features x samples).
#' @param method  One of "none", "sum", "median", "pqn", "eigenms", "is".
#' @param ref_col Character: column in row_data that flags the internal standard
#'                (only used when method = "is").
#' @param row_data data.frame with at least a column matching ref_col (for IS).
#' @param groups  Character/factor vector of group labels per sample
#'                (required for eigenms; ignored by other methods).
#' @return Normalized numeric matrix (same dimensions).
lipid_normalize_samples <- function(mat, method = "none", ref_col = NULL, row_data = NULL,
                              groups = NULL, ref_samples = NULL,
                              meta = NULL, bio_factor_col = NULL) {
    method <- tolower(method)
    assert_one_of(method, "sample_norm",
                  c("none", "sum", "median", "pqn", "eigenms", "eigenms_forced",
                    "is", "bio_factor"))

    switch(method,
        none           = mat,
        sum            = norm_total_sum(mat),
        median         = norm_median(mat),
        pqn            = norm_pqn(mat, qc_idx = ref_samples),
        eigenms        = lipid_norm_eigenms(mat, groups),
        eigenms_forced = norm_eigenms_forced(mat, groups),
        is             = norm_internal_standard(mat, ref_col, row_data),
        bio_factor     = lipid_norm_biological_factor(mat, meta, bio_factor_col),
        stop("Unknown sample normalization method: ", method)
    )
}


# (from R/domain/metabolomics/04_feature_selection.R)
#' PLS-DA scores plot
#'
#' @param plsda_res Result from run_metabolomics_plsda().
#' @param colors    Optional character vector of colors.
#' @return ggplot object.
lipid_plot_plsda_scores <- function(plsda_res, colors = NULL) {
    model     <- plsda_res$model
    condition <- plsda_res$condition
    expl_var  <- plsda_res$explained_variance

    scores  <- model$variates$X
    pct_var <- round(expl_var * 100, 1)

    df <- data.frame(
        Comp1     = scores[, 1],
        Comp2     = scores[, 2],
        condition = condition,
        stringsAsFactors = FALSE
    )

    # by group NAME, so a 2-group (per-contrast) fit keeps each group's colour (2026-11-14)
    colors <- resolve_group_colors(levels(condition), colors)

    p <- ggplot2::ggplot(df, ggplot2::aes(x = Comp1, y = Comp2,
                                           color = condition)) +
        ggplot2::geom_point(size = 3.5, alpha = 0.85) +
        ggplot2::scale_color_manual(values = colors)

    # 95% confidence ellipses (need >= 3 per group)
    grp_counts <- table(condition)
    if (all(grp_counts >= 3)) {
        p <- p + ggplot2::stat_ellipse(type = "norm", level = 0.95,
                                        linewidth = 0.8, show.legend = FALSE)
    }

    p +
        ggplot2::labs(
            title = "PLS-DA Scores Plot",
            x = paste0("Component 1 (", pct_var[1], "%)"),
            y = paste0("Component 2 (", pct_var[2], "%)"),
            color = ""
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(
            plot.title     = ggplot2::element_text(hjust = 0.5, face = "bold",
                                                    size = 14),
            axis.title     = ggplot2::element_text(size = 12),
            legend.text    = ggplot2::element_text(size = 11),
            legend.position = "bottom"
        )
}


# (from R/domain/metabolomics/04_feature_selection.R)
#' PLS-DA VIP scores lollipop plot with group heatmap sidebar
#'
#' Produces a MetaboAnalyst-style VIP plot: a lollipop/dot plot on the left
#' showing VIP scores, and a heatmap strip on the right showing z-scored
#' group means (blue = low, white = mid, red = high) for each feature.
#' Falls back to the VIP-only plot when patchwork is not installed.
#'
#' @param plsda_res Result from run_metabolomics_plsda().
#' @param top_n     Number of top features to display.
#' @param colors    Optional character vector of colors.
#' @return ggplot (or patchwork) object.
lipid_plot_plsda_vip <- function(plsda_res, top_n = 15, colors = NULL) {
    vip_scores <- plsda_res$vip_scores
    X          <- plsda_res$X
    condition  <- plsda_res$condition
    row_data   <- plsda_res$vip_df

    # Top features by comp1 VIP
    vip_vec    <- vip_scores[, 1]
    vip_sorted <- sort(vip_vec, decreasing = TRUE)
    top_feats  <- names(vip_sorted)[seq_len(min(top_n, length(vip_sorted)))]

    # Determine which group has highest mean
    groups <- levels(condition)
    high_group <- vapply(top_feats, function(feat) {
        means <- tapply(X[, feat], condition, mean, na.rm = TRUE)
        groups[which.max(means)]
    }, character(1))

    # Display names from vip_df if Name column exists
    display_names <- top_feats
    if ("Name" %in% colnames(row_data)) {
        name_map <- stats::setNames(row_data$Name, row_data$feature_id)
        display_names <- ifelse(
            is.na(name_map[top_feats]) | name_map[top_feats] == "",
            top_feats, name_map[top_feats]
        )
    }

    # De-duplicate display names (append feature_id suffix when names collide)
    if (anyDuplicated(display_names)) {
        dup_mask <- duplicated(display_names) | duplicated(display_names, fromLast = TRUE)
        display_names[dup_mask] <- paste0(display_names[dup_mask], " (", top_feats[dup_mask], ")")
    }

    # Truncate long compound names so the y-axis doesn't get stretched
    display_names <- .trunc_label(display_names, 40)

    # Shared factor levels — reversed so highest VIP is at the top
    feat_levels <- rev(display_names)

    df <- data.frame(
        feature = factor(display_names, levels = feat_levels),
        VIP     = vip_sorted[top_feats],
        high_in = high_group,
        stringsAsFactors = FALSE
    )

    n_groups <- length(groups)
    group_colors <- resolve_group_colors(groups, colors)   # by group name (2026-11-14)

    # ---- Left panel: VIP lollipop -------------------------------------------
    p_vip <- ggplot2::ggplot(df, ggplot2::aes(x = VIP, y = feature,
                                               color = high_in)) +
        ggplot2::geom_segment(
            ggplot2::aes(x = 0, xend = VIP, y = feature, yend = feature),
            color = "grey70", linewidth = 0.5
        ) +
        ggplot2::geom_point(size = 4) +
        ggplot2::scale_color_manual(
            values = group_colors,
            labels = paste("High in", names(group_colors))
        ) +
        ggplot2::geom_vline(xintercept = 1, linetype = "dashed",
                             color = "grey40", linewidth = 0.4) +
        ggplot2::labs(
            title = paste0("PLS-DA VIP Scores \u2014 Top ", nrow(df), " Features"),
            x = "VIP Score", y = NULL, color = ""
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(
            plot.title     = ggplot2::element_text(hjust = 0.5, face = "bold",
                                                    size = 14),
            axis.title     = ggplot2::element_text(size = 12),
            axis.text.y    = ggplot2::element_text(size = 9),
            legend.text    = ggplot2::element_text(size = 11),
            legend.position = "bottom"
        )

    # ---- Right panel: group-mean heatmap sidebar ----------------------------
    if (!requireNamespace("patchwork", quietly = TRUE)) {
        return(p_vip)
    }

    # Compute z-scored group means for each top feature
    heat_list <- lapply(seq_along(top_feats), function(i) {
        feat <- top_feats[i]
        grp_means <- tapply(X[, feat], condition, mean, na.rm = TRUE)
        z <- if (stats::sd(grp_means) == 0) {
            rep(0, length(grp_means))
        } else {
            as.numeric(scale(grp_means))
        }
        data.frame(
            feature = display_names[i],
            group   = names(grp_means),
            mean_z  = z,
            stringsAsFactors = FALSE
        )
    })
    heat_df <- do.call(rbind, heat_list)
    heat_df$feature <- factor(heat_df$feature, levels = feat_levels)

    p_heat <- ggplot2::ggplot(heat_df, ggplot2::aes(x = group, y = feature,
                                                      fill = mean_z)) +
        ggplot2::geom_tile(color = "white", linewidth = 0.5) +
        ggplot2::scale_fill_gradient2(
            low = "#2166AC", mid = "white", high = "#B2182B",
            midpoint = 0, name = "Relative\nLevel"
        ) +
        ggplot2::labs(x = NULL, y = NULL) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            axis.text.y      = ggplot2::element_blank(),
            axis.ticks.y     = ggplot2::element_blank(),
            axis.text.x      = ggplot2::element_text(size = 9, angle = 45,
                                                      hjust = 1),
            panel.grid       = ggplot2::element_blank(),
            legend.position  = "bottom",
            legend.key.width = ggplot2::unit(0.6, "cm"),
            plot.margin      = ggplot2::margin(t = 5.5, r = 5.5, b = 5.5,
                                                l = 0)
        )

    # Combine with patchwork
    p_vip + p_heat + patchwork::plot_layout(widths = c(4, 1))
}


# (from R/domain/metabolomics/04_feature_selection.R)
#' Random forest importance bar plot
#'
#' @param imp_df data.frame with feature_id and importance columns.
#' @param top_n  Number of top features to display.
#' @return ggplot object.
lipid_plot_rf_importance <- function(imp_df, top_n = 20) {
    top_df <- utils::head(imp_df, top_n)
    # Use compound Name when available; fall back to feature_id
    if ("Name" %in% names(top_df)) {
        labels <- ifelse(
            !is.na(top_df$Name) & nzchar(as.character(top_df$Name)) &
                top_df$Name != top_df$feature_id,
            as.character(top_df$Name),
            top_df$feature_id
        )
    } else {
        labels <- top_df$feature_id
    }
    top_df$display_label <- .trunc_label(labels, 40)
    top_df$display_label <- factor(top_df$display_label,
                                    levels = rev(top_df$display_label))

    ggplot2::ggplot(top_df, ggplot2::aes(x = display_label, y = importance)) +
        ggplot2::geom_col(fill = "steelblue") +
        ggplot2::coord_flip() +
        ggplot2::labs(
            title = paste0("Random Forest \u2014 Top ", nrow(top_df), " Features"),
            x = NULL, y = "Importance"
        ) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold", size = 13)
        )
}


# (from R/domain/metabolomics/03_differential.R)
#' Resolve the metadata column that defines sample pairing/blocking (or NULL)
#'
#' Honors an explicit \code{de$pairing_column} (or \code{de$pair_column});
#' otherwise auto-detects a conventionally named column
#' (\code{pair_id} / \code{pair} / \code{pairing}). Returns NULL when none is
#' present — which yields the standard unpaired analysis.
#' @keywords internal
lipid_resolve_pairing_column_metab <- function(de_cfg, meta) {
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


# (from R/domain/metabolomics/04_feature_selection.R)
#' Build a contrast-restricted copy of the pre contract for feature selection
#'
#' Restricts samples to a single contrast's two groups and (optionally)
#' features to a configured identification-level subset, so run_metabolomics_rf()
#' / run_metabolomics_plsda() can be re-run per contrast instead of once
#' across every group. A shallow copy — only expr_work/expr_log/expr_filt/
#' meta/row_data are subset; every other pre field is passed through as-is.
#'
#' @param pre           List from preprocess_metabolomics() (pre contract).
#' @param config        Full pipeline config.
#' @param numerator     Character: one group level to keep.
#' @param denominator   Character: the other group level to keep.
#' @param feature_ids   Optional character vector of feature_ids to restrict
#'                       to (e.g. via lipid_filter_by_level()). NULL = all features.
#' @param mode          config$modes block to read ("metabolomics" / "lipidomics").
#' @return A pre-contract list restricted to the two groups (and features).
lipid_subset_pre_for_contrast <- function(pre, config, numerator, denominator, feature_ids = NULL,
                                    mode = "metabolomics") {
    # `mode` selects the config block (lipidomics reuses this helper, 2026-09-25)
    cfg <- config$modes[[mode]]
    condition_col <- cfg$de$condition_column %||% cfg$effects$color %||% "sample_type"
    sample_col    <- cfg$effects$samples %||% "sample_id"

    meta <- pre$meta
    keep_samples <- as.character(meta[[sample_col]][meta[[condition_col]] %in% c(numerator, denominator)])

    subset_mat <- function(m) {
        if (is.null(m)) return(NULL)
        cols <- intersect(colnames(m), keep_samples)
        rows <- if (is.null(feature_ids)) rownames(m) else intersect(rownames(m), feature_ids)
        m[rows, cols, drop = FALSE]
    }

    out <- pre
    out$expr_work <- subset_mat(pre$expr_work)
    out$expr_log  <- subset_mat(pre$expr_log)
    out$expr_filt <- subset_mat(pre$expr_filt)
    out$expr_norm_lin <- subset_mat(pre$expr_norm_lin)   # lipidomics (NULL-safe)
    out$meta      <- meta[meta[[sample_col]] %in% keep_samples, , drop = FALSE]
    if (!is.null(pre$row_data)) {
        rd_rows <- if (is.null(feature_ids)) rownames(out$expr_work) else
            intersect(pre$row_data$feature_id, feature_ids)
        out$row_data <- pre$row_data[pre$row_data$feature_id %in% rd_rows, , drop = FALSE]
    }
    out
}


# (from R/domain/metabolomics/01_normalization.R)
#' Apply transformation
#'
#' @param mat         Numeric matrix.
#' @param method      One of "none", "log2", "log10".
#' @param pseudocount Numeric value added before log (default 1).
#' @return Transformed matrix.
lipid_transform_metab <- function(mat, method = "none", pseudocount = 1) {
    method <- tolower(method)
    assert_one_of(method, "transform", c("none", "log2", "log10"))

    if (method == "none") return(mat)

    if (pseudocount > 0) {
        mat <- mat + pseudocount
    }

    # Warn about non-positive values
    if (any(mat <= 0, na.rm = TRUE)) {
        n_neg <- sum(mat <= 0, na.rm = TRUE)
        warning(sprintf(
            "transform_metab: %d non-positive values remain after pseudocount; will produce -Inf/NaN.",
            n_neg
        ))
    }

    switch(method,
        log2  = log2(mat),
        log10 = log10(mat)
    )
}


