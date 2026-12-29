# ============================================================
# Shiny Payload Contract — Canonical Schema v2.0
# ============================================================
# This file defines the UNIFIED contract for all omics Shiny payloads.
# All builders (rnaseq, proteomics, metabolomics, lipidomics) MUST return payloads
# that conform to this contract.
#
# RULES:
# - All keys are snake_case (no uppercase)
# - Same keys across all omics (NULL if not applicable)
# - No redundant/derivable objects
# - Each key has exactly one semantic meaning
# ============================================================

# ------------------------------------------------------------
# Canonical Key Definitions
# ------------------------------------------------------------

#' Get canonical payload key definitions
#'
#' Returns a list describing each key in the canonical contract.
#' Used for documentation and validation.
#'
#' @return Named list with key metadata (type, required, description)
#' @export
get_payload_key_definitions <- function() {
    list(
        # --- Execution Info ---
        payload_version = list(
            type = "character",
            required = TRUE,
            description = "Schema version (e.g., '2.0')"
        ),
        payload_created_at = list(
            type = "POSIXct",
            required = TRUE,
            description = "Timestamp when payload was created"
        ),
        payload_source = list(
            type = "character",
            required = TRUE,
            description = "Omics type identifier ('rnaseq', 'proteomics', 'metabolomics', 'lipidomics')"
        ),

        # --- Metadata ---
        sample_meta = list(
            type = "data.frame",
            required = TRUE,
            description = "Sample metadata; rownames = sample IDs matching expr colnames"
        ),
        feature_annot = list(
            type = "data.frame",
            required = FALSE,
            description = "Feature annotations (gene symbols, descriptions, etc.)"
        ),
        contrasts = list(
            type = "data.frame",
            required = FALSE,
            description = paste(
                "Contrast definitions, one row per contrast, with a Contrast_name",
                "column (as read from the contrasts input). NULL when no contrasts",
                "were supplied."
            )
        ),

        # --- Expression Data ---
        expr_raw = list(
            type = "matrix",
            required = TRUE,
            description = "Filtered expression matrix (features x samples); may have NAs in proteomics"
        ),
        expr_norm = list(
            type = "matrix",
            required = TRUE,
            description = "Normalized expression matrix (features x samples); NO NAs allowed"
        ),
        expr_long = list(
            type = "data.frame",
            required = FALSE,
            description = "Long-format expression data (feature_id, sample_id, value + metadata)"
        ),

        # --- QC/PCA ---
        pca_object = list(
            type = "prcomp",
            required = FALSE,
            description = "PCA result object (for variance explained, loadings)"
        ),
        pca_scores = list(
            type = "data.frame",
            required = FALSE,
            description = "PCA scores with metadata (PC1, PC2, ..., sample info)"
        ),
        pca_3d = list(
            type = "plotly",
            required = FALSE,
            description = "3-D PCA plotly widget (PC1 x PC2 x PC3)"
        ),
        
        imp_hist_samp = list(
            type = "ggplot",
            required = FALSE,
            description = "Imputation histogram plot (ggplot object)"
        ),
        samples_hm = list(
            type = "pheatmap",
            required = FALSE,
            description = "Samples distance heatmap "
        ),
        samples_hm_w_na = list(
            type = "pheatmap",
            required = FALSE,
            description = "Samples distance heatmap with NA (relevant to proteomics)"
        ),

        # --- DE Results ---
        de_model = list(
            type = "model",
            required = FALSE,
            description = "Fitted DE model object (DESeq2 dds, limma fit, etc.)"
        ),
        de_stats = list(
            type = "data.frame",
            required = FALSE,
            description = "Full DE statistics for all features and contrasts"
        ),
        de_sig_stats = list(
            type = "data.frame",
            required = FALSE,
            description = "Subset of de_stats where pass_any_contrast == TRUE"
        ),
        de_expr_norm = list(
            type = "matrix",
            required = FALSE,
            description = "Expression matrix subset to significant DE features only"
        ),
        de_summary = list(
            type = "data.frame",
            required = FALSE,
            description = "Per-contrast summary counts (up, down, total)"
        ),
        de_final_table = list(
            type = "data.frame",
            required = FALSE,
            description = "DE-significant rows from final results table (equivalent to Final_results_DE_P_*.xlsx content)"
        ),
        all_final_xlsx = list(
            type = "raw",
            required = FALSE,
            description = "Raw bytes of Final_results_ALL_P_<p_cutoff>.xlsx (writeBin to round-trip)"
        ),
        de_final_xlsx = list(
            type = "raw",
            required = FALSE,
            description = "Raw bytes of Final_results_DE_P_<p_cutoff>.xlsx (writeBin to round-trip)"
        ),

        # --- Clustering ---
        clust_partition = list(
            type = "integer",
            required = FALSE,
            description = paste(
                "Cluster assignment per feature: a named integer vector (names are",
                "feature IDs), from the partition clustering when it ran, otherwise",
                "the hierarchical tree cut at k"
            )
        ),
        clust_partition_order = list(
            type = "character",
            required = FALSE,
            description = paste(
                "Feature IDs in the row order of the partition heatmap, top to",
                "bottom. Features the heatmap cannot draw (zero or undefined",
                "variance) are absent but keep their cluster in clust_partition.",
                "NULL when partition clustering did not run."
            )
        ),
        clust_patterns = list(
            type = "list",
            required = FALSE,
            description = "Binary clustering patterns"
        ),
        clust_patterns_list = list(
            type = "character",
            required = FALSE,
            description = paste(
                "Labels of the binary patterns that have at least one feature",
                "assigned (e.g. '010'). NULL when binary-pattern clustering did",
                "not run."
            )
        ),
        clust_heatmap_hier = list(
            type = "list",
            required = FALSE,
            description = "Hierarchical clustering (pheatmap result + dendrogram)"
        ),
        clust_heatmaps_by_pattern = list(
            type = "list",
            required = FALSE,
            description = "Named list of pheatmap objects per pattern"
        ),
        clust_heatmap_partition = list(
            type = "list",
            required = FALSE,
            description = "Partition clustering heatmap (pheatmap figure)"
        ),
        clust_heatmap_partition_fig = list(
            type = "gtable",
            required = FALSE,
            description = "Drawable gtable of the partition clustering heatmap (extracted from clust_heatmap_partition)"
        ),
        clust_heatmap_hier_fig = list(
            type = "list",
            required = FALSE,
            description = "Hierarchical clustering heatmap figure (pheatmap object only, extracted from clust_heatmap_hier)"
        ),

        # --- Configuration ---
        padj_cutoff = list(
            type = "numeric",
            required = TRUE,
            description = "Adjusted p-value threshold for significance"
        ),
        log_fc_cutoff = list(
            type = "numeric",
            required = TRUE,
            description = "Log2 fold change threshold"
        ),
        norm_method = list(
            type = "character",
            required = TRUE,
            description = "Normalization method used (e.g., 'TMM', 'VST', 'none')"
        ),
        group = list(
            type = "character",
            required = TRUE,
            description = "Primary grouping variable (column name in sample_meta)"
        ),
        color = list(
            type = "character",
            required = FALSE,
            description = "Color aesthetic variable (column name in sample_meta)"
        ),
        shape = list(
            type = "character",
            required = FALSE,
            description = "Shape aesthetic variable (column name in sample_meta)"
        ),

        # --- Enrichment (1 key; RNA-seq only for now) ---
        enrichment = list(
            type = "list",
            required = FALSE,
            description = paste(
                "Optional compact enrichment block (ORA + GSEA): available,",
                "gene_index, config, manifest, ora, gsea, gsea_leading_edge,",
                "gsea_rankings, pathway_membership. NULL when enrichment was not",
                "run or is incompatible. See validate_enrichment_payload()."
            )
        ),

        # --- Batch-correction QC (1 key; RNA-seq and proteomics) ---
        batch_qc = list(
            type = "list",
            required = FALSE,
            description = paste(
                "Before/after batch-correction QC figures as R objects: method,",
                "batch_cols, group_col, qc_keys_corrected, de, figures (pca,",
                "samples_hm, top_de_hm) and corrected (pca_object, pca_3d,",
                "expr_norm; absent in blocks written before it existed).",
                "Where the canonical QC keys are themselves corrected",
                "(qc_keys_corrected TRUE: proteomics), uncorrected holds the",
                "same three entries for the uncorrected side, and the entries",
                "of corrected are NULL.",
                "Filled for RNA-seq and proteomics when a correction",
                "ran; NULL otherwise, and NULL in metabolomics",
                "for now. See new_batch_qc_payload() and",
                "validate_batch_qc_payload()."
            )
        )
    )
}

#' Get list of all canonical key names
#'
#' @return Character vector of canonical key names
#' @export
get_canonical_keys <- function() {
    names(get_payload_key_definitions())
}

#' Get required canonical keys
#'
#' @return Character vector of required key names
#' @export
get_required_keys <- function() {
    defs <- get_payload_key_definitions()
    names(defs)[vapply(defs, function(x) isTRUE(x$required), logical(1))]
}

#' Get optional canonical keys
#'
#' @return Character vector of optional key names
#' @export
get_optional_keys <- function() {
    setdiff(get_canonical_keys(), get_required_keys())
}


# ------------------------------------------------------------
# Payload Initialization
# ------------------------------------------------------------

#' Initialize empty canonical Shiny payload
#'
#' Creates a payload structure with every canonical key set to NULL.
#' Use this as the starting point for all omics builders.
#'
#' @param source Character. Omics type: "rnaseq", "proteomics", "metabolomics"
#'   or "lipidomics"
#' @param version Character. Schema version (default: "2.0")
#'
#' @return Named list with all canonical keys initialized
#' @export
init_shiny_payload <- function(source, version = "2.0") {
    # Validate source
    valid_sources <- c("rnaseq", "proteomics", "metabolomics", "lipidomics")
    if (!source %in% valid_sources) {
        stop("source must be one of: ", paste(valid_sources, collapse = ", "))
    }

    # Initialize all keys to NULL
    keys <- get_canonical_keys()
    payload <- setNames(vector("list", length(keys)), keys)

    # Set execution info (always populated)
    payload$payload_version <- version
    payload$payload_created_at <- Sys.time()
    payload$payload_source <- source

    # Set config defaults (required keys need non-NULL defaults)
    payload$padj_cutoff <- 0.05
    payload$log_fc_cutoff <- log2(1.5)
    payload$norm_method <- "unknown"
    payload$group <- "unknown"

    payload
}


# ------------------------------------------------------------
# Payload Validation
# ------------------------------------------------------------

#' Assert Shiny payload conforms to canonical contract
#'
#' Validates that a payload has all required keys, correct types,
#' and passes dimensional consistency checks.
#'
#' @param payload Named list to validate
#' @param strict Logical. If TRUE, fail on unexpected keys (default: FALSE)
#' @param context Character. Context string for error messages
#'
#' @return payload (invisibly) if valid; stops with error otherwise
#' @export
assert_shiny_payload_contract <- function(payload, strict = FALSE, context = "payload") {
  prefix <- sprintf("[%s]", context)
  
  signal <- function(msg) {
    if (strict) {
      stop(msg, call. = FALSE)
    } else {
      warning(msg, call. = FALSE)
    }
  }
  
  # 1. Check it's a list
  if (!is.list(payload)) {
    signal(paste0(prefix, " must be a list, got ", class(payload)[1]))
    return(invisible(payload))
  }
  
  # 2. Check all canonical keys exist
  canonical_keys <- get_canonical_keys()
  missing_keys <- setdiff(canonical_keys, names(payload))
  # `enrichment` is an additive optional field: it may legitimately be ENTIRELY
  # ABSENT in older/pre-3C RNA payloads and in non-RNA omics. Never flag its
  # absence (present-but-NULL and present-block are both handled below).
  missing_keys <- setdiff(missing_keys, "enrichment")
  # Same for `batch_qc` and `clust_partition_order`: payloads written before
  # they existed do not carry them.
  missing_keys <- setdiff(missing_keys, "batch_qc")
  missing_keys <- setdiff(missing_keys, "clust_partition_order")
  if (length(missing_keys) > 0) {
    signal(paste0(
      prefix, " missing canonical keys: ",
      paste(missing_keys, collapse = ", ")
    ))
  }
  
  # 3. Check required keys are not NULL
  required_keys <- get_required_keys()
  null_required <- required_keys[vapply(payload[required_keys], is.null, logical(1))]
  if (length(null_required) > 0) {
    signal(paste0(
      prefix, " required keys are NULL: ",
      paste(null_required, collapse = ", ")
    ))
  }
  
  # 4. Type checks for critical keys
  
  # payload_source
  if (!is.character(payload$payload_source) || length(payload$payload_source) != 1) {
    signal(paste0(prefix, " payload_source must be a single string"))
  }
  
  # sample_meta
  if (!is.data.frame(payload$sample_meta)) {
    signal(paste0(prefix, " sample_meta must be a data.frame"))
  }
  
  if (!is.null(payload$sample_meta)) {
    if (is.null(rownames(payload$sample_meta)) ||
        any(rownames(payload$sample_meta) == "")) {
      signal(paste0(prefix, " sample_meta must have non-empty rownames (sample IDs)"))
    }
  }
  
  # expr_raw
  if (!is.matrix(payload$expr_raw)) {
    signal(paste0(prefix, " expr_raw must be a matrix"))
  }
  if (!is.numeric(payload$expr_raw)) {
    signal(paste0(prefix, " expr_raw must be numeric"))
  }
  
  # expr_norm
  if (!is.matrix(payload$expr_norm)) {
    signal(paste0(prefix, " expr_norm must be a matrix"))
  }
  if (!is.numeric(payload$expr_norm)) {
    signal(paste0(prefix, " expr_norm must be numeric"))
  }
  if (anyNA(payload$expr_norm)) {
    signal(paste0(prefix, " expr_norm must NOT contain NA values (imputation required)"))
  }

  # enrichment (optional; RNA-seq). Absent/NULL is fully valid (old payloads and
  # non-enrichment omics). When present it must be a list; deeper structural
  # checks live in validate_enrichment_payload() and run here in non-strict mode
  # so a malformed block warns without over-constraining the generic contract.
  if (!is.null(payload$enrichment)) {
    if (!is.list(payload$enrichment)) {
      signal(paste0(prefix, " enrichment must be a list or NULL"))
    } else if (exists("validate_enrichment_payload", mode = "function")) {
      validate_enrichment_payload(payload$enrichment, strict = FALSE)
    }
  }

  # batch_qc (optional; RNA-seq and proteomics). Absent/NULL is valid: older payloads and runs
  # without a correction. A present block must have the shape that
  # new_batch_qc_payload() builds, so a malformed one is caught here rather
  # than when the app dereferences it.
  validate_batch_qc_payload(payload$batch_qc, strict = strict, context = context)

  # clust_partition_order (optional). Read with [[: `$` would complete a missing
  # clust_partition to this key.
  for (problem in find_partition_order_problems(payload[["clust_partition_order"]],
                                                payload[["clust_partition"]])) {
    signal(paste0(prefix, " clust_partition_order ", problem))
  }

  # 5. Dimensional consistency
  expr_samples <- colnames(payload$expr_norm)
  meta_samples <- rownames(payload$sample_meta)
  
  if (is.null(expr_samples)) {
    signal(paste0(prefix, " expr_norm must have colnames (sample IDs)"))
  }
  
  if (!setequal(expr_samples, meta_samples)) {
    missing_in_meta <- setdiff(expr_samples, meta_samples)
    missing_in_expr <- setdiff(meta_samples, expr_samples)
    
    msg <- paste0(prefix, " sample mismatch between expr_norm and sample_meta")
    
    if (length(missing_in_meta) > 0) {
      msg <- paste0(
        msg,
        "\n  In expr but not meta: ",
        paste(head(missing_in_meta, 5), collapse = ", ")
      )
    }
    
    if (length(missing_in_expr) > 0) {
      msg <- paste0(
        msg,
        "\n  In meta but not expr: ",
        paste(head(missing_in_expr, 5), collapse = ", ")
      )
    }
    
    signal(msg)
  }
  
  # 6. Check de_expr_norm subset relationship (if present)
  if (!is.null(payload$de_expr_norm)) {
    if (!is.matrix(payload$de_expr_norm)) {
      signal(paste0(prefix, " de_expr_norm must be a matrix"))
    }
    
    de_features <- rownames(payload$de_expr_norm)
    all_features <- rownames(payload$expr_norm)
    
    if (!all(de_features %in% all_features)) {
      signal(paste0(prefix,
                    " de_expr_norm features must be a subset of expr_norm features"))
    }
  }
  
  # 7. Config variable validation
  if (!is.null(payload$color)) {
    if (!all(payload$color %in% colnames(payload$sample_meta))) {
      signal(paste0(prefix, " color '", payload$color,
                    "' not found in sample_meta columns"))
    }
  }
  
  if (!is.null(payload$shape)) {
    if (!all(payload$shape %in% colnames(payload$sample_meta))) {
      signal(paste0(prefix, " shape '", payload$shape,
                    "' not found in sample_meta columns"))
    }
  }
  
  invisible(payload)
}

#' Validate DE stats data.frame structure
#'
#' Checks that de_stats has expected columns and types.
#'
#' @param de_stats Data.frame to validate
#' @param context Character. Context for error messages
#'
#' @return de_stats (invisibly) if valid
#' @export
assert_de_stats <- function(de_stats, context = "de_stats") {
    prefix <- sprintf("[%s]", context)

    if (is.null(de_stats)) {
        return(invisible(NULL))
    }

    if (!is.data.frame(de_stats)) {
        stop(prefix, " must be a data.frame, got ", class(de_stats)[1], call. = FALSE)
    }

    # Required columns
    required_cols <- c("feature_id", "pass_any_contrast")
    missing <- setdiff(required_cols, colnames(de_stats))
    if (length(missing) > 0) {
        stop(prefix, " missing required columns: ", paste(missing, collapse = ", "), call. = FALSE)
    }

    # Type checks
    if (!is.character(de_stats$feature_id) && !is.factor(de_stats$feature_id)) {
        stop(prefix, " feature_id must be character or factor", call. = FALSE)
    }

    if (!is.numeric(de_stats$pass_any_contrast) && !is.logical(de_stats$pass_any_contrast)) {
        stop(prefix, " pass_any_contrast must be numeric (0/1) or logical", call. = FALSE)
    }

    invisible(de_stats)
}


# ------------------------------------------------------------
# Batch-correction QC block
# ------------------------------------------------------------

#' Assemble the `batch_qc` payload block
#'
#' Puts figures that were already built (by the same functions that draw the
#' report's before/after figures) into the shape of the canonical `batch_qc`
#' key. Nothing is computed here. Call it only when a correction ran; the
#' builder stores `NULL` otherwise.
#'
#' A heatmap pair is kept only when both sides exist, as the report shows a
#' before/after pair only when both figures were drawn. The `pca_result`
#' attribute that [qc_pca_scatter()] attaches (the full `prcomp`, with one
#' loading per feature) is dropped: the plots do not need it, and it would
#' make the payload grow with the number of features.
#'
#' @param method Correction method that ran (from its runtime record).
#' @param batch_cols Character vector of the batch column(s) corrected for.
#' @param group_col The group column the correction kept, or `NA` when none
#'   was recorded.
#' @param qc_keys_corrected Logical: do this payload's `expr_norm`, `pca_*` and
#'   `samples_hm` hold corrected values?
#' @param de List describing how the differential analysis treated batch
#'   (`fitted`, `input`, `batch_covariate`).
#' @param pca_panels List of ggplots, uncorrected and corrected alternating,
#'   one pair per row of `pca_columns`.
#' @param pca_columns Data.frame with `column` and `label`, one row per pair,
#'   in the order of `pca_panels`.
#' @param samples_hm,top_de_hm Lists with `uncorrected` and `corrected`
#'   heatmap objects (either may be `NULL`), or `NULL`.
#' @param corrected List of the batch-corrected counterparts of canonical
#'   keys: `pca_object` (prcomp), `pca_3d` (plotly) and `expr_norm` (matrix),
#'   each `NULL` when it was not built; or `NULL` (default) for none. Unlike
#'   the PCA panels, `pca_object` keeps its loadings: it is the corrected
#'   counterpart of the canonical `pca_object`, which keeps them too.
#' @param uncorrected The same three entries for the uncorrected side, for a
#'   payload whose canonical keys are themselves corrected
#'   (`qc_keys_corrected = TRUE`, as in proteomics); or `NULL` (default) where
#'   the canonical keys are the uncorrected side. The side the canonical keys
#'   already hold is not repeated here.
#' @return A list: `method`, `batch_cols`, `group_col`, `qc_keys_corrected`,
#'   `de`, `figures` (`pca`: a list of `list(column, label, uncorrected,
#'   corrected)`; `samples_hm`, `top_de_hm`: a pair or `NULL`) and
#'   `corrected` (`pca_object`, `pca_3d`, `expr_norm`, each possibly `NULL`);
#'   plus `uncorrected`, with the same three names, only when it was given.
#' @examples
#' p <- ggplot2::ggplot(data.frame(x = 1:2, y = 1:2), ggplot2::aes(x, y))
#' bq <- new_batch_qc_payload(
#'     method = "limma", batch_cols = "Batch", group_col = "Condition",
#'     qc_keys_corrected = FALSE,
#'     de = list(fitted = TRUE, input = "uncorrected", batch_covariate = FALSE),
#'     pca_panels = list(p, p),
#'     pca_columns = data.frame(column = "Batch", label = "Batch (batch)"),
#'     samples_hm = list(uncorrected = NULL, corrected = NULL))
#' is.null(bq$figures$samples_hm)  # TRUE: one side is missing
new_batch_qc_payload <- function(method, batch_cols, group_col, qc_keys_corrected, de,
                                 pca_panels, pca_columns,
                                 samples_hm = NULL, top_de_hm = NULL,
                                 corrected = NULL, uncorrected = NULL) {
    if (length(pca_panels) != 2 * nrow(pca_columns)) {
        stop("[batch_qc] Expected two PCA plots (uncorrected, corrected) per colour column: ",
             nrow(pca_columns), " column(s) but ", length(pca_panels), " plot(s). ",
             "The panels and their labels must come from the same panel builder.",
             call. = FALSE)
    }
    without_pca_result <- function(p) {
        attr(p, "pca_result") <- NULL
        p
    }
    pca <- lapply(seq_len(nrow(pca_columns)), function(i) {
        list(
            column      = as.character(pca_columns$column[i]),
            label       = as.character(pca_columns$label[i]),
            uncorrected = without_pca_result(pca_panels[[2 * i - 1]]),
            corrected   = without_pca_result(pca_panels[[2 * i]])
        )
    })
    pair_or_null <- function(pair) {
        if (is.null(pair$uncorrected) || is.null(pair$corrected)) return(NULL)
        list(uncorrected = pair$uncorrected, corrected = pair$corrected)
    }

    # list() keeps NULL entries, so the three names are always present.
    counterparts <- function(side) {
        list(pca_object = side$pca_object, pca_3d = side$pca_3d, expr_norm = side$expr_norm)
    }

    block <- list(
        method            = as.character(method),
        batch_cols        = as.character(batch_cols),
        group_col         = as.character(group_col),
        qc_keys_corrected = isTRUE(qc_keys_corrected),
        de                = de,
        figures           = list(
            pca        = pca,
            samples_hm = pair_or_null(samples_hm),
            top_de_hm  = pair_or_null(top_de_hm)
        ),
        corrected         = counterparts(corrected)
    )
    # Only where it was given: a block whose canonical keys are the
    # uncorrected side keeps the shape it has always had.
    if (!is.null(uncorrected)) block$uncorrected <- counterparts(uncorrected)
    block
}

#' Check the structure of a `batch_qc` payload block
#'
#' Checks the fields the app reads, in the shape [new_batch_qc_payload()]
#' builds. The figures' classes are not checked, only that each one is there:
#' they are whatever the report's plotting functions return. The entries of
#' `corrected` and `uncorrected` are checked against the canonical keys they
#' stand in for, since the app draws them with the same code; either may be
#' absent (`corrected` in a block written before it existed, `uncorrected`
#' wherever the canonical keys are the uncorrected side).
#'
#' @param batch_qc The block, or `NULL` (valid: no correction ran, or a
#'   payload written before the key existed).
#' @param strict If `TRUE` (default), stop at the first problem; otherwise
#'   warn about each one.
#' @param context Label that starts each message, e.g. the omics.
#' @return `TRUE` invisibly when the block is valid; `FALSE` invisibly when it
#'   is not and `strict = FALSE`.
#' @examples
#' validate_batch_qc_payload(NULL)                     # TRUE: nothing to check
#' validate_batch_qc_payload("limma", strict = FALSE)  # warns: not a list
validate_batch_qc_payload <- function(batch_qc, strict = TRUE, context = "payload") {
    if (is.null(batch_qc)) return(invisible(TRUE))

    ok <- TRUE
    signal <- function(...) {
        ok <<- FALSE
        msg <- paste0("[", context, "] batch_qc", ...)
        if (strict) stop(msg, call. = FALSE) else warning(msg, call. = FALSE)
    }
    is_string <- function(x, na_ok = FALSE) {
        is.character(x) && length(x) == 1 && (na_ok || !is.na(x))
    }
    is_flag <- function(x, na_ok = FALSE) {
        is.logical(x) && length(x) == 1 && (na_ok || !is.na(x))
    }

    if (!is.list(batch_qc)) {
        signal(" must be a list or NULL, got ", class(batch_qc)[1],
               ". Build it with new_batch_qc_payload().")
        return(invisible(FALSE))
    }

    fields <- c("method", "batch_cols", "group_col", "qc_keys_corrected", "de", "figures")
    present <- fields[!vapply(fields, function(k) is.null(batch_qc[[k]]), logical(1))]
    if (length(present) < length(fields)) {
        signal(" is missing: ", paste(setdiff(fields, present), collapse = ", "),
               ". Build it with new_batch_qc_payload().")
    }

    if ("method" %in% present && !is_string(batch_qc$method)) {
        signal("$method must be a single string (the correction method that ran)")
    }
    if ("batch_cols" %in% present &&
        (!is.character(batch_qc$batch_cols) || length(batch_qc$batch_cols) == 0 ||
         anyNA(batch_qc$batch_cols))) {
        signal("$batch_cols must be a non-empty character vector without NA")
    }
    if ("group_col" %in% present && !is_string(batch_qc$group_col, na_ok = TRUE)) {
        signal("$group_col must be a single string (NA when none was recorded)")
    }
    if ("qc_keys_corrected" %in% present && !is_flag(batch_qc$qc_keys_corrected)) {
        signal("$qc_keys_corrected must be TRUE or FALSE")
    }

    if ("de" %in% present) {
        de <- batch_qc$de
        if (!is.list(de) || !all(c("fitted", "input", "batch_covariate") %in% names(de))) {
            signal("$de must be a list with fitted, input and batch_covariate")
        } else if (!is_flag(de$fitted) || !is_string(de$input, na_ok = TRUE) ||
                   !is_flag(de$batch_covariate, na_ok = TRUE)) {
            signal("$de must hold fitted (TRUE/FALSE), input (a string or NA) and ",
                   "batch_covariate (TRUE/FALSE/NA); see rna_de_batch_treatment() and ",
                   "proteomics_de_batch_treatment()")
        }
    }

    if ("figures" %in% present) {
        fig <- batch_qc$figures
        if (!is.list(fig)) {
            signal("$figures must be a list with pca, samples_hm and top_de_hm")
        } else {
            if (!is.list(fig$pca)) {
                signal("$figures$pca must be a list with one entry per colour column")
            } else {
                entry_fields <- c("column", "label", "uncorrected", "corrected")
                for (i in seq_along(fig$pca)) {
                    e <- fig$pca[[i]]
                    where <- sprintf("$figures$pca[[%d]]", i)
                    if (!is.list(e)) {
                        signal(where, " must be a list with ", paste(entry_fields, collapse = ", "))
                        next
                    }
                    lacking <- entry_fields[vapply(entry_fields, function(k) is.null(e[[k]]),
                                                   logical(1))]
                    if (length(lacking) > 0) {
                        signal(where, " is missing: ", paste(lacking, collapse = ", "))
                    } else if (!is_string(e$column) || !is_string(e$label)) {
                        signal(where, " column and label must be single strings")
                    }
                }
            }
            # A pair is NULL when either side was not drawn; never half a pair.
            for (k in c("samples_hm", "top_de_hm")) {
                pair <- fig[[k]]
                if (!is.null(pair) &&
                    (!is.list(pair) || is.null(pair$uncorrected) || is.null(pair$corrected))) {
                    signal("$figures$", k, " must be NULL or a list with both ",
                           "uncorrected and corrected")
                }
            }
        }
    }

    # `corrected` came later than the other fields: a block written before it
    # lacks it. `uncorrected` exists only where the canonical keys are the
    # corrected side. Each entry is NULL when it was not built.
    for (side in c("corrected", "uncorrected")) {
        counterparts <- batch_qc[[side]]
        if (is.null(counterparts)) next
        if (!is.list(counterparts)) {
            signal("$", side, " must be NULL or a list with pca_object, pca_3d and expr_norm")
            next
        }
        if (!is.null(counterparts$pca_object) && !inherits(counterparts$pca_object, "prcomp")) {
            signal("$", side, "$pca_object must be NULL or a prcomp, got ",
                   class(counterparts$pca_object)[1])
        }
        if (!is.null(counterparts$pca_3d) && !inherits(counterparts$pca_3d, "plotly")) {
            signal("$", side, "$pca_3d must be NULL or a plotly widget, got ",
                   class(counterparts$pca_3d)[1])
        }
        m <- counterparts$expr_norm
        if (!is.null(m) &&
            (!is.matrix(m) || !is.numeric(m) || is.null(colnames(m)) || anyNA(m))) {
            signal("$", side, "$expr_norm must be NULL or a numeric matrix with sample ",
                   "column names and no NA, like the canonical expr_norm")
        }
    }

    invisible(ok)
}


# ------------------------------------------------------------
# Legacy Alias Helpers
# ------------------------------------------------------------

#' Attach legacy aliases to a canonical payload (pass-through)
#'
#' @param payload Canonical payload list
#' @return payload unchanged (legacy aliases are added by domain builders)
#' @export
attach_legacy_aliases <- function(payload) {
    payload
}

# ------------------------------------------------------------
# Expression Data Helpers
# ------------------------------------------------------------

#' Build long-format expression data.frame
#'
#' Converts a wide expression matrix to long format and joins with sample metadata.
#' Useful for ggplot2-based visualizations.
#'
#' @param expr_mat Numeric matrix (features x samples) with rownames and colnames
#' @param sample_meta Data.frame with sample metadata; rownames must match expr_mat colnames
#'
#' @return Data.frame with columns: feature_id, sample_id, value, + all sample_meta columns
#' @export
build_expr_long <- function(expr_mat, sample_meta) {
    if (is.null(expr_mat) || is.null(sample_meta)) {
        return(NULL)
    }

    # Convert matrix to long format
    expr_df <- as.data.frame(expr_mat)
    expr_df$feature_id <- rownames(expr_mat)

    expr_long <- tidyr::pivot_longer(
        expr_df,
        cols = -feature_id,
        names_to = "sample_id",
        values_to = "value"
    )

    # Join with sample metadata
    meta_df <- sample_meta
    meta_df$sample_id <- rownames(sample_meta)

    expr_long <- merge(expr_long, meta_df, by = "sample_id", all.x = TRUE)

    expr_long
}

#' Build the canonical feature_annot data.frame from a row_data table
#'
#' Standardises the per-omics \code{pre$row_data} feature-metadata table into the
#' shape the Shiny contract expects for \code{feature_annot}: feature IDs as
#' rownames, with every remaining column carried through as-is. Because each
#' pipeline's \code{row_data} already holds exactly \code{[id_col] + the
#' configured annotation columns}, this single rule reproduces the desired
#' per-omics behaviour with no omics-specific logic — and any annotation column
#' added upstream in future automatically flows into the payload.
#'
#' @param row_data Feature-metadata data.frame (or NULL). The feature ID may be
#'   an explicit column and/or the rownames.
#' @param id_col Name of the ID column to lift to rownames. If absent from
#'   \code{row_data} (e.g. the rnaseq matrix/tximport branch names it literally
#'   "gene_id", which can differ from \code{config$id_columns$gene_id}), the
#'   first column is used as the key instead.
#' @return A data.frame with rownames = feature IDs and the ID column dropped
#'   from the body (0 columns is valid — a minimal feature-ID table), or NULL if
#'   \code{row_data} is NULL.
#' @export
build_feature_annot <- function(row_data, id_col = NULL) {
    if (is.null(row_data)) return(NULL)

    rd <- as.data.frame(row_data, check.names = FALSE, stringsAsFactors = FALSE)

    # Resolve the key column: prefer id_col, else fall back to the first column
    # (mirrors the rnaseq de_stats-join fallback in 06_shiny_export.R).
    key_col <- if (!is.null(id_col) && id_col %in% colnames(rd)) {
        id_col
    } else if (ncol(rd) > 0) {
        colnames(rd)[1]
    } else {
        NULL
    }

    # Feature IDs live in rownames (so downstream Shiny code indexes by
    # rownames(feature_annot), matching expr_norm/sample_meta) and the ID column
    # is intentionally dropped from the body — the body is annotation columns
    # only. Any future column in row_data is kept here automatically.
    ids  <- if (!is.null(key_col)) as.character(rd[[key_col]]) else rownames(rd)
    body <- rd[, setdiff(colnames(rd), key_col), drop = FALSE]

    if (!is.null(ids) && length(ids) == nrow(body)) {
        rownames(body) <- make.unique(ids)
    }

    body
}


# ------------------------------------------------------------
# Shared payload helpers
# ------------------------------------------------------------
# The RNA-seq, proteomics and metabolomics builders carry the same logic
# inline; they are not migrated to these helpers yet (a separate change).

#' The \code{de_final_table} key: the DE rows of a final-results table
#'
#' Takes the final-results data.frame that also feeds the Final_results
#' workbooks and keeps the rows differential analysis flagged
#' (\code{pass_any_contrast == 1}), without the workbook's
#' \code{manual_cutoffs*} formula columns and without the flag itself. When the
#' clustering produced an order, \code{order} (the feature's rank in the
#' clustering order) and one \code{<sample>.zscore} column per sample are
#' appended. Rows keep the order of \code{final_results}.
#'
#' @param final_results Final-results data.frame, or NULL.
#' @param id_col Name of the feature ID column of \code{final_results}.
#' @param clustering_res Clustering result, or NULL. Its \code{excel_order}
#'   (\code{ordered_ids}, \code{zscore_mat}) is used when present.
#' @return A data.frame, with zero rows when no feature passes; NULL when
#'   \code{final_results} is NULL or has no \code{pass_any_contrast} column.
#' @examples
#' fr <- data.frame(feature_id = c("F1", "F2"), pass_any_contrast = c(1L, 0L),
#'                  manual_cutoffs.A_vs_B = c("x", "y"))
#' build_shiny_de_final_table(fr)
build_shiny_de_final_table <- function(final_results, id_col = "feature_id",
                                       clustering_res = NULL) {
    if (is.null(final_results) || !"pass_any_contrast" %in% names(final_results)) {
        return(NULL)
    }
    if (!id_col %in% names(final_results)) {
        stop("build_shiny_de_final_table(): the final-results table has no ID column '",
             id_col, "'. Columns: ", paste(utils::head(names(final_results), 10), collapse = ", "),
             call. = FALSE)
    }
    is_de <- !is.na(final_results$pass_any_contrast) & final_results$pass_any_contrast == 1
    de_df <- final_results[is_de, , drop = FALSE]
    keep  <- !startsWith(names(de_df), "manual_cutoffs") & names(de_df) != "pass_any_contrast"
    de_df <- de_df[, keep, drop = FALSE]

    excel_ord <- clustering_res$excel_order
    if (!is.null(excel_ord) && !is.null(excel_ord$ordered_ids)) {
        ids <- de_df[[id_col]]
        de_df$order <- match(ids, excel_ord$ordered_ids)
        if (!is.null(excel_ord$zscore_mat)) {
            zmat  <- excel_ord$zscore_mat
            de_df <- cbind(de_df, zmat[match(ids, rownames(zmat)), , drop = FALSE])
        }
    }
    de_df
}

#' What is wrong with a payload's partition row order
#'
#' A valid order holds each drawn feature once and lists the clusters of
#' \code{clust_partition} one after the other, by ascending number. A feature of
#' \code{clust_partition} that is absent from it is not a problem: the heatmap
#' could not draw it.
#'
#' @param partition_order Value of \code{clust_partition_order}; NULL is valid.
#' @param clusters Value of \code{clust_partition}, or NULL.
#' @return Character vector of problems, empty when the order is valid.
#' @examples
#' find_partition_order_problems(c("F2", "F1"), c(F1 = 1L, F2 = 1L))
find_partition_order_problems <- function(partition_order, clusters) {
    if (is.null(partition_order)) return(character(0))
    if (!is.character(partition_order) || length(partition_order) == 0) {
        return("must be a non-empty character vector or NULL")
    }
    problems <- c(
        if (anyNA(partition_order)) "contains NA",
        if (anyDuplicated(partition_order) > 0) "contains duplicated feature IDs",
        if (!all(partition_order %in% c(names(clusters), NA))) {
            "contains feature IDs that are not in clust_partition"
        }
    )
    if (length(problems) > 0) return(problems)
    if (!isFALSE(is.unsorted(clusters[partition_order]))) { # NA for a missing cluster
        return("does not list the clusters one after the other, by ascending number")
    }
    character(0)
}

#' The \code{clust_*} keys of a payload, from a clustering result
#'
#' Reads the shape every clustering module returns: \code{objects}
#' (\code{clusters}, \code{partition_order}, \code{patterns}, \code{patterns_list},
#' \code{heatmaps_by_pattern}, \code{hm_hier_de}) and \code{plots}
#' (\code{partition_heatmap}; \code{hm_hier_de} or \code{p_cluster_hier} as a
#' fallback for the hierarchical heatmap). The drawable figures are the
#' \code{gtable} of the stored pheatmap objects. Nothing is computed.
#'
#' @param clustering_res Clustering result, or NULL.
#' @return Named list with the nine \code{clust_*} canonical keys, each NULL
#'   when the clustering did not produce it. Assign with
#'   \code{payload[names(keys)] <- keys}, which keeps NULL keys present.
#' @examples
#' names(extract_shiny_clustering_keys(NULL))
extract_shiny_clustering_keys <- function(clustering_res) {
    keys <- c("clust_partition", "clust_partition_order",
              "clust_patterns", "clust_patterns_list",
              "clust_heatmap_hier", "clust_heatmaps_by_pattern",
              "clust_heatmap_partition", "clust_heatmap_partition_fig",
              "clust_heatmap_hier_fig")
    out <- stats::setNames(vector("list", length(keys)), keys)
    if (is.null(clustering_res)) return(out)

    # Exact lookups: `$` would let a missing `patterns` partially match
    # `patterns_list`.
    src <- clustering_res[["objects"]] %||% clustering_res
    out["clust_partition"] <- list(src[["clusters"]] %||% src[["New_clusters"]])
    out["clust_partition_order"] <- list(src[["partition_order"]])
    # The pattern list belongs to the patterns: without patterns it stays NULL.
    if (!is.null(src[["patterns"]])) {
        out["clust_patterns"]      <- list(src[["patterns"]])
        out["clust_patterns_list"] <- list(src[["patterns_list"]])
    }
    out["clust_heatmaps_by_pattern"] <- list(src[["heatmaps"]] %||% src[["heatmaps_by_pattern"]])

    partition <- clustering_res$plots$partition_heatmap
    out["clust_heatmap_partition"]     <- list(partition)
    out["clust_heatmap_partition_fig"] <- list(if (is.list(partition)) partition$gtable)

    hier <- clustering_res$objects$hm_hier_de
    if (is.null(hier) && !is.null(clustering_res$plots)) {
        hier <- clustering_res$plots$hm_hier_de %||% clustering_res$plots$p_cluster_hier
    }
    out["clust_heatmap_hier"]     <- list(hier)
    out["clust_heatmap_hier_fig"] <- list(if (is.list(hier) && is.list(hier$pheatmap)) {
        hier$pheatmap$gtable
    })
    out
}

#' Fill missing values for display, and record which cells were filled
#'
#' The canonical \code{expr_norm} may hold no NA, while a working matrix can.
#' Each missing value is replaced by the median of its feature's observed
#' values (0 for a feature with none), the rule the metabolomics payload uses.
#' The filled values are for drawing only: no statistic is computed from them,
#' and the returned \code{filled} table says which cells they are.
#'
#' @param mat Numeric matrix (features x samples) with row and column names,
#'   or NULL.
#' @return list(mat, filled): \code{mat} without NA, and \code{filled} a
#'   data.frame(feature_id, sample_id) with one row per filled cell (zero rows
#'   when nothing was missing).
#' @examples
#' m <- matrix(c(1, NA, 3, 4), 2, dimnames = list(c("F1", "F2"), c("S1", "S2")))
#' fill_shiny_display_na(m)
fill_shiny_display_na <- function(mat) {
    none <- data.frame(feature_id = character(0), sample_id = character(0),
                       stringsAsFactors = FALSE)
    if (is.null(mat) || !anyNA(mat)) return(list(mat = mat, filled = none))
    if (is.null(rownames(mat)) || is.null(colnames(mat))) {
        stop("fill_shiny_display_na(): the matrix needs feature (row) and sample ",
             "(column) names, so the filled cells can be recorded.", call. = FALSE)
    }
    na_idx <- which(is.na(mat), arr.ind = TRUE)
    filled <- data.frame(feature_id = rownames(mat)[na_idx[, 1]],
                         sample_id  = colnames(mat)[na_idx[, 2]],
                         stringsAsFactors = FALSE)
    for (i in unique(na_idx[, 1])) {
        row_median <- stats::median(mat[i, ], na.rm = TRUE)
        if (is.na(row_median)) row_median <- 0
        mat[i, is.na(mat[i, ])] <- row_median
    }
    list(mat = mat, filled = filled)
}
