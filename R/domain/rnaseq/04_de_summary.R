#' Run DESeq2 differential expression analysis
#'
#' Accepts either raw integer count matrices or tximport objects. Input type is
#' detected automatically and the appropriate DESeq2 constructor is used.
#'
#' @param counts Expression input: integer count matrix (genes x samples) OR tximport object.
#'   For tximport, must contain 'counts', 'abundance', and 'length' matrices.
#' @param meta Data frame with sample metadata
#' @param contrasts_df Data frame with columns: Contrast_name, Factor, Numerator, Denominator
#' @param de_cfg List with DE configuration (p_cutoff, linear_fc_cutoff, sample_col, sample_alignment, etc.)
#' @param batch_cfg Output of [get_rna_batch_model_config()], or `NULL`. When
#'   enabled, the batch column(s) enter the design before the group
#'   (`~ Batch + Group`); the contrasts are unchanged.
#' @return List with 'dds' (DESeqDataSet), 'tables' (list of DE result data
#'   frames) and 'design' (the fitted design, [rna_de_design_record()])
#' @export
run_deseq2_de <- function(counts, meta, contrasts_df, de_cfg, batch_cfg = NULL) {
    # Validate contrasts
    if (nrow(contrasts_df) == 0) {
        stop("contrasts_df is empty")
    }

    # Get factor column
    factor_col <- unique(contrasts_df$Factor)
    if (length(factor_col) != 1) {
        stop("All contrasts must use the same factor column")
    }
    factor_col <- factor_col[[1]]

    if (!factor_col %in% colnames(meta)) {
        stop(sprintf("Factor column '%s' not found in metadata", factor_col))
    }

    # Ensure factor
    meta[[factor_col]] <- as.factor(meta[[factor_col]])

    # Store levels for validation
    valid_levels <- levels(meta[[factor_col]])

    # Extract sample column from config (default to rownames-based alignment)
    sample_col <- de_cfg$sample_col %||% de_cfg$id_columns$sample_col %||% "SampleID"

    # Ensure sample_col exists in meta; if not, try to use rownames
    if (!sample_col %in% colnames(meta)) {
        if (!is.null(rownames(meta)) && !any(rownames(meta) == "")) {
            meta[[sample_col]] <- rownames(meta)
            message(sprintf("[run_deseq2_de] Using rownames as sample_col '%s'", sample_col))
        } else {
            stop(sprintf("Sample column '%s' not found in metadata and rownames are not usable", sample_col))
        }
    }

    # Determine alignment mode from config (strict by default)
    lenient_alignment <- identical(de_cfg$sample_alignment, "lenient")

    # Batch is checked on the samples that enter DE before the dataset is
    # built: DESeqDataSetFromMatrix() itself rejects a rank-deficient design,
    # with a message that does not say which batch holds which group.
    batch_cols <- if (isTRUE(batch_cfg$enabled)) batch_cfg$batch_cols else character(0)
    if (length(batch_cols) > 0) {
        expr_samples <- if (identical(detect_source_type(counts), "tximport")) {
            colnames(counts$counts)
        } else {
            colnames(counts)
        }
        meta <- prepare_rna_batch_design(meta, expr_samples, sample_col, factor_col, batch_cols)
    }

    # Create DESeqDataSet using factory (handles both matrix and tximport)
    design_formula <- if (length(batch_cols) > 0) {
        rna_batch_design_formula(factor_col, batch_cols)
    } else {
        stats::as.formula(paste0("~ ", factor_col))
    }
    if (length(batch_cols) > 0) {
        message(sprintf("[run_deseq2_de] Batch in the DE model: design %s",
                        paste(deparse(design_formula), collapse = " ")))
    }
    dds0 <- create_deseq_dataset(
        expr = counts,
        meta = meta,
        design = design_formula,
        sample_col = sample_col,
        lenient_alignment = lenient_alignment
    )

    # DESeq2 mode selection from config
    deseq_mode <- de_cfg$deseq_mode %||% "default"

    if (deseq_mode == "legacy") {
        # Legacy mode: betaPrior=TRUE, modelMatrixType="expanded"
        # This matches the old "Neat RNA-Seq" pipeline behavior
        message("Using DESeq2 LEGACY mode (betaPrior=TRUE, expanded model)")
        dds <- DESeq2::DESeq(
            dds0,
            betaPrior = TRUE,
            modelMatrixType = "expanded"
        )
    } else {
        # Default mode: uses package defaults (betaPrior=FALSE in modern DESeq2)
        message("Using DESeq2 DEFAULT mode (package defaults)")
        dds <- DESeq2::DESeq(dds0)
    }

    # Extract results per contrast
    tables <- list()
    for (i in 1:nrow(contrasts_df)) {
        cn <- contrasts_df$Contrast_name[i]
        num <- contrasts_df$Numerator[i]
        den <- contrasts_df$Denominator[i]
        # FIX: Ensure contrast is a character vector, not a data.frame row
        # Using $ accessor guarantees vector extraction
        contrast <- c(as.character(contrasts_df$Factor[i]), as.character(num), as.character(den))
        # Level Validation
        if (!num %in% valid_levels) {
            warning(sprintf("Numerator '%s' not in factor levels for contrast '%s'. Skipping.", num, cn))
            next
        }
        if (!den %in% valid_levels) {
            warning(sprintf("Denominator '%s' not in factor levels for contrast '%s'. Skipping.", den, cn))
            next
        }

        # Compute alpha cutoff
        alpha_cut <- de_cfg$p_cutoff %||% de_cfg$padj_cutoff %||% 0.05

        # Extract results
        res <- DESeq2::results(
            dds,
            contrast = contrast,
            alpha = alpha_cut
        )

        # Convert to data frame with explicit column enforcement
        tab <- as.data.frame(res)

        # CRITICAL: Ensure required columns exist (even if NA)
        required_cols <- c("log2FoldChange", "pvalue", "padj")
        for (col in required_cols) {
            if (!col %in% colnames(tab)) {
                warning(sprintf("Column '%s' missing in results for contrast '%s'. Adding as NA.", col, cn))
                tab[[col]] <- NA_real_
            }
        }

        # Add gene IDs
        tab$FeatureID <- rownames(tab)

        tables[[cn]] <- tab
    }

    design_record <- rna_de_design_record(
        engine        = "DESeq2",
        mode          = deseq_mode,
        formula       = paste(deparse(DESeq2::design(dds)), collapse = " "),
        batch_cols    = batch_cols,
        design_matrix = stats::model.matrix(
            DESeq2::design(dds), data = as.data.frame(SummarizedExperiment::colData(dds)))
    )

    # Return both dds and tables for Shiny export
    return(list(
        dds = dds,
        tables = tables,
        design = design_record
    ))
}


#' Build RNA-seq summary data frame from DESeq2 results
#'
#' @param de_tables List of DESeq2 result tables (output from run_deseq2_de)
#' @param de_cfg DE configuration list
#' @return Data frame with summary statistics and pass flags
#' @export
build_rnaseq_summary_df <- function(de_tables, de_cfg) {

  if (length(de_tables) == 0) {
    warning("No DE tables provided to build_rnaseq_summary_df")
    return(data.frame())
  }
  
  padj_cutoff <- de_cfg$p_cutoff %||% de_cfg$padj_cutoff %||% 0.05
  linear_fc_cutoff <- de_cfg$linear_fc_cutoff %||% 1.5
  
  all_genes <- unique(unlist(lapply(de_tables, function(x) x$FeatureID)))
  
  summary_df <- data.frame(
    FeatureID = all_genes,
    stringsAsFactors = FALSE
  )
  
  for (cn in names(de_tables)) {
    tab <- de_tables[[cn]]
    idx <- match(summary_df$FeatureID, tab$FeatureID)
    
    
    lfc <- tab$log2FoldChange[idx]
    raw_fc <- ifelse(lfc >= 0, 2^lfc, -1 * (2^-lfc))
    rounded_fc <- signif(raw_fc, 3)

    # Carry the model's own estimate next to its linear presentation. linearFC
    # is derived from log2FC and is signed-reciprocal below 1, so on its own it
    # cannot be checked against the per-sample values. Stored unrounded on
    # purpose: rounding here would make signif(2^log2FC, 3) disagree with the
    # linearFC below for the features whose 4th digit matters, and the whole
    # point of the column is that the two reconcile exactly.
    summary_df[[paste0("log2FC.", cn)]] <- lfc

    fc_col <- paste0("linearFC.", cn)
    summary_df[[fc_col]] <- rounded_fc
    
    # Online preranked enrichment (.build_fgsea_ranks()) prefers the test
    # statistic; without it a run that reloads this export (files$de_table)
    # falls back to a p-value ranking there. Offline GSEA builds its rankings
    # from p-values and fold changes and never reads it. [[ ]] rather than $,
    # which would partially match another column. A table without one writes no
    # column.
    summary_df[[paste0("stat.", cn)]] <- tab[["stat"]][idx]
    summary_df[[paste0("pvalue.", cn)]] <- tab$pvalue[idx]
    summary_df[[paste0("padj.", cn)]] <- tab$padj[idx]
    
    pass_col <- paste0(cn, "_pass")

    # Gate on lfc, the model's own estimate, not on rounded_fc.
    #
    # rounded_fc is signif(2^log2FC, 3), a display value. At three significant
    # digits everything in [1.495, 1.5) rounds UP to 1.50, and 1.50 >= 1.5 is
    # TRUE, so a gene that moved 1.4957-fold was flagged as passing a 1.5-fold
    # cutoff. The window is |log2FC| in [0.58015, 0.58496) and the error is
    # one-sided: rounding can only add genes, never drop a real one.
    #
    # This is the pipeline's own significance flag, so those genes reached the
    # Excel and TSV exports, the Shiny payload, the clustering heatmap and the
    # enrichment gene lists, with nothing anywhere to contradict them.
    #
    # lfc is right there, three lines up, and is already written unrounded to
    # log2FC.<contrast>. Comparing in log2 space keeps the same threshold:
    # |FC| >= C on the linear scale is |log2FC| >= log2(C).
    is_sig <- !is.na(tab$padj[idx]) &
      tab$padj[idx] <= padj_cutoff &
      !is.na(lfc) &
      abs(lfc) >= log2(linear_fc_cutoff)

    summary_df[[pass_col]] <- ifelse(is_sig, 1, NA)
                                    
  }
  
  # 4. Pass Any 
  pass_cols <- grep("_pass$", colnames(summary_df), value = TRUE)
  if (length(pass_cols) > 0) {
    summary_df$pass_any_contrast <- apply(summary_df[, pass_cols, drop = FALSE], 1, function(x) {
      val <- any(x == 1 & !is.na(x))
      if(val) return(1) else return(NA)
    })
  } else {
    summary_df$pass_any_contrast <- NA
  }
  
  return(summary_df)
}

#' Build DE summary counts table
#'
#' Creates a summary table showing counts of upregulated, downregulated,
#' and total DE genes for each contrast, plus an overall pass_any row.
#'
#' @param summary_df Summary data frame from build_rnaseq_summary_df()
#' @param contrasts_df Contrasts data frame with Contrast_name column
#' @return Data frame with columns: Name, up, down, any
#' @export
build_de_summary_counts <- function(summary_df, contrasts_df) {
    if (is.null(summary_df) || nrow(summary_df) == 0) {
        warning("Summary data frame is empty, cannot build summary counts")
        return(data.frame(Name = character(0), up = integer(0), down = integer(0), any = integer(0)))
    }

    # Get contrast names from contrasts_df
    contrast_names <- contrasts_df$Contrast_name

    # Initialize result data frame
    result <- data.frame(
        Name = character(),
        up = integer(),
        down = integer(),
        any = integer(),
        stringsAsFactors = FALSE
    )

    # Process each contrast
    for (cn in contrast_names) {
        # Get pass column for this contrast
        pass_col <- paste0(cn, "_pass")
        fc_col <- paste0("linearFC.", cn)

        # Check if columns exist
        if (!pass_col %in% colnames(summary_df) || !fc_col %in% colnames(summary_df)) {
            warning(sprintf("Missing columns for contrast '%s', skipping", cn))
            next
        }

        # Get pass mask (only genes passing significance)
        pass_mask <- summary_df[[pass_col]] %in% TRUE

        # Count up (positive linearFC and pass)
        up_mask <- pass_mask & (summary_df[[fc_col]] > 0)
        n_up <- sum(up_mask, na.rm = TRUE)

        # Count down (negative linearFC and pass)
        down_mask <- pass_mask & (summary_df[[fc_col]] < 0)
        n_down <- sum(down_mask, na.rm = TRUE)

        # Any = up + down
        n_any <- n_up + n_down

        # Add row
        result <- rbind(result, data.frame(
            Name = cn,
            up = n_up,
            down = n_down,
            any = n_any,
            stringsAsFactors = FALSE
        ))
    }

    # Add pass_any row
    if ("pass_any_contrast" %in% colnames(summary_df)) {
        n_pass_any <- sum(summary_df$pass_any_contrast %in% TRUE, na.rm = TRUE)
        result <- rbind(result, data.frame(
            Name = "pass_any",
            up = 0L,
            down = 0L,
            any = n_pass_any,
            stringsAsFactors = FALSE
        ))
    }

    return(result)
}


#' Run limma differential expression for preprocessed RNA data
#'
#' Used when input is already normalized (preprocessed). Expects log-scale
#' expression values. Returns the same structure as run_deseq2_de() so
#' downstream code (build_rnaseq_summary_df, Shiny export, etc.) works
#' without changes.
#'
#' @param expr Numeric matrix (genes x samples), already normalized/log-transformed.
#' @param meta Data frame with sample metadata.
#' @param contrasts_df Data frame with columns: Contrast_name, Factor, Numerator, Denominator.
#' @param de_cfg DE configuration list.
#' @param batch_cfg Output of [get_rna_batch_model_config()], or `NULL`. When
#'   enabled, treatment-coded batch columns are added after the group columns
#'   ([build_rna_limma_design()]); the contrasts are unchanged.
#' @return List with 'dds' (NULL), 'tables' (named list of DE result data
#'   frames) and 'design' (the fitted design, [rna_de_design_record()]).
run_limma_rna_de <- function(expr, meta, contrasts_df, de_cfg, batch_cfg = NULL) {
    if (!requireNamespace("limma", quietly = TRUE)) {
        stop("Package 'limma' is required for DE on preprocessed data.", call. = FALSE)
    }

    if (nrow(contrasts_df) == 0) {
        stop("contrasts_df is empty")
    }

    factor_col <- unique(contrasts_df$Factor)
    if (length(factor_col) != 1) {
        stop("All contrasts must use the same factor column")
    }
    factor_col <- factor_col[[1]]

    if (!factor_col %in% colnames(meta)) {
        stop(sprintf("Factor column '%s' not found in metadata", factor_col))
    }

    # Align metadata to expression matrix columns
    sample_col <- de_cfg$sample_col %||% de_cfg$id_columns$sample_col %||% "SampleID"
    if (!sample_col %in% colnames(meta)) {
        if (!is.null(rownames(meta)) && !any(rownames(meta) == "")) {
            meta[[sample_col]] <- rownames(meta)
        } else {
            stop(sprintf("Sample column '%s' not found in metadata", sample_col))
        }
    }

    # Match metadata rows to expression columns
    meta <- meta[match(colnames(expr), meta[[sample_col]]), , drop = FALSE]

    meta[[factor_col]] <- factor(meta[[factor_col]])
    orig_levels <- levels(meta[[factor_col]])
    safe_levels <- make.names(orig_levels)
    levels(meta[[factor_col]]) <- safe_levels

    message("[run_limma_rna_de] Using limma for preprocessed data")

    batch_cols <- if (isTRUE(batch_cfg$enabled)) batch_cfg$batch_cols else character(0)
    if (length(batch_cols) > 0) {
        meta <- prepare_rna_batch_design(meta, colnames(expr), sample_col, factor_col, batch_cols)
        design <- build_rna_limma_design(meta[[factor_col]], meta, batch_cols)
        design_formula <- paste("~ 0 +", factor_col, "+", paste(batch_cols, collapse = " + "))
        message(sprintf("[run_limma_rna_de] Batch in the DE model: design %s", design_formula))
    } else {
        design <- stats::model.matrix(stats::as.formula(paste0("~ 0 + ", factor_col)), data = meta)
        colnames(design) <- safe_levels
        design_formula <- paste("~ 0 +", factor_col)
    }

    # Build contrast formulas
    safe_num <- make.names(contrasts_df$Numerator)
    safe_den <- make.names(contrasts_df$Denominator)
    contrast_formulas <- setNames(
        paste(safe_num, safe_den, sep = " - "),
        contrasts_df$Contrast_name
    )

    contrast_matrix <- limma::makeContrasts(contrasts = contrast_formulas, levels = design)
    colnames(contrast_matrix) <- names(contrast_formulas)

    fit <- limma::lmFit(expr, design)
    fit2 <- limma::eBayes(limma::contrasts.fit(fit, contrast_matrix))

    # Extract per-contrast tables with DESeq2-compatible column names
    tables <- list()
    for (cn in colnames(contrast_matrix)) {
        de <- limma::topTable(fit2, coef = cn, adjust.method = "BH",
                              sort.by = "none", number = Inf)

        tab <- data.frame(
            baseMean       = de$AveExpr,
            log2FoldChange = de$logFC,
            lfcSE          = NA_real_,
            stat           = de$t,
            pvalue         = de$P.Value,
            padj           = de$adj.P.Val,
            FeatureID      = rownames(de),
            stringsAsFactors = FALSE
        )
        rownames(tab) <- rownames(de)

        tables[[cn]] <- tab
    }

    list(
        dds    = NULL,
        tables = tables,
        design = rna_de_design_record("limma", NA_character_, design_formula,
                                      batch_cols, design)
    )
}


#' Load pre-computed RNA-seq DE tables from config$modes$rna$files$de_table
#'
#' Reads CSV files and maps columns to the standard RNA DE contract
#' (same structure as run_deseq2_de / run_limma_rna_de).
#'
#' @param config Full pipeline config.
#' @param contrasts_df Optional contrasts data frame (with Contrast_name column).
#'   When provided, contrast names from this table are used instead of filenames.
#' @return List with 'dds' (NULL), 'tables' (named list of DE data frames) and
#'   'contrasts': \code{contrasts_df} when its names labelled the tables, NULL
#'   when the labels came from the file names instead.
load_precomputed_rna_de <- function(config, contrasts_df = NULL) {
    cfg <- config$modes$rna

    de_files <- cfg$files$de_table
    if (is.list(de_files)) de_files <- unlist(de_files)

    # Which contrast each output table is for, and which file it comes from.
    # Two input shapes are supported, and they need different pairings:
    #
    #   one file per contrast -- one label per file, paired by position;
    #   one wide summary file -- our own Datasets/*_summary exports, holding
    #     every contrast in one table with the statistics suffixed by contrast
    #     name. There the labels come from the contrasts, not from the file,
    #     and the file is read once and split.
    #
    # Pairing the wide shape by position used to fall through to the filename,
    # which then matched no contrast in the table at all.
    req_labels <- if (!is.null(contrasts_df) &&
                      "Contrast_name" %in% colnames(contrasts_df)) {
        as.character(contrasts_df$Contrast_name)
    } else {
        character(0)
    }

    labels_from_file <- FALSE
    if (length(req_labels) == length(de_files)) {
        contrast_labels <- req_labels
        file_of <- seq_along(de_files)
    } else if (length(de_files) == 1L && length(req_labels) > 1L) {
        contrast_labels <- req_labels
        file_of <- rep(1L, length(req_labels))
    } else {
        # Fallback: derive from file names
        contrast_labels <- vapply(de_files, function(f) {
            bn <- tools::file_path_sans_ext(basename(f))
            sub("^de_", "", bn)
        }, character(1), USE.NAMES = FALSE)
        file_of <- seq_along(de_files)
        labels_from_file <- TRUE
    }

    tables <- list()
    raw <- NULL
    abs_path <- NA_character_
    last_fi <- NA_integer_
    for (i in seq_along(contrast_labels)) {
        fi <- file_of[i]
        # Read each file once: the wide shape asks for several contrasts out of
        # the same table.
        if (!identical(fi, last_fi)) {
            abs_path <- resolve_raw_path(config, de_files[fi])
            if (!file.exists(abs_path)) {
                stop("Pre-computed RNA DE table not found: ", abs_path)
            }
            raw <- read_table_auto(abs_path)
            last_fi <- fi
        }

        cn <- colnames(raw)
        label <- contrast_labels[i]

        # A wide summary names its contrasts only in its column suffixes, and
        # the pre-computed branch of mod_rnaseq_de() returns before the
        # auto_generate_contrasts() fallback -- so with no contrasts file there
        # is nothing here that could say which of them was wanted. The filename
        # is not an answer: it names the export, not a contrast. Refused
        # explicitly, because the alternative error further down blames the
        # contrast naming and sends the reader to fix the wrong thing.
        if (labels_from_file) {
            held <- unique(.de_summary_candidates(
                cn, c("log2FC", "log2FoldChange", "logFC"))$contrast)
            if (length(held) > 1) {
                stop("Pre-computed RNA DE table holds several contrasts (",
                     paste(held, collapse = ", "), "): ", abs_path,
                     "\n  Point modes.rna.files.contrasts at a contrasts table ",
                     "naming the ones to load. They cannot be inferred from the ",
                     "file name, and this branch does not auto-generate them.")
            }
        }

        # Feature IDs: try named columns first, then unnamed first column.
        # "Gene" is what our own Datasets/deseq2_summary_p0.05.tsv export uses.
        id_col <- cn[cn %in% c("FeatureID", "gene_id", "feature_id", "GeneID",
                               "Gene")][1]
        if (is.na(id_col)) {
            # Unnamed first column (readr: "...1", base R: "X", "V1")
            id_col_idx <- match(TRUE, cn %in% c("...1", "", "X", "V1"))
            feat_ids <- if (!is.na(id_col_idx)) {
                as.character(raw[[id_col_idx]])
            } else {
                rownames(raw)
            }
        } else {
            feat_ids <- as.character(raw[[id_col]])
        }

        # log2FoldChange. resolve_de_summary_col() also accepts the
        # contrast-suffixed form our own summary exports use (log2FC.<contrast>).
        lfc_col <- resolve_de_summary_col(
            cn,
            bare = c("log2FoldChange", "logFC", "log2FC", "log2(FC)", "log2.FC."),
            prefixes = c("log2FC", "log2FoldChange", "logFC"),
            contrast_label = label
        )
        if (is.na(lfc_col)) {
            # Carrying NA forward made a mis-pointed config look exactly like a
            # run with no differential expression at all.
            stop("Pre-computed RNA DE table has no recognisable log2 fold-change ",
                 "column: ", abs_path, "\n  columns: ", paste(cn, collapse = ", "))
        }
        lfc_vals <- as.numeric(raw[[lfc_col]])

        # pvalue
        pval_col <- resolve_de_summary_col(
            cn,
            bare = c("pvalue", "P.Value", "PValue", "p.value", "raw.pval"),
            prefixes = c("pvalue", "P.Value"),
            contrast_label = label
        )
        pval_vals <- if (!is.na(pval_col)) as.numeric(raw[[pval_col]]) else NA_real_

        # padj
        padj_col <- resolve_de_summary_col(
            cn,
            bare = c("padj", "adj.P.Val", "FDR", "q.value", "p.adjust", "qvalue"),
            prefixes = c("padj", "adj.P.Val", "FDR"),
            contrast_label = label
        )
        padj_vals <- if (!is.na(padj_col)) {
            as.numeric(raw[[padj_col]])
        } else {
            stats::p.adjust(pval_vals, method = "BH")
        }

        # baseMean
        base_col <- cn[cn %in% c("baseMean", "AveExpr", "logCPM")][1]
        base_vals <- if (!is.na(base_col)) as.numeric(raw[[base_col]]) else NA_real_

        # stat -- the preferred ranking source of online preranked enrichment.
        # Our own summary export suffixes it (stat.<contrast>), so a bare-name
        # lookup missed it and left the column NA; .build_fgsea_ranks() then
        # ranked by sign(log2FC) * -log10(p), whose different weights can change
        # the pathway scores obtained from the same DE.
        # When the fold change matched this contrast by name, the statistic
        # must too: the resolver's lone-contrast fallback would otherwise hand
        # this contrast another contrast's stat whenever only one other carries
        # one. That fallback is kept for the case it exists for -- a
        # one-contrast file under another short code, where the fold change
        # took it as well. A statistic present for other contrasts only is a
        # missing ranking source, not a mis-pointed config: fall back, don't
        # abort.
        lfc_by_name <- endsWith(lfc_col, paste0(".", label))
        stat_col <- tryCatch(
            resolve_de_summary_col(
                cn,
                bare = c("stat", "t", "statistic"),
                prefixes = c("stat"),
                contrast_label = label
            ),
            error = function(e) NA_character_
        )
        if (!is.na(stat_col) && lfc_by_name && startsWith(stat_col, "stat.") &&
            !identical(stat_col, paste0("stat.", label))) {
            stat_col <- NA_character_
        }
        stat_vals <- if (!is.na(stat_col)) as.numeric(raw[[stat_col]]) else NA_real_
        # Tested on values, as .build_fgsea_ranks() does: an all-NA column is no
        # more usable than a missing one.
        if (!any(is.finite(stat_vals))) {
            message("  No usable test statistic for ", label, " in ",
                    basename(abs_path),
                    " (column missing or without finite values).")
        }

        tab <- data.frame(
            baseMean       = base_vals,
            log2FoldChange = lfc_vals,
            lfcSE          = NA_real_,
            stat           = stat_vals,
            pvalue         = pval_vals,
            padj           = padj_vals,
            FeatureID      = feat_ids,
            stringsAsFactors = FALSE
        )
        rownames(tab) <- feat_ids

        tables[[contrast_labels[i]]] <- tab
        # de_files[fi], not de_files[i]: in the wide shape several contrasts
        # share one file and i runs past the end of de_files.
        message("  Loaded ", nrow(tab), " features from ", basename(de_files[fi]),
                " (label: ", contrast_labels[i], ")")
    }

    message("RNA DE: loaded ", length(tables), " pre-computed contrast(s)")

    list(
        dds    = NULL,
        tables = tables,
        # The supplied contrast table only when its labels named the tables; on
        # the filename fallback they did not, so it does not describe them.
        contrasts = if (labels_from_file) NULL else contrasts_df
    )
}
