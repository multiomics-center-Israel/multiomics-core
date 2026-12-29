# R/domain/metabolomics/03_differential.R
#
# Differential expression analysis for metabolomics data.
# Supports limma, Welch t-test, equal-variance t-test, and Wilcoxon rank-sum methods.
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

#' Read a TRUE/FALSE metadata flag column
#'
#' The one reader of the flag columns (\code{is_QC}, \code{is_blank}, the
#' drift-correction QC flag). Logical and numeric values are read as R reads
#' them. Text is read ignoring case and surrounding spaces: "true", "t", "1"
#' are TRUE and "false", "f", "0" are FALSE, so a column holds the same flags
#' whether a spreadsheet exported it as numbers or as text.
#'
#' @param x A flag column (logical, numeric, character or factor).
#' @return Logical vector; NA where the value is missing or is not a flag
#'   (e.g. "yes", "qc").
#' @keywords internal
read_flag <- function(x) {
    if (is.logical(x) || is.numeric(x)) return(as.logical(x))
    v <- tolower(trimws(as.character(x)))
    out <- rep(NA, length(v))
    out[v %in% c("true", "t", "1")]  <- TRUE
    out[v %in% c("false", "f", "0")] <- FALSE
    out
}

#' Is a flag set? (\code{read_flag()} with missing / unreadable -> FALSE)
#'
#' @param x A flag column.
#' @return Logical vector without NA.
#' @keywords internal
isTRUE_vec <- function(x) {
    out <- read_flag(x)
    out[is.na(out)] <- FALSE
    out
}


#' Which samples are biological (not QC, pool or blank)
#'
#' The rule \code{filter_to_biological()} applies, as a mask: a sample is
#' technical when its \code{condition_col} value or sample ID carries a
#' qc/blank/pool token, when \code{is_QC} or \code{is_blank} flags it, or when
#' \code{qc_flag_column} holds such a token. Lipidomics decides "who is
#' tested" here. Metabolomics does not: it names its QC samples explicitly
#' (\code{metab_qc_flag_mask()}) and hands \code{filter_to_biological()} that
#' mask instead.
#'
#' @param meta          data.frame with at least \code{sample_col} and
#'                      \code{condition_col}.
#' @param condition_col Column in meta identifying experimental groups.
#' @param sample_col    Column in meta identifying sample IDs.
#' @param qc_flag_column Optional column in meta whose qc/blank/pool value marks
#'   technical samples (e.g. `qc.qc_flag_column`). NULL disables this check.
#' @return Logical vector, one per row of \code{meta}: TRUE = biological.
#' @keywords internal
is_biological_sample <- function(meta, condition_col, sample_col,
                                 qc_flag_column = NULL) {
  condition_vals <- trimws(as.character(meta[[condition_col]]))
  sample_vals    <- trimws(as.character(meta[[sample_col]]))

  # QC/blank/pool tokens: condition/group values that contain or start with
  # qc/blank/pool, and sample IDs starting QC/Pool.
  qc_token_re <- "(^|_)(qc|blank|blanks|pool|pooled)($|_)|^(qc|pool)"
  is_qc_or_blank_condition <- grepl(qc_token_re, condition_vals, ignore.case = TRUE)
  is_qc_sample             <- grepl("^(qc|pool)", sample_vals, ignore.case = TRUE)

  is_bio <- !(is_qc_or_blank_condition | is_qc_sample)

  if ("is_QC" %in% colnames(meta))
    is_bio <- is_bio & !isTRUE_vec(meta[["is_QC"]])
  if ("is_blank" %in% colnames(meta))
    is_bio <- is_bio & !isTRUE_vec(meta[["is_blank"]])

  # Honor a configured QC-flag column (e.g. qc.qc_flag_column: "treatment"),
  # where technical samples carry a qc/blank/pool value in a column distinct
  # from the DE condition column.
  if (!is.null(qc_flag_column) && qc_flag_column %in% colnames(meta)) {
    flag_vals <- trimws(as.character(meta[[qc_flag_column]]))
    is_bio <- is_bio & !grepl(qc_token_re, flag_vals, ignore.case = TRUE)
  }

  is_bio
}


#' Filter a matrix + metadata to biological samples only
#'
#' Metabolomics passes \code{is_qc}, the explicit mask from
#' \code{metab_qc_flag_mask()}, and exactly those samples are removed. Without
#' it, the samples \code{is_biological_sample()} marks as technical are
#' removed, which is the lipidomics behaviour.
#'
#' @param mat           Numeric matrix (features x samples).
#' @inheritParams is_biological_sample
#' @param label         Character label for log messages.
#' @param is_qc         Logical vector, one element per row of \code{meta} and
#'   computed from that same \code{meta} (TRUE = remove). NULL, the default,
#'   selects the name-based rule; a vector that is all FALSE means "no QC
#'   samples" and removes nothing. When given, \code{qc_flag_column} is ignored.
#' @return list(mat, meta, condition) — filtered matrix, metadata, and factor.
#' @keywords internal
filter_to_biological <- function(mat, meta, condition_col, sample_col,
                                 label = "metabolomics", qc_flag_column = NULL,
                                 is_qc = NULL) {
  if (!is.null(is_qc)) {
    # An explicit mask is the whole answer, even when it is all FALSE: falling
    # through to the name-based rule would drop a biological group that
    # happens to be called "pool_A".
    if (!is.logical(is_qc) || length(is_qc) != nrow(meta) || anyNA(is_qc)) {
      stop(label, ": is_qc must be a logical vector with one non-missing ",
           "element per metadata row (", nrow(meta), "), computed from the ",
           "same metadata that is being filtered.", call. = FALSE)
    }
    is_bio   <- !is_qc
    excluded <- "QC"
  } else {
    is_bio   <- is_biological_sample(meta, condition_col, sample_col, qc_flag_column)
    excluded <- "QC/blank/pool"
  }

  n_excluded <- sum(!is_bio)
  if (n_excluded > 0L) {
    message(sprintf(
      "%s: excluding %d non-biological sample(s) (%s); retaining %d",
      label, n_excluded, excluded, sum(is_bio)
    ))
    # Subset by sample-ID name (character-coerced) so numeric/factor IDs are not
    # interpreted as positional column indices.
    keep_ids <- as.character(meta[[sample_col]])[is_bio]
    mat  <- mat[, keep_ids, drop = FALSE]
    meta <- meta[is_bio, , drop = FALSE]
  }

  list(mat = mat, meta = meta, condition = factor(meta[[condition_col]]))
}


# ---- pre-computed DE loader --------------------------------------------------

#' Load pre-computed metabolomics DE tables from config$files$de_table
#'
#' Reads one table per contrast (CSV or TSV), such as this pipeline's own
#' per-contrast export \code{Datasets/de_<contrast>.tsv} or a MetaboAnalyst
#' volcano table, and builds a summary_df conforming to the DE contract. The
#' contrast label is the file name without its extension and a leading
#' \code{de_}.
#'
#' Each table must carry:
#' \itemize{
#'   \item a feature id column -- a named one (\code{feature_id},
#'     \code{FeatureID}, \code{Feature}, \code{feature}) taking precedence over
#'     an unnamed or index-like first column (\code{...1}, \code{""},
#'     \code{X}, \code{V1}). The ids must be non-missing, non-blank and unique;
#'     they are used as given, never repaired or de-duplicated;
#'   \item a log2 fold-change column (\code{log2(FC)}, \code{log2.FC.},
#'     \code{logFC}, \code{log2FC});
#'   \item a raw p-value column (\code{raw.pval}, \code{P.Value},
#'     \code{pvalue}, \code{PValue}, \code{p.value}).
#' }
#' Anything else stops the run naming the file, rather than loading a table
#' whose statistics would all be NA. The wide \code{de_summary.tsv} shape, with
#' contrast-suffixed columns, is refused for the same reason.
#'
#' An adjusted p-value column (\code{adj.P.Val}, \code{padj}, \code{FDR},
#' \code{adj.pval}, \code{adj.P.Value}, \code{q.value}) is kept as supplied;
#' its method is not inferred from its name. Without one, the adjusted p-value
#' is computed here with Benjamini-Hochberg over the table's features.
#' Significance is re-evaluated under the current config's \code{de} cutoffs.
#'
#' Paths are resolved by \code{resolve_input_path()}: a relative path under
#' \code{paths.raw}, an absolute path as given (so a previous run's export can
#' be named wherever it lives).
#'
#' @param config Full pipeline config.
#' @return List conforming to the DE contract: \code{summary_df},
#'   \code{method} (\code{"precomputed"}), \code{de_tables}, \code{de_model}
#'   (NULL) and \code{padj_provenance} -- one row per contrast with
#'   \code{contrast}, \code{padj_source} (\code{"input"} or
#'   \code{"computed_bh"}) and \code{padj_column} (the input column the
#'   adjusted p-values came from, NA when computed here). \code{contrasts}
#'   and \code{de_input} are NULL: the labels come from file names, and the
#'   tables were not computed from this run's matrices.
load_precomputed_metabolomics_de <- function(config) {
    cfg <- config$modes$metabolomics
    de_cfg <- cfg$de %||% list()

    de_files <- cfg$files$de_table
    if (is.list(de_files)) de_files <- unlist(de_files)

    padj_cutoff <- de_cfg$p_cutoff %||% 0.05
    log2fc_cut  <- de_fc_cutoff(de_cfg, "metabolomics")$log2fc_cutoff
    # Match the computed-DE path (build_de_summary): gate on the adjusted
    # (default) or raw p-value per de$use_adjusted_pval.
    use_adjusted_pval <- isTRUE(de_cfg$use_adjusted_pval %||% TRUE)

    # Derive contrast labels from file names
    contrast_labels <- vapply(de_files, function(f) {
        bn <- tools::file_path_sans_ext(basename(f))
        sub("^de_", "", bn)
    }, character(1), USE.NAMES = FALSE)

    de_tables <- list()
    padj_provenance <- data.frame(contrast = character(0), padj_source = character(0),
                                  padj_column = character(0), stringsAsFactors = FALSE)
    for (i in seq_along(de_files)) {
        # The shared input resolver: a relative path is read under paths.raw,
        # an absolute one as given -- which is how a previous run's export
        # under outputs/ is named.
        abs_path <- resolve_input_path(config, de_files[i])[1]
        if (!file.exists(abs_path)) {
            stop("Pre-computed DE table not found: ", abs_path)
        }

        raw <- read_table_auto(abs_path)
        cn <- colnames(raw)
        refuse <- function(problem) {
            stop("Pre-computed metabolomics DE table ", abs_path, ": ", problem,
                 "\n  Columns: ", paste(cn, collapse = ", "), call. = FALSE)
        }

        # The wide de_summary.tsv suffixes every statistic with its contrast,
        # so none of the bare names below would match and every statistic
        # would load as NA -- a run that looks like it found nothing.
        if (any(grepl("^(linearFC|pvalue|padj)\\.", cn))) {
            refuse(paste0("this looks like a wide DE summary (contrast-suffixed ",
                          "columns such as pvalue.<contrast>), which is not supported ",
                          "here. Point modes.metabolomics.files.de_table at the ",
                          "per-contrast tables (Datasets/de_<contrast>.tsv) instead."))
        }

        # Feature ids. A named column wins over an unnamed one: a table written
        # with row names carries both, and the unnamed one is then just row
        # numbers -- the silent mis-keying this loader must not do.
        id_col_idx <- match(TRUE, cn %in% c("feature_id", "FeatureID", "Feature", "feature"))
        # The unnamed fallback is column 1 only: a later column named X or V1
        # is data, not an index.
        if (is.na(id_col_idx) && length(cn) > 0 && cn[1] %in% c("...1", "", "X", "V1")) {
            id_col_idx <- 1L
        }
        if (is.na(id_col_idx)) {
            refuse(paste0("no feature id column. Expected one named feature_id ",
                          "(or FeatureID, Feature, feature), or an unnamed first column."))
        }
        feat_ids <- as.character(raw[[id_col_idx]])
        id_col_label <- if (nzchar(cn[id_col_idx])) cn[id_col_idx] else "(unnamed)"
        n_na <- sum(is.na(feat_ids))
        if (n_na > 0) {
            refuse(sprintf("%d row(s) have a missing feature id in column '%s'.",
                           n_na, id_col_label))
        }
        n_blank <- sum(!nzchar(trimws(feat_ids)))
        if (n_blank > 0) {
            refuse(sprintf("%d row(s) have an empty feature id in column '%s'.",
                           n_blank, id_col_label))
        }
        dups <- unique(feat_ids[duplicated(feat_ids)])
        if (length(dups) > 0) {
            refuse(sprintf(paste0("%d feature id(s) in column '%s' appear more than ",
                                  "once (e.g. %s); a table with duplicated ids is ",
                                  "ambiguous and is not de-duplicated here."),
                           length(dups), id_col_label,
                           paste(utils::head(dups, 3), collapse = ", ")))
        }

        logfc_col <- cn[cn %in% c("log2(FC)", "log2.FC.", "logFC", "log2FC")][1]
        if (is.na(logfc_col)) {
            refuse("no log2 fold-change column (log2(FC), log2.FC., logFC or log2FC).")
        }
        pval_col <- cn[cn %in% c("raw.pval", "P.Value", "pvalue", "PValue", "p.value")][1]
        if (is.na(pval_col)) {
            refuse("no raw p-value column (raw.pval, P.Value, pvalue, PValue or p.value).")
        }

        tbl <- data.frame(
            feature_id = feat_ids,
            logFC      = as.numeric(raw[[logfc_col]]),
            P.Value    = as.numeric(raw[[pval_col]]),
            stringsAsFactors = FALSE
        )
        tbl$AveExpr <- NA_real_
        # The file's own adjusted p-value where it has one: re-adjusting would
        # quietly differ from the run that produced the table whenever that run
        # tested a different set of features. Its method is not guessed from
        # the column name; provenance records only where it came from.
        padj_col <- cn[cn %in% c("adj.P.Val", "padj", "FDR", "adj.pval",
                                 "adj.P.Value", "q.value")][1]
        tbl$adj.P.Val <- if (!is.na(padj_col)) {
            as.numeric(raw[[padj_col]])
        } else {
            stats::p.adjust(tbl$P.Value, method = "BH")
        }
        padj_provenance <- rbind(padj_provenance, data.frame(
            contrast    = contrast_labels[i],
            padj_source = if (!is.na(padj_col)) "input" else "computed_bh",
            padj_column = padj_col,
            stringsAsFactors = FALSE))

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

        pcol <- if (isTRUE(use_adjusted_pval)) tbl$adj.P.Val[idx] else tbl$P.Value[idx]
        pass <- as.integer(
            !is.na(pcol) &
            pcol < padj_cutoff &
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
        de_model   = NULL,
        padj_provenance = padj_provenance,
        # Imported tables: their labels come from the file names, which say
        # nothing reliable about direction, and no local matrix produced them.
        contrasts  = NULL,
        de_input   = NULL
    )
}


#' Describe where a DE result's adjusted p-values came from
#'
#' One sentence for the Methods text, read off the provenance the DE step
#' recorded rather than assumed: adjusted p-values supplied by pre-computed
#' input tables are not described as Benjamini-Hochberg, because their method
#' is not known here.
#'
#' @param padj_provenance Data frame with a \code{padj_source} column
#'   (\code{"input"} or \code{"computed_bh"}), as the DE step returns it.
#' @return A single sentence, or NULL when there is no provenance to describe
#'   (the Methods text then says nothing about the adjustment method).
#' @examples
#' describe_padj_provenance(data.frame(padj_source = c("input", "computed_bh")))
describe_padj_provenance <- function(padj_provenance) {
    src <- padj_provenance$padj_source
    # An unrecognised or missing source cannot be described truthfully.
    if (is.null(src) || length(src) == 0 ||
        !all(src %in% c("input", "computed_bh"))) return(NULL)
    if (all(src == "computed_bh")) {
        "Adjusted p-values were computed using the Benjamini-Hochberg procedure."
    } else if (all(src == "input")) {
        paste("Adjusted p-values were taken from the precomputed input tables and",
              "were not recomputed by this pipeline.")
    } else {
        paste("Adjusted p-values supplied by the input tables were preserved; where",
              "absent, they were computed using the Benjamini-Hochberg procedure.")
    }
}


# ---- public entry point -----------------------------------------------------

#' Resolve the matrix that metabolomics differential abundance tests
#'
#' The one decision for every consumer that must test what DE tests:
#' \code{run_metabolomics_de()}, and QEA/ssGSEA through
#' \code{.metab_de_matrix_condition()}. It is the normalized, transformed
#' (and, when it ran, drift-corrected) matrix WITHOUT feature scaling. Feature
#' scaling exists for the multivariate views; with it, limma's moderated
#' variances and every fold change would change with a plotting option (#287).
#'
#' There is deliberately no fallback to \code{expr_log}: in metabolomics that
#' matrix carries the transform only, not the sample normalization.
#'
#' @param pre Metabolomics preprocessing list (the \code{metab_pre} target).
#' @return Numeric matrix (features x samples): \code{pre$expr_unscaled}; or
#'   \code{pre$expr_work} when the object has no \code{expr_unscaled} and no
#'   feature scaling was applied, because the two are then the same matrix.
#' @examples
#' pre <- list(expr_work = matrix(1:4, 2), info = list(normalization = list(scaling = "none")))
#' resolve_metab_de_matrix(pre)
resolve_metab_de_matrix <- function(pre) {
    pre[[metab_de_matrix_name(pre)]]
}

#' Name of the matrix metabolomics DE tests
#'
#' The decision behind \code{resolve_metab_de_matrix()}, as a name, so a result
#' can record which matrix it was computed from without deciding it again.
#'
#' @param pre Metabolomics preprocessing list (the \code{metab_pre} target).
#' @return \code{"expr_unscaled"}, or \code{"expr_work"} when the object has no
#'   \code{expr_unscaled} and no feature scaling was applied.
metab_de_matrix_name <- function(pre) {
    if (!is.null(pre$expr_unscaled)) return("expr_unscaled")
    scaling <- tolower(pre$info$normalization$scaling %||% "none")
    if (identical(scaling, "none")) return("expr_work")
    stop(sprintf(paste0(
        "metabolomics DE: the preprocessing object has no 'expr_unscaled' ",
        "matrix and its working matrix is feature-scaled (scaling = '%s'), so ",
        "there is no unscaled matrix to test. Rebuild metab_pre with the current ",
        "pipeline, which adds expr_unscaled. Testing expr_work would make the ",
        "results depend on the scaling, and expr_log has no sample normalization."),
        scaling))
}


#' Whether a metabolomics DE result's AveExpr is on the log2 scale
#'
#' What \code{AveExpr.<contrast>} is, as recorded by the run, so that an MA
#' plot can tell whether \code{2^AveExpr} is an intensity at all. The answer
#' is read from the DE result and the recorded transform; nothing is
#' recomputed.
#'
#' \itemize{
#'   \item \code{TRUE}, confirmed log2:
#'     \itemize{
#'       \item a paired run: \code{metab_de_pairing()} requires the configured
#'         transform to be log2, so the tested matrix is log2;
#'       \item fold changes from \code{expr_filt} (unpaired t-test and
#'         Wilcoxon): AveExpr is \code{log2} of the average of the two group
#'         means, taken by the DE code itself;
#'       \item AveExpr from the tested matrix with the configured transform
#'         \code{"log2"} (the preprocessing default): every normalization then
#'         yields \code{log2(x + pseudocount)}.
#'     }
#'   \item \code{NA}, unknown: AveExpr from the tested matrix with another
#'     configured transform. Some normalizations (\code{tss}, \code{pqn},
#'     \code{eigenms}, \code{eigenms_forced}, \code{bio_factor}) apply log2
#'     whatever the setting, and \code{pre$info} records the configured
#'     transform, not the applied one (issue #569), so the scale cannot be
#'     confirmed either way. Never \code{FALSE} for a matrix that may be log2.
#'   \item \code{NULL}, not applicable: DE did not run, or the tables were
#'     pre-computed (no \code{de_input}; their AveExpr is NA).
#' }
#' \code{FALSE} (confirmed non-log2) is not returned until the applied
#' transform is recorded (#569).
#'
#' @param de_res DE result (\code{run_metabolomics_de()} or the pre-computed
#'   loader), or NULL.
#' @param pre    Metabolomics preprocessing list; its
#'   \code{info$normalization$transform} is read.
#' @return TRUE, NA or NULL, as above.
#' @examples
#' metab_ave_expr_is_log2(
#'   list(summary_df = data.frame(feature_id = "F1"), method = "limma",
#'        de_input = list(matrix = "expr_unscaled", fold_change_from = "expr_unscaled")),
#'   list(info = list(normalization = list(transform = "log10"))))
metab_ave_expr_is_log2 <- function(de_res, pre) {
    if (is.null(de_res) || is.null(de_res$summary_df) || is.null(de_res$de_input)) {
        return(NULL)
    }
    transform <- tolower(pre$info$normalization$transform %||% "log2")
    if (isTRUE(de_res$paired) ||
        identical(de_res$de_input$fold_change_from, "expr_filt") ||
        identical(transform, "log2")) {
        return(TRUE)
    }
    NA
}


#' What a metabolomics DE result's AveExpr is, in words
#'
#' The reader-facing counterpart of \code{metab_ave_expr_is_log2()}: one
#' sentence naming what was averaged, over which samples, on which scale, so
#' that an MA plot can label its axis without rebuilding the rule. Read from
#' the DE result and the recorded transform; nothing is recomputed.
#'
#' @inheritParams metab_ave_expr_is_log2
#' @return Character scalar, or NULL when DE did not run or the tables were
#'   pre-computed.
#' @examples
#' metab_ave_expr_description(
#'   list(summary_df = data.frame(feature_id = "F1"), method = "t_test",
#'        de_input = list(matrix = "expr_unscaled", fold_change_from = "expr_filt")),
#'   list(info = list(normalization = list(transform = "log2"))))
metab_ave_expr_description <- function(de_res, pre) {
    is_log2 <- metab_ave_expr_is_log2(de_res, pre)
    if (is.null(is_log2)) return(NULL)
    if (identical(de_res$de_input$fold_change_from, "expr_filt")) {
        return(paste0(
            "log2 of the average of the two group means of the filtered intensities ",
            "(arithmetic means, the two groups weighted equally, missing values left out), ",
            "before this pipeline's normalization and transform and without a pseudocount."))
    }
    scale <- if (isTRUE(is_log2)) {
        paste0("log2(intensity + pseudocount) after sample normalization, not feature-scaled; ",
               "2^AveExpr is a geometric mean and includes the pseudocount")
    } else {
        paste0("the tested values after sample normalization and the configured transform ('",
               tolower(pre$info$normalization$transform %||% "log2"),
               "'), not feature-scaled; whether they are log2 is not recorded (issue #569)")
    }
    samples <- if (identical(tolower(de_res$method %||% ""), "limma")) {
        "every biological sample in the fit (all groups, so the same value in every contrast)"
    } else if (isTRUE(de_res$paired)) {
        "the subjects with a value in both groups of the contrast"
    } else {
        "the samples of the contrast's two groups"
    }
    paste0("Mean over ", samples, ", missing values left out, of ", scale, ".")
}


#' Run metabolomics differential analysis
#'
#' @param pre    List from preprocess_metabolomics() (pre contract).
#' @param config Full pipeline config.
#' @param contrast_table Structured contrasts (Numerator, Denominator and,
#'   optionally, Contrast_name). When missing or NULL, \code{config$de$contrasts}
#'   is used instead.
#' @return list conforming to the DE contract:
#'   summary_df, method, de_tables (per-contrast list), de_model, and
#'   padj_provenance (every contrast \code{"computed_bh"}; see
#'   \code{load_precomputed_metabolomics_de()} for its shape). For
#'   \code{method = "limma"}, \code{de_model} is the single fit every table was
#'   read from, with one coefficient per contrast, named as \code{de_tables}
#'   is (see \code{fit_metab_limma_contrasts()}); NULL for the other methods.
#'   Also \code{contrasts} (one row per contrast: \code{label}, as
#'   \code{de_tables} is keyed; \code{expression}, "<numerator> -
#'   <denominator>"; \code{condition_column}) and \code{de_input}
#'   (\code{matrix}: the metab_pre matrix tested; \code{samples}: the
#'   biological samples it was restricted to; \code{fold_change_from}: the
#'   matrix the fold changes came from, \code{"expr_filt"} for the non-limma
#'   methods when it is available).
#'
#' With \code{de$paired: true} (\code{metab_de_pairing()}) the paired engines
#' run instead (\code{run_paired_de()}), pairing the biological samples by the
#' subject in \code{de$pairing_col}, and the result adds \code{paired = TRUE}
#' and \code{pairing}: list(column, per_contrast), as lipidomics records it.
#' Fold changes are then within-subject log2 fold changes taken from the
#' tested matrix, never from \code{expr_filt}: for limma the coefficient of the
#' model with the subject as a fixed effect, for the paired t-test and
#' signed-rank test the mean within-pair difference over the subjects with a
#' value in both groups (a feature with only one such subject has a fold
#' change and no p-value). \code{de_model} is NULL: the blocked fit is one model
#' per contrast, not the single model with one coefficient per contrast that
#' \code{de_model} is for an unpaired run. An unpaired run is not affected.
#' \code{pairing} also records \code{model} (the paired limma model of
#' \code{de$pairing_model}, NULL for the paired tests) and \code{correlation}
#' (the within-subject correlation of a \code{"duplicate_correlation"} fit,
#' otherwise NULL).
run_metabolomics_de <- function(pre, config, contrast_table) {
    cfg <- config$modes$metabolomics
    de_cfg <- cfg$de %||% list()

    method <- tolower(de_cfg$method %||% "limma")
    assert_one_of(method, "de$method", c("limma", "t_test", "t_test_equal", "wilcoxon"))
    pairing <- metab_de_pairing(cfg, pre$info$normalization$transform)

    condition_col <- de_cfg$condition_column %||% cfg$effects$color %||% "sample_type"
    sample_col <- cfg$effects$samples %||% "sample_id"

    # Contrast loading: prefer explicit contrast_table argument (from pipeline),
    # fall back to config$de$contrasts for backwards compatibility
    if (!missing(contrast_table) && !is.null(contrast_table)) {
        contrasts <- contrast_table
    } else {
        contrasts <- de_cfg$contrasts
    }
    if (is.null(contrasts) || length(contrasts) == 0) {
        stop("metabolomics DE: contrasts are required (via contrast_table argument or config$de$contrasts).")
    }
    if (is.data.frame(contrasts)) {
        req <- c("Numerator", "Denominator")
        miss <- setdiff(req, colnames(contrasts))
        if (length(miss) > 0) {
            stop("metabolomics DE: contrast_table is missing required column(s): ",
                 paste(miss, collapse = ", "))
        }
        contrast_labels_override <- if ("Contrast_name" %in% colnames(contrasts))
            as.character(contrasts$Contrast_name) else NULL
        contrasts <- paste(as.character(contrasts$Numerator),
                           as.character(contrasts$Denominator),
                           sep = " - ")
    } else {
        contrast_labels_override <- NULL
        if (is.list(contrasts)) contrasts <- unlist(contrasts)
    }

    de_matrix    <- metab_de_matrix_name(pre)
    mat_for_test <- resolve_metab_de_matrix(pre)
    scaling_used <- pre$info$normalization$scaling %||% "none"
    if (!identical(tolower(scaling_used), "none")) {
        message("metabolomics DE: testing the normalized matrix without feature ",
                "scaling; scaling = '", scaling_used, "' applies to the ",
                "multivariate views only")
    }
    meta <- pre$meta
    assert_numeric_matrix(mat_for_test, "metab_expr_for_test")

    # Align metadata to matrix columns
    meta <- meta[match(colnames(mat_for_test), meta[[sample_col]]), , drop = FALSE]

    # Exclude the configured QC samples before DE so the limma fit and its
    # variance estimate use only biological samples. The mask comes from the
    # metadata just aligned to the matrix, so the two cannot be out of order.
    bio          <- filter_to_biological(mat_for_test, meta, condition_col,
                                         sample_col, label = "metabolomics DE",
                                         is_qc = metab_qc_flag_mask(meta, cfg[["qc"]]))
    mat_for_test <- bio$mat
    meta         <- bio$meta
    condition    <- bio$condition

    # Thresholds for significance flags
    padj_cutoff <- de_cfg$p_cutoff %||% 0.05

    log2fc_cut <- de_fc_cutoff(de_cfg, "metabolomics")$log2fc_cutoff

    # Raw filtered matrix for computing log2(FC) from intensity ratios
    # (MetaboAnalyst-compatible: FC = mean_B / mean_A on raw scale). Align it to
    # the biological samples used in the fit, in the same column order, so the
    # two-group idx_A/idx_B (from the filtered condition) index the right columns.
    #
    # SCALE CAVEAT: expr_filt is the pre-transform filtered matrix and is assumed
    # to be on a LINEAR scale. The non-limma methods below compute FC as
    # log2(mean_B / mean_A) on it. When chosen_norm = "none" (an already-processed
    # table fed in directly), that table may already be log-scaled, which would
    # make the linear-ratio FC (and the significance flags derived from it) wrong.
    # limma is unaffected (it derives FC from the model on the log-scale test
    # matrix). Warn so the mismatch is not silent; the full scale-aware fix is
    # tracked separately.
    chosen_norm_de <- tolower(cfg$preprocessing$chosen_norm %||% "")
    # A paired run takes its fold changes from the tested matrix, not expr_filt.
    if (method != "limma" && is.null(pairing) && identical(chosen_norm_de, "none")) {
        warning(sprintf(
            "metabolomics DE: method '%s' with chosen_norm = 'none' computes fold changes as linear-scale ratios log2(mean_B/mean_A) from the raw filtered matrix. If the upstream table is ALREADY log-scaled, these fold changes and their significance flags will be incorrect. Use method 'limma', or supply the table on a linear scale.",
            method
        ))
    }

    mat_raw <- pre$expr_filt
    if (!is.null(mat_raw) && all(colnames(mat_for_test) %in% colnames(mat_raw))) {
        mat_raw <- mat_raw[, colnames(mat_for_test), drop = FALSE]
    } else {
        mat_raw <- NULL  # fall back to FC from the (already aligned) fit matrix
    }

    # The design is built from the metadata but fitted to the matrix, so the two
    # must describe the same samples in the same order. filter_to_biological()
    # only realigns them when it drops a sample.
    if (!identical(as.character(meta[[sample_col]]), colnames(mat_for_test))) {
        stop("metabolomics DE: the sample metadata does not line up with the ",
             "columns of the matrix being tested (column '", sample_col,
             "'). Every matrix column needs exactly one metadata row, in the ",
             "same order; check for sample IDs missing from the metadata.")
    }

    contrast_labels <- if (!is.null(contrast_labels_override)) {
        contrast_labels_override
    } else {
        vapply(contrasts, make_contrast_label, character(1), USE.NAMES = FALSE)
    }
    # de_tables is keyed by label, so a repeated label would silently replace
    # an earlier contrast's results with a later one's.
    dup_labels <- unique(contrast_labels[duplicated(contrast_labels)])
    if (length(dup_labels) > 0) {
        stop("metabolomics DE: contrast name(s) used more than once: ",
             paste(dup_labels, collapse = ", "),
             ". Each contrast needs its own Contrast_name.")
    }

    # Run DE for each contrast
    de_model <- NULL

    if (!is.null(pairing)) {
        if (!pairing$column %in% colnames(meta)) {
            stop("metabolomics DE: de$pairing_col '", pairing$column, "' is not a column ",
                 "of the sample metadata (", paste(colnames(meta), collapse = ", "), ").",
                 call. = FALSE)
        }
        message("metabolomics DE [", method,
                if (!is.null(pairing$model)) paste0(" ", pairing$model), ", paired by '",
                pairing$column, "']: ", paste(contrasts, collapse = "; "))
        # No mat_for_fc: a paired test's fold change is the mean within-pair
        # difference of the tested log2 matrix (metab_de_pairing() requires
        # log2), over the subjects with a value in both groups. The subjects come from the
        # metadata already restricted to the biological samples, so QC samples
        # never need a subject ID.
        paired_res <- run_paired_de(mat_for_test, condition, meta[[pairing$column]],
                                    contrasts, contrast_labels, method,
                                    model = pairing$model %||% "fixed_effect")
        de_tables <- paired_res$de_tables
    } else if (method == "limma") {
        message("metabolomics DE [limma]: ", paste(contrasts, collapse = "; "))
        # One fit for every contrast: the per-contrast tables and the model the
        # Shiny app queries are then the same object, and cannot disagree.
        limma_res <- fit_metab_limma_contrasts(mat_for_test, condition,
                                               contrasts, contrast_labels)
        de_tables <- limma_res$de_tables
        de_model  <- limma_res$fit
    } else {
        de_tables <- list()
        for (i in seq_along(contrasts)) {
            ctr <- contrasts[i]
            message("metabolomics DE [", method, "]: ", ctr)

            de_tables[[contrast_labels[i]]] <- switch(method,
                t_test       = de_t_test(mat_for_test, condition, ctr, mat_for_fc = mat_raw),
                t_test_equal = de_t_test_equal(mat_for_test, condition, ctr, mat_for_fc = mat_raw),
                wilcoxon     = de_wilcoxon(mat_for_test, condition, ctr, mat_for_fc = mat_raw)
            )
        }
    }

    # Build wide summary_df
    # Metabolomics significance defaults to the BH-adjusted p-value; set
    # de$use_adjusted_pval: false to gate on the raw p-value instead.
    use_adj <- isTRUE(de_cfg$use_adjusted_pval %||% TRUE)
    summary_df <- build_de_summary(de_tables, padj_cutoff, log2fc_cut,
                                   use_adjusted_pval = use_adj)

    # summary_df carries feature_id and statistics only. Annotations (Name,
    # original_id, ...) are joined from pre$row_data by feature_id where a
    # table is written or exported; a Name column here would shadow the
    # row_data one in the Shiny payload and the final-results tables.

    message("metabolomics DE complete: ", nrow(summary_df), " features, ",
            sum(summary_df$pass_any_contrast == 1, na.rm = TRUE), " significant")

    out <- list(
        summary_df = summary_df,
        method     = method,
        de_tables  = de_tables,
        de_model   = de_model,
        # Every computed method adjusts with BH per contrast (limma's
        # topTable() default, p.adjust() in de_two_group()).
        padj_provenance = data.frame(contrast = names(de_tables),
                                     padj_source = rep("computed_bh", length(de_tables)),
                                     padj_column = rep(NA_character_, length(de_tables)),
                                     stringsAsFactors = FALSE),
        # What was tested, recorded as it was resolved above: each contrast's
        # expression ("<numerator> - <denominator>") with the label its table
        # is stored under and the condition column it compares levels of.
        contrasts = data.frame(label            = contrast_labels,
                               expression       = unname(contrasts),
                               condition_column = condition_col,
                               stringsAsFactors = FALSE),
        # The matrix the tests ran on (a name in metab_pre) restricted to the
        # biological samples kept by filter_to_biological(). The unpaired
        # non-limma methods take their fold changes from a different matrix --
        # the linear-scale expr_filt, same samples -- when it is available.
        de_input = list(
            matrix           = de_matrix,
            samples          = colnames(mat_for_test),
            fold_change_from = if (method == "limma" || !is.null(pairing) || is.null(mat_raw)) {
                de_matrix
            } else {
                "expr_filt"
            }
        )
    )
    if (!is.null(pairing)) {
        out$paired  <- TRUE
        out$pairing <- list(column = pairing$column, per_contrast = paired_res$per_contrast,
                            model = pairing$model, correlation = paired_res$correlation)
    }
    out
}


# ---- limma -----------------------------------------------------------------

#' Fit one limma model covering every metabolomics contrast
#'
#' A cell-means model (\code{~ 0 + condition}) is fitted once to all the
#' samples given, every contrast is applied to it, and the variances are
#' moderated with \code{eBayes()} at its defaults. Each per-contrast table is
#' \code{topTable()} of one coefficient of that fit, so the tables and the
#' returned model are one object seen two ways.
#'
#' Fitting the contrasts together gives the same statistics as fitting each
#' alone on the same samples: the linear fit and the variance moderation do not
#' depend on which contrasts are asked for, and the Benjamini-Hochberg
#' adjustment is still taken within each contrast, over every feature tested.
#'
#' @param mat       Numeric matrix (features x samples), biological samples only.
#' @param condition Factor of conditions, one per column of \code{mat}, in
#'   column order.
#' @param contrasts Character vector of contrast formulas, e.g. \code{"B - A"}.
#' @param labels    Character vector of contrast names, one per formula, unique.
#'   They name both the returned tables and the coefficients of the fit.
#' @return list(\code{de_tables}, \code{fit}): \code{de_tables} is a list named
#'   by \code{labels} of data.frames with feature_id, logFC, AveExpr,
#'   statistic, P.Value and adj.P.Val, in the row order of \code{mat};
#'   \code{fit} is the \code{MArrayLM} with one coefficient per label.
#' @examples
#' mat <- matrix(c(1, 2, 3, 5, 6, 7, 2, 1, 3, 2, 4, 1), nrow = 2, byrow = TRUE,
#'               dimnames = list(c("f1", "f2"), paste0("s", 1:6)))
#' res <- fit_metab_limma_contrasts(mat, factor(rep(c("A", "B"), each = 3)),
#'                                  "B - A", "B_vs_A")
#' colnames(res$fit$coefficients)
fit_metab_limma_contrasts <- function(mat, condition, contrasts, labels) {
    if (!requireNamespace("limma", quietly = TRUE)) {
        stop("Package 'limma' is required for limma DE.")
    }
    if (length(contrasts) == 0 || length(contrasts) != length(labels)) {
        stop("limma DE: expected one name per contrast, got ", length(contrasts),
             " contrast(s) and ", length(labels), " name(s).")
    }
    if (anyNA(labels) || anyDuplicated(labels) > 0) {
        stop("limma DE: contrast names must be unique and non-missing; they ",
             "name the coefficients of the fitted model.")
    }
    # model.matrix() drops samples with a missing condition, which would leave
    # the design shorter than the matrix it is fitted to.
    if (length(condition) != ncol(mat) || anyNA(condition)) {
        stop("limma DE: every sample (matrix column) needs a non-missing ",
             "condition; got ", ncol(mat), " column(s) and ",
             sum(!is.na(condition)), " condition value(s).")
    }

    design <- stats::model.matrix(~ 0 + condition)
    colnames(design) <- levels(condition)

    fit <- limma::lmFit(mat, design)
    contrast_matrix <- limma::makeContrasts(contrasts = contrasts, levels = design)
    # makeContrasts() names each column by its formula ("B - A"); the rest of
    # the pipeline, and the Shiny app's topTable(coef = ), use the contrast name.
    colnames(contrast_matrix) <- labels
    fit2 <- limma::eBayes(limma::contrasts.fit(fit, contrast_matrix))

    de_tables <- lapply(labels, function(label) {
        tt <- limma::topTable(fit2, coef = label, number = Inf, sort.by = "none")
        data.frame(
            feature_id = rownames(tt),
            logFC      = tt$logFC,
            AveExpr    = tt$AveExpr,
            statistic  = tt$t,
            P.Value    = tt$P.Value,
            adj.P.Val  = tt$adj.P.Val,
            stringsAsFactors = FALSE
        )
    })
    names(de_tables) <- labels

    list(de_tables = de_tables, fit = fit2)
}


#' Run limma on a single contrast
#'
#' @param mat       Numeric matrix (features x samples).
#' @param condition Factor of conditions.
#' @param contrast_str  Character, e.g. "B - A".
#' @param mat_for_fc Optional linear-scale matrix, rows and columns as
#'   \code{mat}. When given, \code{logFC} is log2 of the ratio of its group
#'   means instead of the model coefficient; the test statistics are unaffected.
#' @return data.frame with feature_id, logFC, AveExpr, statistic, P.Value, adj.P.Val
de_limma <- function(mat, condition, contrast_str, mat_for_fc = NULL) {
    if (!requireNamespace("limma", quietly = TRUE)) {
        stop("Package 'limma' is required for limma DE.")
    }

    mat_imp <- mat

    design <- stats::model.matrix(~ 0 + condition)
    colnames(design) <- levels(condition)

    fit <- limma::lmFit(mat_imp, design)
    contrast_matrix <- limma::makeContrasts(contrasts = contrast_str,
                                             levels = design)
    fit2 <- limma::contrasts.fit(fit, contrast_matrix)
    fit2 <- limma::eBayes(fit2)

    tt <- limma::topTable(fit2, number = Inf, sort.by = "none")

    res <- data.frame(
        feature_id = rownames(tt),
        logFC      = tt$logFC,
        AveExpr    = tt$AveExpr,
        statistic  = tt$t,
        P.Value    = tt$P.Value,
        adj.P.Val  = tt$adj.P.Val,
        stringsAsFactors = FALSE
    )

    # Override logFC with log2(FC) from mat_for_fc whenever it is given. This
    # holds even when it is the tested matrix itself (an untransformed fit):
    # the model coefficient is then a difference of linear means, not a log2
    # fold change.
    if (!is.null(mat_for_fc)) {
        groups <- parse_metab_contrast(contrast_str)
        idx_A <- which(condition == groups$denominator)
        idx_B <- which(condition == groups$numerator)
        for (i in seq_len(nrow(mat_for_fc))) {
            mean_A <- mean(mat_for_fc[i, idx_A], na.rm = TRUE)
            mean_B <- mean(mat_for_fc[i, idx_B], na.rm = TRUE)
            if (is.na(mean_A) || mean_A <= 0) mean_A <- 1e-10
            if (is.na(mean_B) || mean_B <= 0) mean_B <- 1e-10
            res$logFC[i] <- log2(mean_B / mean_A)
        }
    }

    attr(res, "fit") <- fit2
    res
}


# ---- nonparametric / parametric two-group test (shared) --------------------

#' Per-feature two-group test (shared logic for t-test and Wilcoxon)
#'
#' @param mat          Numeric matrix (features x samples) for statistical test.
#' @param condition    Factor of conditions.
#' @param contrast_str Character, e.g. "B - A".
#' @param mat_for_fc   Optional pre-scaling matrix for logFC computation.
#' @param test_fn      Function(vals_B, vals_A) returning list(statistic, p.value).
#' @return data.frame with feature_id, logFC, AveExpr, statistic, P.Value, adj.P.Val.
de_two_group <- function(mat, condition, contrast_str, mat_for_fc = NULL, test_fn) {
    groups <- parse_metab_contrast(contrast_str)
    idx_A <- which(condition == groups$denominator)
    idx_B <- which(condition == groups$numerator)

    if (length(idx_A) == 0 || length(idx_B) == 0) {
        stop("No samples for one of the groups in contrast: ", contrast_str)
    }

    res <- data.frame(
        feature_id = rownames(mat),
        logFC      = NA_real_,
        AveExpr    = NA_real_,
        statistic  = NA_real_,
        P.Value    = NA_real_,
        stringsAsFactors = FALSE
    )

    for (i in seq_len(nrow(mat))) {
        # Compute log2(FC) from raw intensities if available
        # (MetaboAnalyst-compatible: FC = mean_B / mean_A, then log2)
        if (!is.null(mat_for_fc)) {
            raw_A <- mat_for_fc[i, idx_A]
            raw_B <- mat_for_fc[i, idx_B]
            mean_A <- mean(raw_A, na.rm = TRUE)
            mean_B <- mean(raw_B, na.rm = TRUE)
            # Avoid division by zero; use small pseudocount
            if (is.na(mean_A) || mean_A <= 0) mean_A <- 1e-10
            if (is.na(mean_B) || mean_B <= 0) mean_B <- 1e-10
            res$logFC[i]   <- log2(mean_B / mean_A)
            res$AveExpr[i] <- log2((mean_A + mean_B) / 2)
        } else {
            # Fallback: difference on the transformed scale
            fc_A <- mat[i, idx_A]
            fc_B <- mat[i, idx_B]
            res$logFC[i]   <- mean(fc_B, na.rm = TRUE) - mean(fc_A, na.rm = TRUE)
            res$AveExpr[i] <- mean(c(fc_A, fc_B), na.rm = TRUE)
        }

        # P-value always from transformed (glog10) data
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
de_t_test <- function(mat, condition, contrast_str, mat_for_fc = NULL) {
    de_two_group(mat, condition, contrast_str, mat_for_fc,
                 test_fn = function(b, a) stats::t.test(b, a, var.equal = FALSE))
}


# ---- equal-variance t-test -------------------------------------------------

#' Run equal-variance (Student's) t-tests per feature on a single contrast
#' (MetaboAnalyst default)
de_t_test_equal <- function(mat, condition, contrast_str, mat_for_fc = NULL) {
    de_two_group(mat, condition, contrast_str, mat_for_fc,
                 test_fn = function(b, a) stats::t.test(b, a, var.equal = TRUE))
}


# ---- wilcoxon --------------------------------------------------------------

#' Run Wilcoxon rank-sum tests per feature on a single contrast
de_wilcoxon <- function(mat, condition, contrast_str, mat_for_fc = NULL) {
    de_two_group(mat, condition, contrast_str, mat_for_fc,
                 test_fn = function(b, a) stats::wilcox.test(b, a, exact = FALSE))
}


# ---- helpers ----------------------------------------------------------------

#' Parse a metabolomics contrast string "B - A" into numerator/denominator
#'
#' Splits on " - " (space-dash-space) so that group names containing hyphens
#' (e.g. "pre-treatment - post-treatment") are handled correctly.
#'
#' @param contrast_str Character, e.g. "post-treatment - pre-treatment".
#' @return list(numerator, denominator)
parse_metab_contrast <- function(contrast_str) {
    parts <- strsplit(contrast_str, " - ", fixed = TRUE)[[1]]
    if (length(parts) != 2) {
        stop("Cannot parse contrast: '", contrast_str,
             "'. Expected format: 'groupB - groupA'")
    }
    list(numerator = trimws(parts[1]), denominator = trimws(parts[2]))
}


#' Create a clean label from a contrast string
#'
#' Converts "post-treatment - pre-treatment" to "post-treatment_vs_pre-treatment".
make_contrast_label <- function(contrast_str) {
    parts <- strsplit(contrast_str, " - ", fixed = TRUE)[[1]]
    paste(trimws(parts), collapse = "_vs_")
}


#' Build wide summary_df from per-contrast DE tables
#'
#' @param de_tables Named list of per-contrast data.frames.
#' @param padj_cutoff Numeric, p-value threshold (applied to the adjusted or raw
#'   p-value depending on \code{use_adjusted_pval}).
#' @param log2fc_cut  Numeric, absolute log2 FC threshold.
#' @param use_adjusted_pval Logical. If \code{TRUE} (default), gate significance
#'   on the BH-adjusted p-value (\code{adj.P.Val}); if \code{FALSE}, on the raw
#'   p-value (\code{P.Value}). The metabolomics pipeline sets this from
#'   \code{de$use_adjusted_pval}; other callers (e.g. lipidomics) keep the
#'   adjusted default.
#' @return Wide data.frame with feature_id + per-contrast columns + pass flags.
build_de_summary <- function(de_tables, padj_cutoff, log2fc_cut,
                             use_adjusted_pval = TRUE) {
    contrast_names <- names(de_tables)
    first <- de_tables[[1]]

    summary_df <- data.frame(
        feature_id = first$feature_id,
        stringsAsFactors = FALSE
    )

    # Name column will be added from row_data after build_de_summary returns

    for (ctr in contrast_names) {
        tbl <- de_tables[[ctr]]

        # Signed linear FC from logFC (consistent with precomputed loader)
        lfc <- tbl$logFC
        linear_fc_signed <- ifelse(lfc >= 0, 2^lfc, -(2^abs(lfc)))

        summary_df[[paste0("linearFC.", ctr)]]   <- signif(linear_fc_signed, 3)
        summary_df[[paste0("AveExpr.", ctr)]]    <- tbl$AveExpr
        summary_df[[paste0("pvalue.", ctr)]]     <- tbl$P.Value
        summary_df[[paste0("padj.", ctr)]]       <- tbl$adj.P.Val

        # Significance flag: BH-adjusted (default) or raw p-value per use_adjusted_pval
        pcol <- if (isTRUE(use_adjusted_pval)) tbl$adj.P.Val else tbl$P.Value
        pass <- as.integer(
            !is.na(pcol) &
            pcol < padj_cutoff &
            abs(tbl$logFC) >= log2fc_cut
        )
        summary_df[[paste0("pass.", ctr)]] <- pass
    }
    

    # Aggregate pass flag across contrasts
    pass_cols <- grep("^pass\\.", colnames(summary_df), value = TRUE)
    summary_df$pass_any_contrast <- as.integer(
        rowSums(summary_df[, pass_cols, drop = FALSE], na.rm = TRUE) > 0
    )

    summary_df
}


#' Extract a per-contrast DE table from summary_df for plotting
#'
#' Returns a data.frame with columns logFC, P.Value, adj.P.Val, AveExpr
#' matching the core plot_volcano / plot_ma signature.
#'
#' @param summary_df Wide DE summary.
#' @param contrast   Contrast label (e.g. "Treatment_vs_Control").
#' @return data.frame suitable for plot_volcano / plot_ma.
extract_contrast_table <- function(summary_df, contrast) {
    # linearFC is signed (a fold-down of 4 is -4), so the sign carries the
    # direction and log2 the magnitude. Taking log2 of abs() only avoids the
    # "NaNs produced" warning ifelse() raised by evaluating log2() on the
    # negative values too. Values are unchanged for every linearFC the
    # pipeline writes (|linearFC| >= 1, or NA).
    linear_fc <- summary_df[[paste0("linearFC.", contrast)]]
    logfc <- sign(linear_fc) * log2(abs(linear_fc))

    data.frame(
        feature_id = summary_df$feature_id,
        logFC      = logfc,
        AveExpr    = summary_df[[paste0("AveExpr.", contrast)]],
        P.Value    = summary_df[[paste0("pvalue.", contrast)]],
        adj.P.Val  = summary_df[[paste0("padj.", contrast)]],
        stringsAsFactors = FALSE
    )
}
