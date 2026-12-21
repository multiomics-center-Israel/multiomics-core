# R/domain/lipidomics/03_differential.R
#
# Differential expression analysis for lipidomics data.
# Reuses the metabolomics DE engine (de_limma, de_t_test, de_wilcoxon,
# build_de_summary, parse_metab_contrast, make_contrast_label,
# extract_contrast_table) but reads from config$modes$lipidomics.


# ---- the significance rule of a run -----------------------------------------

#' The significance thresholds of lipidomics differential analysis
#'
#' The one place the lipidomics \code{de} block is turned into thresholds.
#' \code{run_lipidomics_de()} flags features with these values, and the report,
#' the pipeline summary and the clustering annotations describe the run with
#' the same ones, so a description cannot drift from what was applied.
#'
#' The fold-change cutoff is resolved by \code{de_fc_cutoff()}, the resolver
#' the Excel Cutoffs sheet and the static plots use: \code{linear_fc_cutoff}
#' (recommended) is converted with \code{log2()}; \code{logfc_cutoff}, still
#' accepted, is applied to |log2 fold change| as given and wins when both are
#' set. Whether the
#' p-value cutoff applies to the raw or the Benjamini-Hochberg adjusted p-value
#' is read by \code{de_uses_adjusted_p()}, the resolver the Excel export uses,
#' so the pass flags and the workbook's cutoff sheet cannot disagree about it.
#'
#' @param de_cfg The \code{modes$lipidomics$de} config block (may be NULL).
#' @return list(p_cutoff, log2fc_cutoff, linear_fc_cutoff, use_adjusted_p):
#'   \code{linear_fc_cutoff} is the same cutoff as a linear fold change, for
#'   display (as configured, or \code{2^logfc_cutoff}). A feature
#'   passes when its p-value is below \code{p_cutoff} and its absolute log2
#'   fold change is at least \code{log2fc_cutoff} (see \code{build_de_summary()}).
#' @examples
#' lipid_de_thresholds(list(p_cutoff = 0.01, linear_fc_cutoff = 2))
lipid_de_thresholds <- function(de_cfg) {
    de_cfg <- de_cfg %||% list()
    fc <- de_fc_cutoff(de_cfg, "lipidomics")
    list(p_cutoff         = de_cfg$p_cutoff %||% 0.05,
         log2fc_cutoff    = fc$log2fc_cutoff,
         linear_fc_cutoff = fc$linear_fc_cutoff,
         use_adjusted_p   = de_uses_adjusted_p(de_cfg, "lipidomics"))
}


#' The configured contrasts of a run, under the labels of their DE tables
#'
#' Differential analysis names each contrast's table with
#' \code{make_contrast_label()}; the class analysis and the Shiny payload read
#' the contrasts here, so the three use the same labels.
#'
#' @param cfg The \code{modes$lipidomics} config block.
#' @return data.frame(label, expression, num, den), one row per configured
#'   contrast; zero rows when none is configured.
#' @examples
#' lipid_contrast_table(list(de = list(contrasts = list("B - A"))))
lipid_contrast_table <- function(cfg) {
    expressions <- as.character(unlist(cfg$de$contrasts))
    parsed <- lapply(expressions, parse_metab_contrast)
    data.frame(
        label      = vapply(expressions, make_contrast_label, character(1), USE.NAMES = FALSE),
        expression = expressions,
        num        = vapply(parsed, function(x) x$numerator, character(1)),
        den        = vapply(parsed, function(x) x$denominator, character(1)),
        stringsAsFactors = FALSE)
}


#' The significance rule of a run, as a phrase
#'
#' @param thresholds Result of \code{lipid_de_thresholds()}.
#' @param html Logical; TRUE writes the comparison signs as HTML entities.
#' @return Character scalar, e.g. "Benjamini-Hochberg adjusted p-value < 0.05
#'   and |log2 fold change| >= 0.585 (fold change >= 1.5)".
#' @examples
#' lipid_de_rule_label(lipid_de_thresholds(list()))
lipid_de_rule_label <- function(thresholds, html = FALSE) {
    lt <- if (html) "&lt;" else "<"
    ge <- if (html) "&ge;" else ">="
    sprintf("%s p-value %s %s and |log2 fold change| %s %s (fold change %s %s)",
            if (isTRUE(thresholds$use_adjusted_p)) "Benjamini-Hochberg adjusted" else "raw",
            lt, format(thresholds$p_cutoff),
            ge, format(signif(thresholds$log2fc_cutoff, 3)),
            ge, format(signif(thresholds$linear_fc_cutoff, 3)))
}


#' Direction of each feature in one contrast: "Up", "Down" or "NS"
#'
#' The one definition of direction for the lipidomics report and its counts.
#' A feature has a direction only when the pipeline flagged it
#' (\code{pass.<contrast> == 1}); every other feature is "NS".
#'
#' The direction of a flagged feature is the sign of the signed
#' \code{linearFC.<contrast>} that \code{build_de_summary()} stored: positive
#' is "Up" (higher in the first group of the contrast), negative is "Down".
#' That column is +2^logFC for logFC >= 0 and -2^|logFC| otherwise, so its
#' magnitude is never below 1 and rounding it cannot change its sign. A log
#' fold change of exactly zero is stored as +1 and is therefore "Up"; it can
#' only be flagged when the configured fold-change cutoff is zero.
#'
#' Direction is deliberately not read from a logFC rebuilt out of the rounded
#' \code{linearFC} (\code{extract_contrast_table()}): a small fold change
#' rounds to +1 or -1, both of which rebuild to a log fold change of zero, and
#' the sign is lost.
#'
#' @param summary_df DE summary from \code{run_lipidomics_de()}.
#' @param contrast   Contrast label, as in \code{names(de_res$de_tables)}.
#' @return Character vector, one per row of \code{summary_df}.
#' @examples
#' sdf <- data.frame(feature_id = c("F1", "F2", "F3"),
#'                   linearFC.A_vs_B = c(2, -1, 3), pass.A_vs_B = c(1L, 1L, 0L))
#' lipid_de_direction(sdf, "A_vs_B")
lipid_de_direction <- function(summary_df, contrast) {
    pass_col <- paste0("pass.", contrast)
    fc_col   <- paste0("linearFC.", contrast)
    missing_cols <- setdiff(c(pass_col, fc_col), colnames(summary_df))
    if (length(missing_cols) > 0) {
        stop("lipidomics DE: the DE summary has no column ", paste(missing_cols, collapse = ", "),
             " for contrast '", contrast, "'.", call. = FALSE)
    }
    de_direction_from_pass(summary_df[[pass_col]], summary_df[[fc_col]])
}


#' Count the features differential analysis flagged
#'
#' Reads the pass flags \code{run_lipidomics_de()} wrote
#' (\code{pass.<contrast>}, \code{pass_any_contrast}); no p-value or fold
#' change is compared here. Up and down follow the direction convention of
#' \code{lipid_de_direction()}: the sign of the signed
#' \code{linearFC.<contrast>}, so these counts and the Direction column of the
#' report's tables always agree.
#'
#' A feature counts as tested in a contrast when it has a p-value there
#' (\code{pvalue.<contrast>} not NA). A feature can be in the DE table and
#' still be untested in a contrast, for instance with too few observations or,
#' in a paired run, too few complete pairs, so the count can differ between
#' contrasts and be smaller than the number of rows of \code{summary_df}.
#'
#' @param de_res DE results from \code{mod_lipidomics_de()}.
#' @return NULL when differential analysis did not run (no \code{summary_df}).
#'   Otherwise list(per_contrast, n_unique): \code{per_contrast} a
#'   data.frame(contrast, up, down, total, tested), one row per contrast in the
#'   order of \code{de_res$de_tables}, where \code{tested} is the number of
#'   features with a p-value in that contrast (NA if the summary has no
#'   \code{pvalue.<contrast>} column); \code{n_unique} the number of features
#'   flagged in at least one contrast, each counted once. Zero flagged or zero
#'   tested features give zeros, not NULL.
#' @examples
#' de_res <- list(
#'     de_tables  = list(A_vs_B = NULL),
#'     summary_df = data.frame(feature_id = c("F1", "F2"),
#'                             linearFC.A_vs_B = c(2, -3), pvalue.A_vs_B = c(0.001, NA),
#'                             pass.A_vs_B = c(1L, 0L), pass_any_contrast = c(1L, 0L)))
#' lipid_de_counts(de_res)
lipid_de_counts <- function(de_res) {
    summary_df <- de_res$summary_df
    if (is.null(summary_df)) return(NULL)
    contrasts <- names(de_res$de_tables)
    if (is.null(contrasts)) {
        contrasts <- sub("^pass\\.", "", grep("^pass\\.", colnames(summary_df), value = TRUE))
    }
    # Without pass_any_contrast the counter returns the contrasts only, with no
    # appended "any" row to tell apart from a contrast of that name.
    per_contrast <- build_de_summary_counts_generic(
        summary_df[setdiff(colnames(summary_df), "pass_any_contrast")], contrasts,
        pass_col_for = function(cn) paste0("pass.", cn),
        fc_col_for   = function(cn, cols) paste0("linearFC.", cn))
    if (is.null(per_contrast)) {
        per_contrast <- data.frame(contrast = character(0), up = integer(0),
                                   down = integer(0), total = integer(0),
                                   stringsAsFactors = FALSE)
    }
    rownames(per_contrast) <- NULL
    per_contrast$tested <- vapply(per_contrast$contrast, function(cn) {
        p <- summary_df[[paste0("pvalue.", cn)]]
        if (is.null(p)) NA_integer_ else sum(!is.na(p))
    }, integer(1), USE.NAMES = FALSE)
    any_flag <- summary_df$pass_any_contrast
    list(per_contrast = per_contrast,
         n_unique     = sum(!is.na(any_flag) & any_flag == 1))
}


#' The lipids of the Top DE heatmaps, in display order
#'
#' The heatmaps show the lipids the pipeline flagged
#' (\code{pass_any_contrast == 1}) and nothing else: no p-value or fold change
#' is compared here, so the heatmaps, the result tables and the Excel export
#' cannot disagree about which lipids are DE. Flagged lipids are ranked by
#' their smallest p-value of the configured type over the contrasts in which
#' they were flagged, so a contrast that did not flag a lipid cannot lift it in
#' the ranking. Ties are broken by \code{feature_id}.
#'
#' @param summary_df DE summary from \code{run_lipidomics_de()}.
#' @param use_adjusted_p Logical; rank by the Benjamini-Hochberg adjusted
#'   p-value (\code{padj.<contrast>}) when TRUE, by the raw p-value
#'   (\code{pvalue.<contrast>}) otherwise. Pass the run's
#'   \code{lipid_de_thresholds()$use_adjusted_p}.
#' @return Character vector of feature IDs, most significant first; empty when
#'   no lipid was flagged.
#' @examples
#' sdf <- data.frame(feature_id = c("F1", "F2", "F3"),
#'                   pvalue.A_vs_B = c(0.04, 0.001, 0.01),
#'                   padj.A_vs_B = c(0.04, 0.003, 0.02),
#'                   pass.A_vs_B = c(1L, 0L, 1L), pass_any_contrast = c(1L, 0L, 1L))
#' lipid_de_heatmap_features(sdf, use_adjusted_p = TRUE)
lipid_de_heatmap_features <- function(summary_df, use_adjusted_p) {
    if (!all(c("feature_id", "pass_any_contrast") %in% colnames(summary_df))) {
        stop("lipidomics DE heatmaps: the DE summary needs the columns feature_id and ",
             "pass_any_contrast, which run_lipidomics_de() writes. Rebuild the DE results ",
             "with the current pipeline.", call. = FALSE)
    }
    flagged <- which(!is.na(summary_df$pass_any_contrast) & summary_df$pass_any_contrast == 1)
    if (length(flagged) == 0) return(character(0))

    p_prefix  <- if (isTRUE(use_adjusted_p)) "padj." else "pvalue."
    pass_cols <- grep("^pass\\.", colnames(summary_df), value = TRUE)
    p_cols    <- paste0(p_prefix, sub("^pass\\.", "", pass_cols))
    missing_cols <- setdiff(p_cols, colnames(summary_df))
    if (length(missing_cols) > 0) {
        stop("lipidomics DE heatmaps: the DE summary has no column ",
             paste(missing_cols, collapse = ", "), " to rank the flagged lipids by.",
             call. = FALSE)
    }

    # A p-value counts only in a contrast that flagged the lipid.
    p_mat    <- as.matrix(summary_df[flagged, p_cols, drop = FALSE])
    pass_mat <- as.matrix(summary_df[flagged, pass_cols, drop = FALSE])
    p_mat[is.na(pass_mat) | pass_mat != 1] <- NA
    best_p <- apply(p_mat, 1, function(p) if (all(is.na(p))) NA_real_ else min(p, na.rm = TRUE))

    ids <- as.character(summary_df$feature_id[flagged])
    ids[order(best_p, ids, na.last = TRUE)]
}


# ---- public entry point -----------------------------------------------------

#' Run lipidomics differential analysis
#'
#' Tests the normalized, transformed, unscaled matrix (\code{expr_log}).
#' Fold changes describe the same normalized data, in log2 units whatever the
#' transform:
#' \itemize{
#'   \item limma on a log2 transform: the model's own coefficient (difference of
#'     mean log2 normalized intensity);
#'   \item every other case: log2 of the ratio of group mean normalized
#'     intensities, from \code{expr_norm_lin}.
#' }
#' They are never taken from \code{expr_filt}, which is not sample-normalized
#' and still holds the zeros and NAs the missing-value policy replaces.
#'
#' \code{pre} must hold the samples to test: the pipeline passes
#' \code{lipid_biological_pre()}, so QC pools are not a level of the design.
#'
#' With \code{de$paired: true} the paired engines run instead
#' (\code{run_lipid_paired_de()}), pairing samples by the subject in
#' \code{de$pairing_col}. Fold changes are then within-subject: the limma
#' coefficient of the model with the subject as a fixed effect
#' (\code{"limma_blocked_model"}), or for the paired tests the mean
#' within-subject log2 ratio of normalized intensities over the tested pairs
#' (\code{"paired_expr_norm_lin"}). An unpaired run is not affected.
#'
#' @param pre    List from preprocess_lipidomics() (pre contract).
#' @param config Full pipeline config.
#' @return list conforming to the DE contract:
#'   summary_df, method, de_tables, de_model, plus
#'   \itemize{
#'     \item \code{fold_change_from}: \code{"limma_model"} or
#'       \code{"expr_norm_lin"}; paired: \code{"limma_blocked_model"} or
#'       \code{"paired_expr_norm_lin"}.
#'     \item \code{contrasts}: data.frame(label, expression,
#'       condition_column), one row per contrast as it was tested: the
#'       configured expression ("<numerator> - <denominator>"), the label its
#'       table is stored under in \code{de_tables} (\code{make_contrast_label()})
#'       and the condition column whose levels it compares.
#'     \item \code{de_input}: list(matrix, samples): the name of the
#'       \code{pre} matrix the tests ran on and its column names, i.e. the
#'       samples handed to the model or test. These are the input, not the
#'       observations behind each result: limma fits every input sample
#'       (all groups) for each contrast; the two-group tests of a contrast use
#'       the samples of its two groups; a missing value leaves its sample out
#'       of that lipid's test; and a paired test uses only the complete pairs
#'       of a lipid (\code{pairing$per_contrast} gives the subjects measured in
#'       both groups and the lipids tested).
#'   }
#'   A paired run adds \code{paired = TRUE} and \code{pairing}: list(column,
#'   per_contrast), see \code{run_lipid_paired_de()}.
run_lipidomics_de <- function(pre, config) {
    cfg <- config$modes$lipidomics
    de_cfg <- cfg$de %||% list()

    method <- tolower(de_cfg$method %||% "limma")
    assert_one_of(method, "de$method", c("limma", "t_test", "t_test_equal", "wilcoxon"))

    condition_col <- de_cfg$condition_column %||% cfg$effects$color %||% "sample_type"
    sample_col <- cfg$effects$samples %||% "sample_id"

    contrasts <- de_cfg$contrasts
    if (is.null(contrasts) || length(contrasts) == 0) {
        stop("lipidomics DE: config$modes$lipidomics$de$contrasts is required.")
    }
    if (is.list(contrasts)) contrasts <- unlist(contrasts)

    # The tested matrix is named by the same decision that selects it, so the
    # record cannot name a matrix other than the one tested.
    de_matrix    <- if (!is.null(pre$expr_log)) "expr_log" else "expr_work"
    mat_for_test <- pre[[de_matrix]]
    meta <- pre$meta
    assert_numeric_matrix(mat_for_test, "lipid_expr_for_test")
    # What was tested, recorded as resolved here; the labels are the keys of
    # de_tables below.
    contrast_record <- data.frame(
        label            = vapply(contrasts, make_contrast_label, character(1),
                                  USE.NAMES = FALSE),
        expression       = unname(as.character(contrasts)),
        condition_column = condition_col,
        stringsAsFactors = FALSE)
    de_input <- list(matrix = de_matrix, samples = colnames(mat_for_test))

    meta <- meta[match(colnames(mat_for_test), meta[[sample_col]]), , drop = FALSE]
    condition <- factor(meta[[condition_col]])

    thresholds <- lipid_de_thresholds(de_cfg)

    transform <- tolower(pre$info$normalization$transform %||% "none")
    pairing <- lipid_de_pairing(cfg, transform)
    fc_from_model <- method == "limma" && identical(transform, "log2")
    mat_for_fc <- if (fc_from_model) NULL else pre$expr_norm_lin
    if (!fc_from_model && is.null(mat_for_fc)) {
        stop("lipidomics DE: pre$expr_norm_lin is missing, so fold changes cannot be ",
             "computed on normalized intensities. Rebuild lipid_pre with the ",
             "current preprocess_lipidomics().", call. = FALSE)
    }
    if (!fc_from_model) {
        mat_for_fc <- mat_for_fc[rownames(mat_for_test), colnames(mat_for_test), drop = FALSE]
    }

    if (!is.null(pairing)) {
        if (!pairing$column %in% colnames(meta)) {
            stop("lipidomics DE: de$pairing_col '", pairing$column, "' is not a column of ",
                 "the sample metadata (", paste(colnames(meta), collapse = ", "), ").",
                 call. = FALSE)
        }
        message("lipidomics DE [", method, ", paired by '", pairing$column, "']: ",
                paste(contrasts, collapse = "; "))
        paired_res <- run_lipid_paired_de(mat_for_test, condition, meta[[pairing$column]],
                                          contrasts, method, mat_for_fc = mat_for_fc)
        summary_df <- build_de_summary(paired_res$de_tables, thresholds$p_cutoff,
                                       thresholds$log2fc_cutoff,
                                       use_adjusted_pval = thresholds$use_adjusted_p)
        message("lipidomics DE complete: ", nrow(summary_df), " features, ",
                sum(summary_df$pass_any_contrast == 1, na.rm = TRUE), " significant")
        return(list(
            summary_df = summary_df,
            method     = method,
            de_tables  = paired_res$de_tables,
            de_model   = paired_res$de_model,
            fold_change_from = if (fc_from_model) "limma_blocked_model" else "paired_expr_norm_lin",
            contrasts  = contrast_record,
            de_input   = de_input,
            paired     = TRUE,
            pairing    = list(column = pairing$column, per_contrast = paired_res$per_contrast)
        ))
    }

    de_tables <- list()
    de_model  <- NULL

    for (ctr in contrasts) {
        ctr_label <- make_contrast_label(ctr)
        message("lipidomics DE [", method, "]: ", ctr)

        tbl <- switch(method,
            limma        = de_limma(mat_for_test, condition, ctr, mat_for_fc = mat_for_fc),
            t_test       = de_t_test(mat_for_test, condition, ctr, mat_for_fc = mat_for_fc),
            t_test_equal = de_t_test_equal(mat_for_test, condition, ctr, mat_for_fc = mat_for_fc),
            wilcoxon     = de_wilcoxon(mat_for_test, condition, ctr, mat_for_fc = mat_for_fc)
        )

        if (method == "limma" && is.null(de_model)) {
            de_model <- attr(tbl, "fit")
        }

        de_tables[[ctr_label]] <- tbl
    }

    summary_df <- build_de_summary(de_tables, thresholds$p_cutoff, thresholds$log2fc_cutoff,
                                   use_adjusted_pval = thresholds$use_adjusted_p)

    message("lipidomics DE complete: ", nrow(summary_df), " features, ",
            sum(summary_df$pass_any_contrast == 1, na.rm = TRUE), " significant")

    list(
        summary_df = summary_df,
        method     = method,
        de_tables  = de_tables,
        de_model   = de_model,
        fold_change_from = if (fc_from_model) "limma_model" else "expr_norm_lin",
        contrasts  = contrast_record,
        de_input   = de_input
    )
}
