#' Generic DE summary counts builder (internal)
#'
#' Counts up-/down-/total significant features per contrast from a DE
#' statistics data.frame.  Domain-specific wrappers supply the per-omics
#' column-naming conventions via callback arguments.
#'
#' Matching is done by exact column name (constructed from the explicit
#' \code{contrasts} list), never by regex over \code{names(de_stats)}.
#' This is intentional: \code{de_stats} may now carry annotation columns
#' merged in from \code{row_data} via \code{annotate_de_stats()}, and a
#' regex over column names would pick up any user-supplied column matching
#' \code{*_pass} / \code{pass.*} / \code{linearFC.*}.
#'
#' @param de_stats  DE statistics data.frame.
#' @param contrasts Character vector of contrast names to count.  An
#'   empty vector returns \code{NULL}.
#' @param pass_col_for \code{function(contrast_name)} returning the exact
#'   pass-column name for that contrast (e.g. \code{paste0(cn, "_pass")}).
#' @param fc_col_for  \code{function(contrast_name, available_cols)}
#'   returning the exact fold-change column name for that contrast, or
#'   \code{NULL} if none is available.
#' @param is_significant \code{function(x)} returning a logical vector
#'   indicating which rows are significant.  Default: \code{!is.na(x) & x == 1}.
#' @return A \code{data.frame} with columns \code{contrast}, \code{up},
#'   \code{down}, \code{total}; or \code{NULL} when nothing was counted.
#'   If \code{pass_any_contrast} is present in \code{de_stats}, an extra
#'   \code{"any"} row is appended with the total number of features
#'   significant in any contrast (up/down are 0).
#' @keywords internal
build_de_summary_counts_generic <- function(de_stats,
                                            contrasts,
                                            pass_col_for,
                                            fc_col_for,
                                            is_significant = function(x) !is.na(x) & x == 1) {
    if (is.null(de_stats)) return(NULL)
    if (is.null(contrasts) || length(contrasts) == 0) return(NULL)

    de_cols <- names(de_stats)

    summaries <- lapply(contrasts, function(cn) {
        pass_col <- pass_col_for(cn)
        if (is.null(pass_col) || !(pass_col %in% de_cols)) return(NULL)

        fc_col <- fc_col_for(cn, de_cols)
        sig_rows <- is_significant(de_stats[[pass_col]])

        if (!is.null(fc_col) && fc_col %in% de_cols) {
            up   <- sum(sig_rows & de_stats[[fc_col]] > 0, na.rm = TRUE)
            down <- sum(sig_rows & de_stats[[fc_col]] < 0, na.rm = TRUE)
        } else {
            up   <- NA
            down <- NA
        }

        data.frame(
            contrast = cn,
            up       = up,
            down     = down,
            total    = sum(sig_rows, na.rm = TRUE),
            stringsAsFactors = FALSE
        )
    })

    summaries <- Filter(Negate(is.null), summaries)
    if (length(summaries) == 0) return(NULL)

    result <- do.call(rbind, summaries)

    # Append "any" row if pass_any_contrast exists (fixed column name).
    if ("pass_any_contrast" %in% de_cols) {
        any_total <- sum(is_significant(de_stats$pass_any_contrast))
        any_row <- data.frame(
            contrast = "any",
            up       = 0,
            down     = 0,
            total    = any_total,
            stringsAsFactors = FALSE
        )
        result <- rbind(result, any_row)
    }

    result
}


#' Direction of each feature from the pipeline's pass flag: "Up", "Down" or "NS"
#'
#' The row-level counterpart of \code{build_de_summary_counts_generic()}: a
#' feature has a direction only when the pipeline flagged it (\code{pass == 1});
#' the direction is then the sign of its signed fold change. Nothing is
#' compared against a cutoff here, so a report's Direction column and the
#' pipeline's counts cannot disagree.
#'
#' Pass the signed fold change the pipeline stored (e.g. the signed
#' \code{linearFC.<contrast>} of the metabolomics/lipidomics summary, whose
#' magnitude is never below 1, so rounding cannot change its sign), not a log
#' fold change rebuilt from it.
#'
#' @param pass Pass flags, one per feature: 1 (or TRUE) = flagged; 0, FALSE
#'   or NA = not flagged.
#' @param fc   Signed fold change, one per feature; only its sign is read.
#' @return Character vector the length of \code{pass}.
#' @examples
#' de_direction_from_pass(pass = c(1, 1, 0, NA), fc = c(2, -3, 4, 4))
#' # "Up" "Down" "NS" "NS"
de_direction_from_pass <- function(pass, fc) {
    if (is.null(pass) || is.null(fc) || length(pass) != length(fc)) {
        stop("de_direction_from_pass(): needs one pass flag and one fold change per ",
             "feature (got ", length(pass), " flags and ", length(fc), " fold changes). ",
             "Is the contrast's pass.<contrast> or fold-change column missing from the ",
             "DE summary?", call. = FALSE)
    }
    flagged <- !is.na(pass) & pass == 1 & !is.na(fc)
    ifelse(flagged & fc > 0, "Up", ifelse(flagged & fc < 0, "Down", "NS"))
}


#' Merge row_data annotation columns into a DE statistics data.frame
#'
#' Left-joins annotation columns from \code{row_data} onto \code{de_stats} by
#' matching values of \code{id_col_de} to values of \code{id_col_row}.  The row
#' count of \code{de_stats} is preserved.  Columns that already exist in
#' \code{de_stats} are skipped by default, treating the upstream
#' \code{summary_df} as the source of truth (override with
#' \code{on_collision = "overwrite"}).
#'
#' Final column order is: \code{id_col_de} -> annotation columns (in
#' \code{row_data} order, minus \code{id_col_row}) -> remaining \code{de_stats}
#' columns.  When nothing is merged (NULL/empty \code{row_data}, no annotation
#' columns, or all candidates collided under \code{"skip"}), \code{de_stats} is
#' returned unchanged.
#'
#' @param de_stats   data.frame of DE statistics.  Must contain
#'   \code{id_col_de}.
#' @param row_data   data.frame of feature annotations, or \code{NULL}.  Must
#'   contain \code{id_col_row} when non-NULL.
#' @param id_col_de  Join column in \code{de_stats}.  Default
#'   \code{"feature_id"}.
#' @param id_col_row Join column in \code{row_data}.  Default
#'   \code{"feature_id"}.
#' @param on_collision What to do when an annotation column already exists in
#'   \code{de_stats}: \code{"skip"} (default) keeps the existing column;
#'   \code{"overwrite"} replaces it with the \code{row_data} value.
#' @return A data.frame with the same number of rows as \code{de_stats}, with
#'   annotation columns merged in and reordered.
#' @keywords internal
annotate_de_stats <- function(de_stats,
                              row_data,
                              id_col_de    = "feature_id",
                              id_col_row   = "feature_id",
                              on_collision = c("skip", "overwrite")) {
    on_collision <- match.arg(on_collision)

    if (is.null(de_stats)) return(de_stats)
    if (!is.data.frame(de_stats)) {
        stop("annotate_de_stats: de_stats must be a data.frame, got ",
             class(de_stats)[1], call. = FALSE)
    }
    if (!(id_col_de %in% colnames(de_stats))) {
        stop("annotate_de_stats: id_col_de '", id_col_de,
             "' not found in de_stats. Available: ",
             paste(head(colnames(de_stats), 10), collapse = ", "),
             call. = FALSE)
    }

    if (is.null(row_data)) {
        message("annotate_de_stats: row_data is NULL or empty - no annotations merged.")
        return(de_stats)
    }
    if (!is.data.frame(row_data)) {
        stop("annotate_de_stats: row_data must be a data.frame, got ",
             class(row_data)[1], call. = FALSE)
    }
    if (nrow(row_data) == 0) {
        message("annotate_de_stats: row_data is NULL or empty - no annotations merged.")
        return(de_stats)
    }
    if (!(id_col_row %in% colnames(row_data))) {
        stop("annotate_de_stats: id_col_row '", id_col_row,
             "' not found in row_data. Available: ",
             paste(head(colnames(row_data), 10), collapse = ", "),
             call. = FALSE)
    }

    annot_cols <- setdiff(colnames(row_data), id_col_row)
    if (length(annot_cols) == 0) {
        message("annotate_de_stats: row_data has no annotation columns - nothing to merge.")
        return(de_stats)
    }

    row_keys <- as.character(row_data[[id_col_row]])
    nonNA_keys <- row_keys[!is.na(row_keys)]
    if (anyDuplicated(nonNA_keys) > 0) {
        dups <- unique(nonNA_keys[duplicated(nonNA_keys)])
        warning("annotate_de_stats: row_data has ", length(dups),
                " duplicate key(s) in '", id_col_row,
                "'; first match wins. Examples: ",
                paste(head(dups, 5), collapse = ", "), call. = FALSE)
    }

    collisions <- intersect(annot_cols, colnames(de_stats))
    if (length(collisions) > 0 && identical(on_collision, "skip")) {
        message("annotate_de_stats: skipping ", length(collisions),
                " column(s) already present in de_stats: ",
                paste(head(collisions, 10), collapse = ", "))
        annot_cols <- setdiff(annot_cols, collisions)
    }
    if (length(annot_cols) == 0) {
        return(de_stats)
    }

    de_keys <- as.character(de_stats[[id_col_de]])
    idx <- match(de_keys, row_keys)

    match_rate <- if (length(idx) > 0) sum(!is.na(idx)) / length(idx) else 1
    if (match_rate < 0.95) {
        warning(sprintf(
            "annotate_de_stats: low match rate %.1f%% (%d/%d features matched between de_stats$%s and row_data$%s).",
            match_rate * 100, sum(!is.na(idx)), length(idx),
            id_col_de, id_col_row
        ), call. = FALSE)
    }

    annot_block <- row_data[idx, annot_cols, drop = FALSE]
    rownames(annot_block) <- NULL

    if (identical(on_collision, "overwrite") && length(collisions) > 0) {
        de_stats <- de_stats[, setdiff(colnames(de_stats), collisions),
                             drop = FALSE]
    }

    out <- cbind(de_stats, annot_block)

    other <- setdiff(colnames(out), c(id_col_de, annot_cols))
    out[, c(id_col_de, annot_cols, other), drop = FALSE]
}


#' Add the exact log2 fold change of every contrast to a DE summary
#'
#' A DE summary stores each contrast's fold change as a signed linear value
#' rounded to three significant digits (\code{linearFC.<contrast>}). Rounding
#' loses small fold changes: they round to +1 or -1, which converts back to a
#' log2 fold change of 0, so the sign is gone. This adds
#' \code{log2FC.<contrast>}, the unrounded \code{logFC} of that contrast's DE
#' table, matched by \code{feature_id}. Nothing is recomputed: it is the value
#' the significance flags (\code{pass.<contrast>}) were tested against.
#'
#' Shared by the Shiny payloads that hand the app the pipeline's own statistics
#' (lipidomics, metabolomics).
#'
#' @param summary_df DE summary with a \code{feature_id} column, or NULL.
#' @param de_tables  Named list of per-contrast DE tables, each with
#'   \code{feature_id} and \code{logFC}; the names are the contrast labels of
#'   the summary's columns.
#' @return \code{summary_df} with one \code{log2FC.<contrast>} column appended
#'   per DE table, NA where a feature is not in that table; NULL when
#'   \code{summary_df} is NULL.
#' @examples
#' sdf <- data.frame(feature_id = c("F1", "F2"), linearFC.B_vs_A = c(1, -1))
#' tables <- list(B_vs_A = data.frame(feature_id = c("F2", "F1"), logFC = c(-0.004, 0.003)))
#' add_exact_log2fc(sdf, tables)
add_exact_log2fc <- function(summary_df, de_tables) {
    if (is.null(summary_df)) return(NULL)
    ids <- as.character(summary_df$feature_id)
    for (label in names(de_tables)) {
        tbl <- de_tables[[label]]
        summary_df[[paste0("log2FC.", label)]] <- tbl$logFC[match(ids, as.character(tbl$feature_id))]
    }
    summary_df
}
