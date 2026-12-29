# ============================================================
# Shiny Export — Metabolomics
# ============================================================
# This file contains the canonical builder for metabolomics.
# Since metabolomics is newly added to the pipeline, there is
# no legacy builder - only the canonical contract (v2.0).
#
# New code should use build_shiny_payload_metabolomics().
# ============================================================

# The per-contrast keys the app's mummichog contract names. The HTML report's
# section builder also returns `evidence`, which the report renders and the
# module exports; narrowing happens HERE, at the payload boundary only, so the
# app's contract is unaffected by what the report gains.
.METAB_SHINY_MUMMICHOG_KEYS <- c("title", "subtitle", "plot", "table", "slug")

# The explicitly named fields added beside them, in payload order. Each is one
# object of the report section under a name that says what it is; see
# metab_shiny_mummichog_entry().
.METAB_SHINY_MUMMICHOG_ADDED_KEYS <- c("summary_table", "ora_plot", "ora_table",
                                       "gsea_plot", "gsea_table")

# The report's presentation and evidence objects (06t, 06f/06s), appended
# after the ten fields above so those stay exactly as the app knows them.
.METAB_SHINY_MUMMICHOG_REPORT_KEYS <- c(
  "overview_table", "ora_detail_table", "input_counts",
  "evidence_pathway_table", "evidence_ec_table", "evidence_feature_table",
  "evidence_note", "evidence_log2fc_note", "p_cutoff")

# The GSEA Evidence (06w), appended after every field above so those stay
# exactly as the app knows them. Separate from the ORA evidence keys.
.METAB_SHINY_MUMMICHOG_GSEA_EVIDENCE_KEYS <- c(
  "gsea_evidence_pathway_table", "gsea_evidence_ec_table",
  "gsea_evidence_feature_table", "gsea_evidence_note")


#' Make a table safe to write as CSV or Excel
#'
#' A list column cannot be written to a flat file, so each one is collapsed to
#' one string per row. Every other column, and a table with no list column, is
#' returned exactly as given: numeric statistics stay numeric.
#'
#' @param tbl A data.frame, or NULL.
#' @param sep Separator between the elements of one list cell.
#' @return \code{tbl} with its list columns as character vectors; NULL when
#'   \code{tbl} is NULL.
#' @examples
#' tbl <- data.frame(Pathway = c("a", "b"), P.Value = c(0.01, 0.2))
#' tbl$members <- list(c("x", "y"), character(0))
#' flatten_list_columns(tbl)$members   # "x; y" ""
flatten_list_columns <- function(tbl, sep = "; ") {
    if (!is.data.frame(tbl)) return(tbl)
    is_list <- vapply(tbl, is.list, logical(1))
    for (col in names(tbl)[is_list]) {
        tbl[[col]] <- vapply(tbl[[col]], function(cell) {
            paste(as.character(unlist(cell)), collapse = sep)
        }, character(1), USE.NAMES = FALSE)
    }
    tbl
}


#' One contrast's mummichog entry for the Shiny payload
#'
#' Selects from a report section the objects the app reads. Nothing is computed:
#' each field is an object the section already holds, so the app shows what the
#' HTML report shows. The five original fields are passed through unchanged;
#' \code{ora_plot} and \code{ora_table} are the same objects as \code{plot} and
#' \code{table} under names that say which analysis they belong to.
#'
#' @param section One element of \code{build_mummichog_report_sections()}.
#' @return A list with the fields of \code{.METAB_SHINY_MUMMICHOG_KEYS} the
#'   section has, followed by every field of
#'   \code{.METAB_SHINY_MUMMICHOG_ADDED_KEYS}: \code{summary_table} (the
#'   report's Summary, all its columns), \code{ora_plot}, \code{ora_table} (every
#'   ORA row), \code{gsea_plot} and \code{gsea_table} (every GSEA row), then by
#'   every field of \code{.METAB_SHINY_MUMMICHOG_REPORT_KEYS}: the section's
#'   \code{overview}, \code{ora_detail}, \code{input_counts}, its three evidence
#'   tables (every row, whatever a pathway's p-value; the feature table with
#'   the workbook's candidate-name column added), \code{evidence_note},
#'   \code{evidence_log2fc_note} and \code{p_cutoff}, then by every field of
#'   \code{.METAB_SHINY_MUMMICHOG_GSEA_EVIDENCE_KEYS}: the section's three GSEA
#'   Evidence tables (every tested pathway; the feature table with the same
#'   candidate-name column) and \code{gsea_evidence_note}, the reason the GSEA
#'   Evidence was not built. The added fields are always present; a field the
#'   section does not have (no GSEA, no evidence) is NULL.
metab_shiny_mummichog_entry <- function(section) {
    entry <- section[intersect(.METAB_SHINY_MUMMICHOG_KEYS, names(section))]
    # List-style assignment: `entry$gsea_plot <- NULL` would drop the key, and
    # the app tells "no GSEA" from a NULL value, not from a missing name.
    entry["summary_table"] <- list(flatten_list_columns(section$summary))
    entry["ora_plot"]      <- list(section$plot)
    entry["ora_table"]     <- list(flatten_list_columns(section$table))
    entry["gsea_plot"]     <- list(section$gsea_plot)
    entry["gsea_table"]    <- list(flatten_list_columns(section$gsea$table))

    # Each feature's candidate names, by the workbook's own helper (06v) and
    # the section's own name map; the helper keys sections by a Contrast
    # column, so one is lent to it and dropped again.
    with_names <- function(features) {
        if (!is.data.frame(features)) return(features)
        features$Contrast <- rep("section", nrow(features))
        features <- .mmc_add_candidate_names(features, list(section = section))
        features$Contrast <- NULL
        features
    }
    ev <- section$evidence
    features <- with_names(ev$feature_table)
    entry["overview_table"]         <- list(flatten_list_columns(section$overview))
    entry["ora_detail_table"]       <- list(flatten_list_columns(section$ora_detail))
    entry["input_counts"]           <- list(flatten_list_columns(section$input_counts))
    entry["evidence_pathway_table"] <- list(flatten_list_columns(ev$pathway_summary))
    entry["evidence_ec_table"]      <- list(flatten_list_columns(ev$ec_table))
    entry["evidence_feature_table"] <- list(flatten_list_columns(features))
    entry["evidence_note"]          <- list(section$evidence_note)
    entry["evidence_log2fc_note"]   <- list(section$evidence_log2fc_note)
    entry["p_cutoff"]               <- list(section$p_cutoff)

    gev <- section$gsea_evidence
    entry["gsea_evidence_pathway_table"] <- list(flatten_list_columns(gev$pathway_summary))
    entry["gsea_evidence_ec_table"]      <- list(flatten_list_columns(gev$ec_table))
    entry["gsea_evidence_feature_table"] <- list(flatten_list_columns(
        with_names(gev$feature_table)))
    entry["gsea_evidence_note"]          <- list(section$gsea_evidence_note)
    entry
}


# ============================================================
# CANONICAL BUILDER (v2.0)
# ============================================================

#' Build canonical Shiny payload for Metabolomics
#'
#' Creates a Shiny payload conforming to the canonical contract (v2.0).
#' Every canonical key is guaranteed to exist (NULL if not applicable).
#'
#' @param pre Preprocessing results (from preprocess_metabolomics)
#' @param de_res DE results (from metabolomics DE analysis). Can be NULL if DE was skipped.
#' @param inputs Input list (contrasts, metadata, etc.)
#' @param config Full config object
#' @param pca_res Optional: pre-computed PCA results
#' @param clustering_res Optional: pre-computed clustering results
#' @param rf_res Optional: random forest results (from feature_sel_res$rf)
#' @param plsda_res Optional: PLS-DA results (from feature_sel_res$plsda)
#' @param enrichment_res Optional: enrichment results (from mod_metabolomics_enrichment)
#' @param annot Optional: external annotation data.frame
#' @param mummichog_pathways Optional: per-contrast mummichog pathway tables
#'   (`metab_mummichog_report_pathways`). Used only when `mummichog_sections`
#'   is NULL: the sections are then built here from the pathway tables alone,
#'   which gives the ORA plot and table but no GSEA.
#' @param mummichog_sections Optional: the per-contrast report sections
#'   (`metab_mummichog_sections`), the objects the HTML report renders. Becomes
#'   `payload$mummichog`, one entry per contrast shaped by
#'   `metab_shiny_mummichog_entry()`; NULL when mummichog did not run.
#' @param mummichog_files Optional: the paths the mummichog exports target
#'   wrote (`metab_mummichog_exports`; NULL when mummichog is disabled). The
#'   all-contrast workbook among them becomes `payload$mummichog_results_xlsx`,
#'   its exact bytes; NULL when this run wrote no workbook.
#'
#' @return A named list containing every canonical key (NULL where not applicable),
#'   plus omics-specific extension keys (and legacy keys when
#'   \code{include_legacy} is TRUE).
#'
#' @export
build_shiny_payload_metabolomics <- function(
    pre,
    de_res = NULL,
    inputs,
    config,
    pca_res = NULL,
    clustering_res = NULL,
    rf_res = NULL,
    plsda_res = NULL,
    enrichment_res = NULL,
    annot = NULL,
    include_legacy = TRUE,
    xlsx_files = NULL,
    out_dir = NULL,
    mummichog_pathways = NULL,
    mummichog_sections = NULL,
    mummichog_files = NULL
) {
    # ============================================================
    # Initialize canonical payload structure
    # ============================================================
    payload <- init_shiny_payload("metabolomics")

    # ============================================================
    # Extract config shortcuts
    # ============================================================
    modes <- config$modes %||% list()
    metab_cfg <- modes$metabolomics %||% list()
    de_cfg <- metab_cfg$de %||% list()
    norm_cfg <- metab_cfg$preprocessing %||% list()
    preprocessing_cfg <- metab_cfg$preprocessing %||% list()
    effects_cfg <- metab_cfg$effects %||% list()

    # ============================================================
    # METADATA
    # ============================================================

    # sample_meta: Sample metadata with rownames as sample IDs
    payload$sample_meta <- pre$meta
    if (!is.null(payload$sample_meta)) {
        sample_col <- effects_cfg$samples %||% "sample_id"
        if (sample_col %in% colnames(payload$sample_meta)) {
            rownames(payload$sample_meta) <- as.character(payload$sample_meta[[sample_col]])
        }
    }

    # contrasts: Contrast definitions
    payload["contrasts"] <- list(inputs$contrasts)

    # feature_annot: Feature annotations (metabolite names, m/z, RT, etc.).
    # An explicit `annot` arg overrides; otherwise derive from pre$row_data via
    # the shared helper (feature_id -> rownames) so future annotation columns
    # flow through automatically.
    payload["feature_annot"] <- list(if (!is.null(annot)) {
        annot
    } else {
        build_feature_annot(pre$row_data, "feature_id")
    })

    # ============================================================
    # EXPRESSION DATA
    # ============================================================

    # expr_raw: Filtered expression (before normalization, may have NAs)
    payload$expr_raw <- pre$expr_filt

    # expr_norm: Normalized expression (NO NAs allowed)
    # In metabolomics, expr_work is the normalized matrix
    payload$expr_norm <- pre$expr_work

    # expr_long: Long-format expression with metadata
    payload["expr_long"] <- list(build_expr_long(payload$expr_norm, payload$sample_meta))

    # Handle NAs in expr_norm if present (warn but don't fail)
    if (!is.null(payload$expr_norm) && anyNA(payload$expr_norm)) {
        na_count <- sum(is.na(payload$expr_norm))
        warning(
            "metabolomics expr_norm contains ", na_count, " NA values. ",
            "Consider tightening upstream missingness filtering or imputation. ",
            "Replacing NAs with row medians for contract compliance."
        )
        # Replace NAs with row medians as fallback
        for (i in seq_len(nrow(payload$expr_norm))) {
            row_i <- payload$expr_norm[i, ]
            na_mask <- is.na(row_i)
            if (any(na_mask)) {
                row_median <- median(row_i, na.rm = TRUE)
                if (is.na(row_median)) row_median <- 0
                payload$expr_norm[i, na_mask] <- row_median
            }
        }
    }

    # ============================================================
    # QC/PCA
    # ============================================================

    if (!is.null(pca_res)) {
        # Handle nested structure (objects list) or flat structure
        pca_objects <- pca_res$objects %||% pca_res

        # pca_object: prcomp result
        payload["pca_object"] <- list(pca_objects$norm_log_counts_pca %||%
                                      pca_objects$pca_object %||%
                                      pca_objects$pca)

        # pca_scores: PCA scores data.frame with metadata
        payload["pca_scores"] <- list(pca_objects$pca_scores)


        # pca_3d: 3D PCA plotly widget
        payload["pca_3d"] <- list(pca_res$plots$pca_3d)
        
        # QC plot
        payload["imp_hist_samp"] <- list(pca_res$plots$imputation_hist)
        payload$samples_hm_w_qc <- pca_res$plots$dist_heatmap %||% NULL
        payload["samples_hm"] <- list(pca_res$plots$dist_heatmap_noQC)
    }
    # Extension key: the without- and with-QC views (metab_qc_views()). Set
    # with list() so a NULL value keeps the key; the canonical keys above are
    # left as they were.
    payload["qc_views"] <- list(pca_res$objects$qc_views)

    # ============================================================
    # DE RESULTS
    # Note: Keys already initialized to NULL by init_shiny_payload()
    # Do NOT use payload$key <- NULL here as it REMOVES the key!
    # ============================================================

    if (!is.null(de_res)) {
        # de_model: Statistical model object (limma fit, etc.)
        de_model_val <- de_res$de_model %||% de_res$fit
        if (!is.null(de_model_val)) payload$de_model <- de_model_val

        # de_stats: Full DE statistics table
        # With the exact log2 fold change of every contrast (log2FC.<contrast>),
        # which the rounded linearFC.<contrast> cannot give back.
        de_stats_val <- if (!is.null(de_res$summary_df)) {
            add_exact_log2fc(de_res$summary_df, de_res$de_tables)
        } else {
            de_res$de_table
        }
        if (!is.null(de_stats_val)) payload$de_stats <- de_stats_val

        # Ensure feature_id column exists
        if (!is.null(payload$de_stats)) {
            possible_id_cols <- c("feature_id", "FeatureID", "metabolite", "compound", "name")
            found_col <- intersect(possible_id_cols, names(payload$de_stats))[1]

            if (!is.na(found_col) && !"feature_id" %in% names(payload$de_stats)) {
                payload$de_stats$feature_id <- payload$de_stats[[found_col]]
            }

            # Merge row_data annotation columns into de_stats (additive, skip on collision)
            payload$de_stats <- annotate_de_stats(
                payload$de_stats,
                pre$row_data,
                id_col_de  = "feature_id",
                id_col_row = "feature_id"
            )
        }

        # de_sig_stats: Subset of de_stats for significant features
        if (!is.null(payload$de_stats) && "pass_any_contrast" %in% colnames(payload$de_stats)) {
            payload$de_sig_stats <- payload$de_stats[
                !is.na(payload$de_stats$pass_any_contrast) &
                payload$de_stats$pass_any_contrast == 1, ,
                drop = FALSE
            ]
        }

        # de_expr_norm: Expression matrix subset to significant features
        if (!is.null(payload$expr_norm) && !is.null(payload$de_sig_stats) && nrow(payload$de_sig_stats) > 0) {
            sig_ids <- payload$de_sig_stats$feature_id %||%
                       payload$de_sig_stats$FeatureID %||%
                       payload$de_sig_stats$metabolite

            if (!is.null(sig_ids) && length(sig_ids) > 0) {
                matched_ids <- intersect(sig_ids, rownames(payload$expr_norm))
                if (length(matched_ids) > 0) {
                    payload$de_expr_norm <- payload$expr_norm[matched_ids, , drop = FALSE]
                }
            }
        }

        # de_summary: Per-contrast summary counts
        if (!is.null(payload$de_stats)) {
            contrasts_vec <- if (!is.null(inputs$contrasts) &&
                                 "Contrast_name" %in% colnames(inputs$contrasts)) {
                as.character(inputs$contrasts$Contrast_name)
            } else {
                character(0)
            }
            payload["de_summary"] <- list(build_de_summary_counts_metabolomics(
                payload$de_stats,
                contrasts = contrasts_vec,
                out_dir   = out_dir
            ))
        }

        # de_final_table: clean DE table with the same rows and stat columns as the
        # DE-only Final_results workbook, as a plain data.frame rather than the
        # sheet layout. Built from the same final-results builder the workbook
        # uses (summary_df, not the annotated de_stats), then filtered like the
        # RNA-seq payload: DE rows only, cutoff/pass helper columns dropped,
        # clustering order + z-scores appended.
        if (!is.null(de_res$summary_df)) {
            final_results <- tryCatch(
                build_final_results_metabolomics(
                    pre             = pre,
                    summary_df      = de_res$summary_df,
                    contrast_labels = names(de_res$de_tables),
                    row_data        = pre$row_data,
                    feature_id_col  = "feature_id",
                    cv_contrasts_df = inputs$contrasts,
                    config          = config
                ),
                error = function(e) {
                    warning("[shiny_export] de_final_table: ", conditionMessage(e))
                    NULL
                }
            )
            if (!is.null(final_results) && "pass_any_contrast" %in% names(final_results)) {
                is_de <- !is.na(final_results$pass_any_contrast) & final_results$pass_any_contrast == 1
                de_df <- final_results[is_de, , drop = FALSE]
                de_df <- de_df[, !startsWith(names(de_df), "manual_cutoffs") & names(de_df) != "pass_any_contrast", drop = FALSE]

                excel_ord <- clustering_res$excel_order %||% NULL
                if (!is.null(excel_ord) && !is.null(excel_ord$ordered_ids)) {
                    de_df$order <- match(de_df$feature_id, excel_ord$ordered_ids)
                    if (!is.null(excel_ord$zscore_mat)) {
                        zmat <- excel_ord$zscore_mat
                        idx <- match(de_df$feature_id, rownames(zmat))
                        de_df <- cbind(de_df, zmat[idx, , drop = FALSE])
                    }
                }

                payload$de_final_table <- de_df
            }
        }
    }

    # ============================================================
    # Embedded xlsx bytes (all_final_xlsx, de_final_xlsx, mummichog_results_xlsx)
    # ============================================================
    payload <- attach_final_results_xlsx_bytes(payload, xlsx_files)

    # The mummichog workbook exactly as the exports target wrote it (06v). Taken
    # only from that target's tracked paths, so a workbook a disabled run left
    # on disk is never embedded. List-style assignment keeps the key when NULL.
    payload["mummichog_results_xlsx"] <- list(read_xlsx_bytes(
        mummichog_files, utils::glob2rx(.MMC_WORKBOOK_FILE),
        "mummichog_results_xlsx"))

    # ============================================================
    # CLUSTERING
    # Note: Keys already initialized to NULL by init_shiny_payload()
    # Do NOT use payload$key <- NULL here as it REMOVES the key!
    # ============================================================

    if (!is.null(clustering_res)) {
        src <- if (!is.null(clustering_res$objects)) clustering_res$objects else clustering_res

        val <- src$clusters %||% src$New_clusters
        if (!is.null(val)) payload$clust_partition <- val
        payload["clust_partition_order"] <- list(src$partition_order)
        if (!is.null(src$patterns)) {
            payload$clust_patterns <- src$patterns
            # List-style assignment keeps the key present when the value is NULL.
            payload["clust_patterns_list"] <- list(src$patterns_list)
        }
        val <- src$heatmaps %||% src$heatmaps_by_pattern
        if (!is.null(val)) payload$clust_heatmaps_by_pattern <- val

        # clust_heatmap_partition: Partition clustering heatmap (full pheatmap object)
        if (!is.null(clustering_res$plots$partition_heatmap))
            payload$clust_heatmap_partition <- clustering_res$plots$partition_heatmap

        # clust_heatmap_partition_fig: The actual drawable gtable (print to see the plot)
        if (!is.null(clustering_res$plots$partition_heatmap) && !is.null(clustering_res$plots$partition_heatmap$gtable))
            payload$clust_heatmap_partition_fig <- clustering_res$plots$partition_heatmap$gtable
    }

    # clust_heatmap_hier: Hierarchical clustering (pheatmap + dendrogram)
    # Priority: clustering_res$objects$hm_hier_de (full payload with tree_row, row_order, etc.)
    val <- NULL
    if (!is.null(clustering_res)) {
      # First check objects (where the full payload is stored)
      if (!is.null(clustering_res$objects)) {
        val <- clustering_res$objects$hm_hier_de
      }
      # Fallback to plots if needed
      if (is.null(val) && !is.null(clustering_res$plots)) {
        val <- clustering_res$plots$hm_hier_de %||% clustering_res$plots$p_cluster_hier
      }
    }
    if (!is.null(val)) payload$clust_heatmap_hier <- val
    
    # clust_heatmap_hier_fig: The actual drawable gtable from pheatmap (print to see the plot)
    if (!is.null(val) && !is.null(val$pheatmap) && !is.null(val$pheatmap$gtable))
      payload$clust_heatmap_hier_fig <- val$pheatmap$gtable

    # ============================================================
    # CONFIGURATION
    # ============================================================

    # Canonical key names (overwrite init_shiny_payload defaults)
    payload$padj_cutoff <- de_cfg$padj_cutoff %||% de_cfg$p_cutoff %||% 0.05

    # Same keys as before; the values follow the DE step's resolver.
    fc_cut <- de_fc_cutoff(de_cfg, "metabolomics")
    payload$log_fc_cutoff <- fc_cut$log2fc_cutoff

    payload$fc_cutoff <- fc_cut$linear_fc_cutoff
    # Build normalization method description. Report the ACTUAL selected sample
    # normalization (chosen_norm) rather than the legacy preprocessing$sample_norm
    # field, which stays at its template default (e.g. "pqn") even when
    # chosen_norm = "none" skips sample normalization.
    norm_method <- paste0(
        preprocessing_cfg$chosen_norm %||% norm_cfg$sample_norm %||% "none",
        "/",
        norm_cfg$transform %||% "none",
        "/",
        norm_cfg$scaling %||% "none"
    )
    payload$norm_method <- norm_method

    # Selected normalization matrix for the metabolomics preprocessing DAG
    # (one of "tss" | "median" | "pqn"; NULL in review mode).
    # List-style assignment preserves the key when the value is NULL —
    # `payload$chosen_norm <- NULL` would remove it from the list.
    payload["chosen_norm"] <- list(preprocessing_cfg$chosen_norm)

    # Group and aesthetic variables (canonical: group, color)
    if (!is.null(effects_cfg$color)) {
        payload$group <- as.character(effects_cfg$color[[1]])
    } else if (!is.null(effects_cfg$group)) {
        payload$group <- as.character(effects_cfg$group[[1]])
    } else {
        payload$group <- "sample_type"
    }

    if (!is.null(effects_cfg$color)) {
        payload$color <- as.character(effects_cfg$color)
    }

    if (!is.null(effects_cfg$shape)) {
        payload$shape <- as.character(effects_cfg$shape)
    }

    # ============================================================
    # MUMMICHOG (metabolomics extension: per-contrast plot + table)
    # ============================================================
    # The pipeline hands over the sections the HTML report renders, so the app
    # receives the report's own objects, GSEA included, and nothing is computed
    # again here. A caller with only the pathway tables still gets the ORA plot
    # and table: the sections are then built from those alone. Either way the
    # entry is narrowed to the fields the app's contract names. NULL when
    # mummichog did not run or no contrast has a result; list-style assignment
    # keeps the key present then.
    if (is.null(mummichog_sections)) {
        mummichog_sections <- build_mummichog_report_sections(mummichog_pathways,
                                                              config)
    }
    mummichog_entries <- lapply(mummichog_sections, metab_shiny_mummichog_entry)
    payload["mummichog"] <- list(
        if (length(mummichog_entries) > 0) mummichog_entries else NULL
    )

    # ============================================================
    # ENRICHMENT BLOCK
    # ============================================================
    # Whenever the run has enrichment results, its ORA and GSEA results are
    # added in the shape the app reads for RNA-seq (`enrichment`), with
    # `enrichment_provenance` beside it. There is no option to set. No existing
    # key is changed, the legacy enrichment_* tables and `mummichog` included.
    # A run without enrichment adds nothing. Results that cannot be encoded
    # correctly are not added either: the payload is still written, with a
    # warning and the reasons on record (see metab_shiny_enrichment_keys()).
    enrichment_keys <- metab_shiny_enrichment_keys(
        enrichment_res,
        expr_features = rownames(payload$expr_norm),
        contrasts     = names(de_res$de_tables),
        config        = config)
    for (key in names(enrichment_keys)) payload[key] <- list(enrichment_keys[[key]])

    # ============================================================
    # ANALYSIS INFO (extension key; field names as lipidomics)
    # ============================================================
    # Which test ran and whether it was paired, read from the DE result, not
    # the config. fold_change_from names the metab_pre matrix the fold changes
    # came from (de_res$de_input). A paired run has no de_model: the blocked
    # fit is one model per contrast, and no single fit stands in for them.
    ran_de <- !is.null(de_res) && !is.null(de_res$summary_df)
    payload$analysis_info <- list(
        de_method            = if (ran_de) de_res$method,
        de_test              = if (ran_de) de_test_name(de_res$method, isTRUE(de_res$paired),
                                                    model = de_res$pairing$model),
        fold_change_from     = if (ran_de) de_res$de_input$fold_change_from,
        paired               = ran_de && isTRUE(de_res$paired),
        pairing_column       = de_res$pairing$column,
        pairing_per_contrast = de_res$pairing$per_contrast,
        # TRUE confirmed log2, NA unknown, NULL not applicable
        # (metab_ave_expr_is_log2(); never FALSE until #569).
        ave_expr_is_log2     = metab_ave_expr_is_log2(de_res, pre),
        ave_expr_description = metab_ave_expr_description(de_res, pre)
    )

    # ============================================================
    # DE RULE (extension key; same structure as lipidomics)
    # ============================================================
    # The rule pass.<contrast> was called with, resolved exactly as
    # run_metabolomics_de() and load_precomputed_metabolomics_de() resolve it:
    # de$p_cutoff (not the padj_cutoff alias the legacy key above also
    # accepts), the fold-change cutoff from the same resolver, and only
    # de$use_adjusted_pval, TRUE when absent and raw for anything but TRUE.
    # de_uses_adjusted_p() is not used: it also reads use_adj and
    # use_adj_for_pass1, which metabolomics DE ignores. NULL, with the key
    # present, when DE did not run.
    payload["de_rule"] <- list(if (ran_de) {
        rule <- list(p_cutoff         = de_cfg$p_cutoff %||% 0.05,
                     log2fc_cutoff    = fc_cut$log2fc_cutoff,
                     linear_fc_cutoff = fc_cut$linear_fc_cutoff,
                     use_adjusted_p   = isTRUE(de_cfg$use_adjusted_pval %||% TRUE))
        # A precomputed table may bring its own adjusted p-values, whose
        # method is not recorded, so the label must not call them BH.
        adjusted_p <- if (any(de_res$padj_provenance$padj_source == "input")) {
            paste("adjusted p-value (as given in the precomputed DE table,",
                  "or Benjamini-Hochberg where it had none)")
        } else {
            "Benjamini-Hochberg adjusted p-value"
        }
        c(rule, list(label = de_rule_label(rule, adjusted_p = adjusted_p)))
    })

    # ============================================================
    # VALIDATION
    # ============================================================

    assert_shiny_payload_contract(payload, strict = FALSE, context = "metabolomics")

    # ============================================================
    # LEGACY ALIASES (optional)
    # ============================================================

    if (isTRUE(include_legacy)) {
        payload <- attach_legacy_aliases(payload)

        # Metabolomics-specific legacy keys
        payload$metab_raw <- pre$expr_raw %||% NULL
        payload$metab_filt <- pre$expr_filt %||% NULL
        payload$metab_norm <- pre$expr_work %||% NULL

        # Missingness info (useful for metabolomics QC)
        if (!is.null(pre$info) && !is.null(pre$info$missingness)) {
            payload$missingness <- pre$info$missingness
        }

        # Sample map (CD column to sample_id mapping)
        if (!is.null(pre$sample_map)) {
            payload$sample_map <- pre$sample_map
        }

        # Row data (feature annotations) for compatibility
        payload$row_data <- pre$row_data %||% NULL

        # Random forest results
        if (!is.null(rf_res)) {
            payload$rf_importance <- rf_res$importance_df %||% NULL
            payload$rf_method     <- rf_res$method %||% NULL
        }

        # PLS-DA results
        if (!is.null(plsda_res)) {
            payload$plsda_vip_df           <- plsda_res$vip_df %||% NULL
            payload$plsda_explained_variance <- plsda_res$explained_variance %||% NULL
        }

        # Enrichment results
        if (!is.null(enrichment_res)) {
            if (!is.null(enrichment_res$qea)) {
                payload$enrichment_qea <- enrichment_res$qea$table %||% NULL
            }
            if (!is.null(enrichment_res$ssgsea)) {
                payload$enrichment_ssgsea       <- enrichment_res$ssgsea$table %||% NULL
                payload$enrichment_ssgsea_scores <- enrichment_res$ssgsea$scores %||% NULL
            }
            if (!is.null(enrichment_res$ora)) {
                payload$enrichment_ora <- enrichment_res$ora$table %||% NULL
            }
            if (!is.null(enrichment_res$gsea)) {
                payload$enrichment_gsea <- enrichment_res$gsea$table %||% NULL
            }
        }
    }

    # ============================================================
    # SUMMARY
    # ============================================================

    message("Metabolomics payload created successfully")
    message("  - Canonical keys: ", length(get_canonical_keys()))
    message("  - Total keys: ", length(payload))
    message("  - NULL keys: ", sum(sapply(payload, is.null)))
    message("  - Non-NULL keys: ", sum(!sapply(payload, is.null)))

    payload
}


#' Build DE summary counts for Metabolomics
#'
#' Thin wrapper around \code{\link{build_de_summary_counts_generic}} with
#' metabolomics naming conventions: \code{pass.<contrast>} pass columns and
#' \code{linearFC.<contrast>} fold-change columns.
#'
#' @param de_stats  DE statistics data.frame with pass columns.
#' @param contrasts Character vector of contrast names to count.
#' @param out_dir   Optional: output directory to write TSV file.  If provided,
#'   writes de_summary_counts.tsv.
#' @return data.frame with columns: contrast, up, down, total (invisibly if
#'   file written).
#' @keywords internal
build_de_summary_counts_metabolomics <- function(de_stats, contrasts, out_dir = NULL) {
    result <- build_de_summary_counts_generic(
        de_stats     = de_stats,
        contrasts    = contrasts,
        pass_col_for = function(cn) paste0("pass.", cn),
        fc_col_for   = function(cn, cols) {
            fc <- paste0("linearFC.", cn)
            if (fc %in% cols) fc else NULL
        }
    )

    if (!is.null(out_dir) && !is.null(result) && nrow(result) > 0) {
        save_tsv(result, out_dir, "de_summary_counts.tsv")
    }

    result
}


#' Save Metabolomics Shiny payload to RDS file
#'
#' @param ... Arguments passed to build_shiny_payload_metabolomics()
#' @param out_file Output file path
#' @return Path to saved file (invisibly)
#' @export
save_shiny_payload_metabolomics <- function(..., out_file = "shiny_payload_metabolomics.rds") {
    out_dir <- dirname(out_file)
    payload <- build_shiny_payload_metabolomics(..., out_dir = out_dir)
    if (nchar(out_dir) > 0 && !dir.exists(out_dir)) {
        dir.create(out_dir, recursive = TRUE)
    }

    saveRDS(payload, out_file)
    message("Saved metabolomics payload to: ", out_file)

    invisible(out_file)
}


#' Load and validate metabolomics Shiny payload
#'
#' @param file Path to RDS file
#' @param verbose Print diagnostic information
#' @return The loaded payload list
#' @export
load_shiny_payload_metabolomics <- function(file, verbose = TRUE) {
    if (!file.exists(file)) {
        stop("File not found: ", file)
    }

    payload <- readRDS(file)

    if (verbose) {
        message("Loaded metabolomics payload from: ", file)
        message("  Version: ", payload$payload_version  %||% "unknown")
        message("  Created: ", payload$payload_created_at  %||% "unknown")
        message("  Source: ", payload$payload_source  %||% "unknown")
        message("  Total keys: ", length(payload))
        message("  NULL keys: ", sum(sapply(payload, is.null)))
        message("  Non-NULL keys: ", sum(!sapply(payload, is.null)))

        # Check critical keys
        critical <- c("sample_meta", "expr_raw", "expr_norm", "de_stats", "pca_object")
        for (key in critical) {
            if (key %in% names(payload)) {
                status <- if (is.null(payload[[key]])) "NULL" else "OK"
                message("  [", status, "] ", key)
            }
        }

        # Report expression dimensions
        if (!is.null(payload$expr_norm)) {
            message("  Expression: ", nrow(payload$expr_norm), " features x ",
                    ncol(payload$expr_norm), " samples")
        }
    }

    payload
}
