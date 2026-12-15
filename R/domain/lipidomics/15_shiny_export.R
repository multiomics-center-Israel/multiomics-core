# R/domain/lipidomics/15_shiny_export.R
#
# Shiny payload of the lipidomics mode: the canonical contract of
# R/core/07_shiny_contract.R, filled from objects the pipeline has already
# computed, plus four extension keys:
#   de_rule         - the significance rule of the run
#   analysis_info   - which test ran, pairing, preprocessing, display fill
#   qc_all_samples  - PCA and sample distances with QC / pool samples
#   lipid_class     - the class and chain analysis, tables and figures
#
# No statistic is computed here. The only computations are the QC views
# (PCA and sample distances, by the core QC functions the QC module uses)
# and the display-only fill of expr_norm, which is recorded.
# Keys and semantics: docs/SHINY_PAYLOAD_HANDOFF.md, section 9.


# ---- QC views ---------------------------------------------------------------

#' PCA, 3-D PCA and sample-distance heatmap of one set of samples
#'
#' Calls the core QC functions the QC module uses, without writing files.
#' The PCA rows and \code{sample_meta} rows are in the same order, the order
#' the app relies on when it pairs them by position.
#'
#' @param pre    A preprocessed lipidomics object: \code{lipid_pre} (every
#'   sample) or \code{lipid_pre_bio} (the analysed samples).
#' @param config Full pipeline config.
#' @return list(sample_meta, pca_object, pca_scores, pca_3d, samples_hm).
#'   \code{pca_3d} is NULL below \code{qc.thresholds.min_samples_for_pca3d}
#'   samples (default 10) and \code{samples_hm} above
#'   \code{qc.thresholds.max_samples_for_heatmaps} (default 120).
lipid_shiny_qc_view <- function(pre, config) {
    cfg        <- config$modes$lipidomics
    sample_col <- cfg$effects$samples %||% "sample_id"
    meta       <- pre$meta
    rownames(meta) <- as.character(meta[[sample_col]])
    expr <- pre$expr_work

    # The QC module colours by the first configured column; one missing from
    # the metadata is skipped there too.
    candidates <- c(as.character(unlist(cfg$effects$color)),
                    cfg$de$condition_column %||% "sample_type")
    color_col <- intersect(candidates, colnames(meta))[1]
    if (is.na(color_col)) {
        stop("lipidomics Shiny QC: none of the colour columns (",
             paste(unique(candidates), collapse = ", "), ") is in the sample metadata.",
             call. = FALSE)
    }
    cfg_view <- cfg
    cfg_view$effects$samples <- sample_col
    cfg_view$effects$color   <- color_col

    p12 <- qc_pca_scatter(expr, meta, cfg_view, pcs = c(1, 2), out_file = NULL)

    thresholds <- cfg$qc$thresholds %||% list()
    pca_3d <- NULL
    if (ncol(expr) >= (thresholds$min_samples_for_pca3d %||% 10)) {
        pca_3d <- qc_pca_3d(expr, meta, cfg_view, out_file = NULL)
    }
    samples_hm <- NULL
    if (ncol(expr) <= (thresholds$max_samples_for_heatmaps %||% 120)) {
        # pheatmap() also draws on the current device: draw on a null one.
        grDevices::pdf(NULL)
        on.exit(grDevices::dev.off(), add = TRUE)
        samples_hm <- qc_sample_distance_heatmap(
            expr, meta, cfg_view, out_file = NULL,
            annot_cols = build_heatmap_annotation(meta, cfg_view))
    }

    pca <- attr(p12, "pca_result")
    if (!identical(rownames(pca$x), rownames(meta))) {
        stop("lipidomics Shiny QC: the PCA rows are not the samples of the metadata in ",
             "its order, which the app relies on.", call. = FALSE)
    }

    list(sample_meta = meta,
         pca_object  = pca,
         pca_scores  = attr(p12, "scores"),
         pca_3d      = pca_3d,
         samples_hm  = samples_hm)
}


#' The QC views of the Shiny payload: analysed samples, and all samples
#'
#' Two separate fits. \code{analysed} is on \code{lipid_pre_bio}, the samples
#' every group comparison uses. \code{all_samples} is on \code{lipid_pre},
#' QC / pool / blank samples included, with a logical \code{analysed} column
#' in its \code{sample_meta} from \code{lipid_is_biological()}, the rule that
#' made \code{lipid_pre_bio}. It is NULL when every sample is biological,
#' since both views would then be the same.
#'
#' @param pre     \code{lipid_pre}.
#' @param pre_bio \code{lipid_pre_bio}.
#' @param config  Full pipeline config.
#' @return list(analysed, all_samples), each from \code{lipid_shiny_qc_view()}.
lipid_shiny_qc_views <- function(pre, pre_bio, config) {
    is_bio <- lipid_is_biological(pre$meta, config$modes$lipidomics)
    all_samples <- NULL
    if (!all(is_bio)) {
        all_samples <- lipid_shiny_qc_view(pre, config)
        if ("analysed" %in% colnames(all_samples$sample_meta)) {
            warning("lipidomics Shiny payload: the sample metadata already has a column ",
                    "'analysed'; in qc_all_samples it is replaced by the pipeline's flag.",
                    call. = FALSE)
        }
        # sample_meta keeps the row order of pre$meta, as is_bio does.
        all_samples$sample_meta$analysed <- is_bio
    }
    list(analysed = lipid_shiny_qc_view(pre_bio, config), all_samples = all_samples)
}


# ---- pieces of the payload --------------------------------------------------

#' The DE summary with the exact log2 fold change of every contrast
#'
#' \code{summary_df} stores the fold change as a signed linear value rounded to
#' three significant digits. The payload adds \code{log2FC.<contrast>}, the
#' unrounded log2 fold change that DE table holds, from which that linear
#' value was derived. Nothing is recomputed.
#'
#' @param de_res DE result of \code{mod_lipidomics_de()}.
#' @return \code{de_res$summary_df} with one \code{log2FC.<contrast>} column
#'   per DE table, matched by \code{feature_id}.
lipid_shiny_de_stats <- function(de_res) {
    sdf <- de_res$summary_df
    ids <- as.character(sdf$feature_id)
    for (label in names(de_res$de_tables)) {
        tbl <- de_res$de_tables[[label]]
        sdf[[paste0("log2FC.", label)]] <- tbl$logFC[match(ids, as.character(tbl$feature_id))]
    }
    sdf
}


#' The contrasts of the payload
#'
#' @param cfg    The \code{modes$lipidomics} config block.
#' @param de_res DE result; NULL or without tables when DE did not run.
#' @param condition_col The tested condition column (\code{Factor}).
#' @return data.frame(Contrast_name, Expression, Factor, Numerator,
#'   Denominator), \code{Contrast_name} being the label of the DE table and of
#'   the \code{de_stats} columns; NULL when DE did not run.
lipid_shiny_contrasts <- function(cfg, de_res, condition_col) {
    if (is.null(de_res$de_tables)) return(NULL)
    ct <- lipid_contrast_table(cfg)
    unknown <- setdiff(ct$label, names(de_res$de_tables))
    if (length(unknown) > 0) {
        stop("lipidomics Shiny payload: contrast(s) without a DE table: ",
             paste(unknown, collapse = ", "), ". Rebuild lipid_de_res with the current ",
             "contrasts.", call. = FALSE)
    }
    data.frame(Contrast_name = ct$label,
               Expression    = ct$expression,
               Factor        = condition_col,
               Numerator     = ct$num,
               Denominator   = ct$den,
               stringsAsFactors = FALSE)
}


#' The \code{lipid_class} extension key
#'
#' The class analysis result as the module returned it, without the file
#' paths and without the annotation and chain tables (the annotation is in
#' \code{feature_annot}; the per-lipid chain outcome is
#' \code{coverage$per_lipid}). Adds the class FDR cutoff, the phrase naming
#' the test, and the report's explanation of each section.
#'
#' @param class_res Result of \code{mod_lipidomics_class_analysis()}, or NULL.
#' @return list, or NULL when \code{class_res} is NULL.
lipid_shiny_class_block <- function(class_res) {
    if (is.null(class_res)) return(NULL)
    out <- class_res[setdiff(names(class_res), c("files", "annotation", "chains"))]
    out$fdr_cutoff  <- lipid_class_fdr_cutoff()
    out$test_phrase <- lipid_class_test_phrase(class_res$pairing)
    sections <- c("class_abundance", "chain_saturation", "chain_length", "chain_profiles",
                  "class_correlation", "class_ora", "structure_map")
    out$notes <- stats::setNames(lapply(sections, lipid_report_explanation), sections)
    out
}


# ---- the payload ------------------------------------------------------------

#' Build the lipidomics Shiny payload
#'
#' Every canonical key of \code{get_payload_key_definitions()} is present
#' (NULL where it does not apply), plus the extension keys \code{fc_cutoff},
#' \code{de_rule}, \code{analysis_info}, \code{qc_all_samples} and
#' \code{lipid_class}. Matrices, metadata and DE keys describe the analysed
#' (biological) samples of \code{lipid_pre_bio}.
#'
#' @param pre            \code{lipid_pre_bio}.
#' @param de_res         \code{lipid_de_res}, or NULL.
#' @param clustering_res \code{lipid_clustering_obj}, or NULL.
#' @param class_res      \code{lipid_class_res}, or NULL.
#' @param qc_views       \code{lipid_shiny_qc}, from \code{lipid_shiny_qc_views()},
#'   or NULL.
#' @param final_files    \code{lipid_final_results}: paths of the written
#'   final results, whose workbooks are embedded as raw bytes.
#' @param config         Full pipeline config.
#' @return The payload, a named list.
build_shiny_payload_lipidomics <- function(pre, de_res = NULL, clustering_res = NULL,
                                           class_res = NULL, qc_views = NULL,
                                           final_files = NULL, config) {
    payload    <- init_shiny_payload("lipidomics")
    cfg        <- config$modes$lipidomics %||% list()
    sample_col <- cfg$effects$samples %||% "sample_id"
    ran_de     <- !is.null(de_res) && !is.null(de_res$summary_df)
    color      <- as.character(unlist(cfg$effects$color))
    # The column differential analysis tests (run_lipidomics_de()).
    condition_col <- cfg$de$condition_column %||%
        (if (length(color) > 0) color[1]) %||% "sample_type"

    # ---- metadata ----
    meta <- pre$meta
    rownames(meta) <- as.character(meta[[sample_col]])
    payload$sample_meta <- meta
    payload["feature_annot"] <- list(build_feature_annot(pre$row_data, "feature_id"))
    payload["contrasts"]     <- list(if (ran_de) lipid_shiny_contrasts(cfg, de_res, condition_col))

    # ---- expression ----
    # expr_long keeps the missing values of the working matrix; expr_norm is
    # filled for display only, and analysis_info$display_fill lists the cells.
    payload$expr_raw <- pre$expr_filt
    payload["expr_long"] <- list(build_expr_long(pre$expr_work, meta))
    fill <- fill_shiny_display_na(pre$expr_work)
    if (nrow(fill$filled) > 0) {
        warning("lipidomics Shiny payload: ", nrow(fill$filled), " missing value(s) of the ",
                "working matrix are filled in expr_norm with the feature's median, for ",
                "display only; analysis_info$display_fill lists them.", call. = FALSE)
    }
    payload$expr_norm <- fill$mat

    # ---- QC: the analysed samples ----
    view <- qc_views$analysed
    if (!is.null(view)) {
        if (!identical(rownames(view$sample_meta), rownames(meta))) {
            stop("lipidomics Shiny payload: the QC view was fitted on other samples, or in ",
                 "another order, than the payload's sample_meta. Rebuild lipid_shiny_qc.",
                 call. = FALSE)
        }
        qc_keys <- c("pca_object", "pca_scores", "pca_3d", "samples_hm")
        payload[qc_keys] <- view[qc_keys]
    }

    # ---- differential analysis ----
    if (ran_de) {
        de_stats <- annotate_de_stats(lipid_shiny_de_stats(de_res), pre$row_data,
                                      id_col_de = "feature_id", id_col_row = "feature_id")
        is_sig <- !is.na(de_stats$pass_any_contrast) & de_stats$pass_any_contrast == 1
        payload["de_model"]     <- list(de_res$de_model)
        payload$de_stats        <- de_stats
        payload$de_sig_stats    <- de_stats[is_sig, , drop = FALSE]
        sig_ids <- intersect(as.character(de_stats$feature_id[is_sig]), rownames(payload$expr_norm))
        if (length(sig_ids) > 0) {
            payload$de_expr_norm <- payload$expr_norm[sig_ids, , drop = FALSE]
        }
        payload["de_summary"] <- list(lipid_de_counts(de_res)$per_contrast)
        payload["de_final_table"] <- list(tryCatch(
            build_shiny_de_final_table(build_lipidomics_final_results(pre, de_res),
                                       "feature_id", clustering_res),
            error = function(e) {
                warning("lipidomics Shiny payload: de_final_table not built: ",
                        conditionMessage(e), call. = FALSE)
                NULL
            }))
        payload <- attach_final_results_xlsx_bytes(payload, final_files)
    }

    # ---- clustering ----
    clust <- extract_shiny_clustering_keys(clustering_res)
    payload[names(clust)] <- clust

    # ---- configuration ----
    thresholds <- lipid_de_thresholds(cfg$de)
    payload$padj_cutoff   <- thresholds$p_cutoff
    payload$log_fc_cutoff <- thresholds$log2fc_cutoff
    payload$fc_cutoff     <- thresholds$linear_fc_cutoff
    norm <- pre$info$normalization %||% list()
    payload$norm_method <- paste(norm$sample_norm %||% "none", norm$transform %||% "none",
                                 norm$scaling %||% "none", sep = "/")
    payload$group <- condition_col
    if (length(color) > 0) payload$color <- color
    if (!is.null(cfg$effects$shape)) payload$shape <- as.character(unlist(cfg$effects$shape))

    # ---- extension keys ----
    payload["de_rule"] <- list(if (ran_de) {
        c(thresholds, list(label = lipid_de_rule_label(thresholds)))
    })
    transform <- tolower(norm$transform %||% "none")
    payload$analysis_info <- list(
        de_method            = if (ran_de) de_res$method,
        de_test              = if (ran_de) lipid_de_test_name(de_res$method, isTRUE(de_res$paired)),
        fold_change_from     = if (ran_de) de_res$fold_change_from,
        paired               = ran_de && isTRUE(de_res$paired),
        pairing_column       = de_res$pairing$column,
        pairing_per_contrast = de_res$pairing$per_contrast,
        # AveExpr.<contrast> is a log2 intensity unless limma tested a matrix
        # transformed otherwise; the MA plot's mean intensity is 2^AveExpr only
        # when TRUE.
        ave_expr_is_log2     = if (ran_de) !identical(de_res$method, "limma") ||
                                           identical(transform, "log2"),
        preprocessing = list(
            sample_norm              = norm$sample_norm %||% "none",
            transform                = norm$transform %||% "none",
            scaling                  = norm$scaling %||% "none",
            pseudocount              = norm$pseudocount,
            na_policy                = pre$info$na_policy,
            input_already_normalized = pre$info$input_already_normalized,
            feature_filter           = pre$info$feature_filter,
            technical_samples        = pre$info$technical_samples %||% character(0)),
        display_fill = fill$filled
    )
    payload["qc_all_samples"] <- list(qc_views$all_samples)
    payload["lipid_class"]    <- list(lipid_shiny_class_block(class_res))

    assert_shiny_payload_contract(payload, strict = FALSE, context = "lipidomics")
    payload
}


#' Build the lipidomics Shiny payload and save it as RDS
#'
#' @param ...      Arguments of \code{build_shiny_payload_lipidomics()}.
#' @param out_file Path of the RDS file.
#' @return \code{out_file}, for a \code{format = "file"} target.
save_shiny_payload_lipidomics <- function(..., out_file) {
    payload <- build_shiny_payload_lipidomics(...)
    dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
    saveRDS(payload, out_file)
    message("lipidomics Shiny payload: ", out_file)
    out_file
}
