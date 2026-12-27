#' RNA-Protein Correlation Analysis
#'
#' Computes expression correlations and log2FC concordance between RNA and
#' protein data for genes that map between the two omics layers.
#'
#' @description
#' This module provides:
#'   1. Per-gene expression correlation (abundance vs abundance)
#'   2. Differential concordance (log2FC vs log2FC)
#'   3. Translation efficiency analysis
#'
#' @name rna_protein_correlation
NULL


#' Run RNA-protein correlation analysis
#'
#' @param mae MultiAssayExperiment object with aligned samples
#' @param de_results Named list of DE results per omics (requires transcriptomics and proteomics)
#' @param gene_protein_mapping Data frame mapping genes to proteins (must have columns:
#'   omics, feature_id, gene_symbol)
#' @param config Full config object
#' @param out_dir Output directory for results
#' @return List with: correlations (per-gene), summary, de_concordance
run_rna_protein_correlation <- function(mae, de_results = NULL,
                                         gene_protein_mapping = NULL,
                                         config, out_dir = NULL) {

    message("Running RNA-Protein correlation analysis...")

    # Convert MAE to legacy format for easier access
    mae_data <- .mae_to_legacy(mae, de_results, gene_protein_mapping)

    # Create output directories if specified
    if (!is.null(out_dir)) {
        dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
        dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
    }

    # =========================================================================
    # Part 1: Expression Correlation (Abundance vs Abundance per gene)
    # =========================================================================

    rna_mat <- mae_data$harmonized_omics$transcriptomics$normalized_matrix
    prot_mat <- mae_data$harmonized_omics$proteomics$normalized_matrix
    gene_mapping <- mae_data$gene_mapping

    cor_df <- NULL
    summary_stats <- list(
        n_genes = 0,
        mean_cor = NA,
        median_cor = NA,
        pct_positive = NA,
        n_significant = 0
    )

    if (!is.null(rna_mat) && !is.null(prot_mat)) {
        # Check if features are already harmonized (same row names in RNA and protein)
        harmonized <- identical(sort(rownames(rna_mat)), sort(rownames(prot_mat)))

        if (harmonized) {
            # MAE was pre-harmonized: features are already 1:1 aligned
            common_features <- intersect(rownames(rna_mat), rownames(prot_mat))
            common_samples <- intersect(colnames(rna_mat), colnames(prot_mat))

            if (length(common_features) >= 10 && length(common_samples) > 2) {
                message("  Computing per-gene correlations for ", length(common_features),
                        " harmonized gene-protein pairs...")

                correlations <- numeric(length(common_features))
                names(correlations) <- common_features

                for (i in seq_along(common_features)) {
                    feat <- common_features[i]
                    rna_expr <- rna_mat[feat, common_samples]
                    prot_expr <- prot_mat[feat, common_samples]
                    rna_sd <- sd(rna_expr, na.rm = TRUE)
                    prot_sd <- sd(prot_expr, na.rm = TRUE)
                    if (!is.na(rna_sd) && rna_sd > 0 && !is.na(prot_sd) && prot_sd > 0) {
                        correlations[i] <- cor(rna_expr, prot_expr, use = "pairwise.complete.obs")
                    } else {
                        correlations[i] <- NA
                    }
                }
                correlations <- correlations[!is.na(correlations)]
            }
        } else if (!is.null(gene_mapping)) {
            # Use gene mapping to find matched features
            rna_genes <- gene_mapping[gene_mapping$omics == "transcriptomics", ]
            prot_genes <- gene_mapping[gene_mapping$omics == "proteomics", ]

            common_genes <- intersect(rna_genes$gene_symbol, prot_genes$gene_symbol)
            common_genes <- common_genes[!is.na(common_genes)]

            if (length(common_genes) >= 10) {
                rna_features <- rna_genes$feature_id[match(common_genes, rna_genes$gene_symbol)]
                prot_features <- prot_genes$feature_id[match(common_genes, prot_genes$gene_symbol)]

                # Filter to features actually present in matrices
                valid <- rna_features %in% rownames(rna_mat) & prot_features %in% rownames(prot_mat)
                common_genes <- common_genes[valid]
                rna_features <- rna_features[valid]
                prot_features <- prot_features[valid]

                common_samples <- intersect(colnames(rna_mat), colnames(prot_mat))

                if (length(common_genes) >= 10 && length(common_samples) > 2) {
                    message("  Computing per-gene correlations for ", length(common_genes), " genes...")

                    correlations <- numeric(length(common_genes))
                    names(correlations) <- common_genes

                    for (i in seq_along(common_genes)) {
                        rna_expr <- rna_mat[rna_features[i], common_samples]
                        prot_expr <- prot_mat[prot_features[i], common_samples]
                        rna_sd <- sd(rna_expr, na.rm = TRUE)
                        prot_sd <- sd(prot_expr, na.rm = TRUE)
                        if (!is.na(rna_sd) && rna_sd > 0 && !is.na(prot_sd) && prot_sd > 0) {
                            correlations[i] <- cor(rna_expr, prot_expr, use = "pairwise.complete.obs")
                        } else {
                            correlations[i] <- NA
                        }
                    }
                    correlations <- correlations[!is.na(correlations)]
                }
            }
        } else {
            message("  Skipping expression correlation: features not harmonized and no gene mapping")
        }

        # Save results and plots if correlations were computed
        if (exists("correlations") && length(correlations) > 0) {
            cor_df <- data.frame(
                gene_symbol = names(correlations),
                correlation = correlations,
                stringsAsFactors = FALSE
            )

            if (!is.null(out_dir)) {
                # The per-gene across-sample correlation is deliberately NOT
                # written any more. Its feature ids are the harmonized MAE
                # rownames (GENE_1, GENE_2, ...), which trace back to neither a
                # gene nor a protein, and with the samples paired arbitrarily
                # across omics the per-gene coefficient is not interpretable.
                # The summary scalar is still computed below for the
                # foundational summary. The checkable artifact is
                # tables/rna_protein_log2FC_pairs.csv, written after the DE join.
                p <- ggplot2::ggplot(cor_df, ggplot2::aes(x = correlation)) +
                    ggplot2::geom_histogram(bins = 50, fill = "steelblue",
                                            color = "white", alpha = 0.7) +
                    ggplot2::geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
                    ggplot2::theme_minimal() +
                    ggplot2::labs(
                        title = "RNA-Protein Expression Correlation Distribution",
                        x = "Pearson Correlation",
                        y = "Count"
                    )
                ggplot2::ggsave(file.path(out_dir, "plots", "rna_protein_concordance.png"),
                                p, width = 8, height = 6, dpi = 150)
            }

            summary_stats$n_genes <- length(correlations)
            summary_stats$mean_cor <- mean(correlations)
            summary_stats$median_cor <- median(correlations)
            summary_stats$pct_positive <- 100 * mean(correlations > 0)
            summary_stats$n_significant <- sum(abs(correlations) > 0.5)

            message("  Expression correlation: mean r = ", round(summary_stats$mean_cor, 3),
                    ", ", summary_stats$n_significant, " genes with |r| > 0.5")
        }
    } else {
        message("  Skipping expression correlation: missing RNA or protein matrices")
    }

    # =========================================================================
    # Part 2: Differential Concordance (Log2FC vs Log2FC) — per contrast
    # =========================================================================

    de_concordance_list <- list()

    # The layers' own DE results come first: they hold every contrast, whether
    # the layer fitted its model or loaded stored tables. Reading files.de_table
    # here instead saw only one-file-per-contrast CSVs, so a wide summary table
    # (or a TSV) fell through to the first-contrast fallback below.
    rna_de_tables <- .de_tables_by_contrast(de_results$transcriptomics, "rna", config)
    prot_de_tables <- .de_tables_by_contrast(de_results$proteomics, "proteomics", config)
    if (length(rna_de_tables) == 0 || length(prot_de_tables) == 0) {
        message("  DE concordance: layer DE results not usable; hits fall back to padj < 0.05 alone")
        rna_de_tables <- .load_all_precomputed_de(config, "rna")
        prot_de_tables <- .load_all_precomputed_de(config, "proteomics")
    }

    # Fall back to extracted single-table if precomputed not available.
    # The label comes from the design rather than a literal "contrast_1", which
    # surfaced verbatim as a report heading and a per-contrast directory name.
    fallback_label <- .first_contrast_name(config)
    if (length(rna_de_tables) == 0) {
        rna_obj <- mae_data$harmonized_omics$transcriptomics
        rna_de <- rna_obj$de_table %||% rna_obj$da_table
        if (!is.null(rna_de) && !all(grepl("^\\d+$", head(rna_de$feature_id, 20)))) {
            rna_de_tables <- setNames(list(rna_de), fallback_label)
        }
    }
    if (length(prot_de_tables) == 0) {
        prot_obj <- mae_data$harmonized_omics$proteomics
        prot_de <- prot_obj$da_table %||% prot_obj$de_table
        if (!is.null(prot_de) && !all(grepl("^\\d+$", head(prot_de$feature_id, 20)))) {
            prot_de_tables <- setNames(list(prot_de), fallback_label)
        }
    }

    # Pair contrasts on normalize_contrast_key(), the key the other cross-layer
    # steps use, since the layers may spell one comparison differently and list
    # contrasts in different orders. Named tables that share no key are not
    # paired at all: pairing them by position would correlate one comparison
    # with another under the first one's name. Position is kept only for
    # unnamed tables.
    rna_nm <- names(rna_de_tables)
    prot_nm <- names(prot_de_tables)
    if (!is.null(rna_nm) && !is.null(prot_nm)) {
        rna_key <- normalize_contrast_key(rna_nm)
        prot_key <- normalize_contrast_key(prot_nm)
        shared <- intersect(rna_key, prot_key)
        unpaired <- c(rna_nm[!rna_key %in% shared], prot_nm[!prot_key %in% shared])
        if (length(unpaired) > 0) {
            warning("RNA-protein DE concordance: contrasts in only one layer, not compared: ",
                    paste(unpaired, collapse = ", "), call. = FALSE)
        }
        rna_de_tables <- rna_de_tables[match(shared, rna_key)]
        prot_de_tables <- setNames(prot_de_tables[match(shared, prot_key)],
                                   names(rna_de_tables))
    }
    n_contrasts <- min(length(rna_de_tables), length(prot_de_tables))

    # The wide gene_protein_mapping, not the long-form gene_mapping built by
    # .mae_to_legacy(). The long form is keyed on gene_symbol, which drops every
    # gene whose Protein.Group is a semicolon-separated set of accessions; the
    # wide mapping carries gene_id and protein_id directly. The long form is
    # still used above, for the per-gene expression correlation.
    if (n_contrasts > 0 && !is.null(gene_protein_mapping) &&
        nrow(gene_protein_mapping) > 0) {
        contrast_names <- names(rna_de_tables)
        if (is.null(contrast_names)) contrast_names <- paste0("contrast_", seq_len(n_contrasts))

        for (ci in seq_len(n_contrasts)) {
            cname <- contrast_names[ci]
            message("  DE concordance for contrast: ", cname)

            # The directory is NOT created here. compute_de_concordance() makes
            # it at write time, so a contrast that joins nothing leaves no empty
            # plots/ and tables/ behind for the report to discover.
            contrast_out_dir <- if (is.null(out_dir)) {
                NULL
            } else {
                file.path(out_dir, "per_contrast", cname)
            }

            res <- compute_de_concordance(
                rna_de = rna_de_tables[[ci]],
                prot_de = prot_de_tables[[ci]],
                mapping = gene_protein_mapping,
                out_dir = contrast_out_dir,
                contrast_label = cname
            )

            if (!is.null(res)) {
                de_concordance_list[[cname]] <- res
            }
        }

        # Also save a combined summary plot to the main plots dir
        if (length(de_concordance_list) > 0 && !is.null(out_dir)) {
            .save_combined_de_scatter(de_concordance_list, out_dir)
            .write_de_correlation_summary(de_concordance_list, out_dir)
            pairs_file <- .write_log2fc_pairs_table(de_concordance_list, out_dir)
            # Read back the written table so the pathway view is built from
            # exactly the pairs a reader can check.
            if (!is.null(pairs_file)) {
                tryCatch(
                    write_pathway_rna_protein_correlation(
                        read.csv(pairs_file, stringsAsFactors = FALSE), config, out_dir),
                    error = function(e) warning("Pathway RNA-protein correlation failed: ",
                                                conditionMessage(e), call. = FALSE)
                )
            }
        }
    } else {
        message("  Skipping DE concordance: missing DE tables or gene mapping")
    }

    message("RNA-Protein correlation analysis complete")

    list(
        rna_protein = list(
            correlations = cor_df,
            summary = summary_stats
        ),
        de_concordance = if (length(de_concordance_list) > 0) de_concordance_list else NULL
    )
}


#' Write the gene-protein log2FC pairs table
#'
#' The one artifact a reader needs to check the RNA-protein correlation by hand:
#' one row per gene-protein pair, carrying both original identifiers and both
#' fold changes, stacked over every contrast. Recomputing the correlation from
#' its two log2FC columns reproduces the figure in the report exactly.
#'
#' Replaces the per-gene \code{rna_protein_correlations.csv}, whose feature ids
#' were harmonized MAE rownames that traced back to neither a gene nor a
#' protein. There is deliberately only one pair-level output.
#'
#' @param de_concordance_list Named list of per-contrast concordance tables.
#' @param out_dir Directory whose tables/ subdirectory receives the file.
#' @return Invisibly the path written, or NULL when there is nothing to write.
.write_log2fc_pairs_table <- function(de_concordance_list, out_dir) {
    cols <- c("gene_id", "protein_id", "gene_symbol", "rna_log2FC", "rna_padj",
              "protein_log2FC", "protein_padj", "concordant")
    parts <- lapply(names(de_concordance_list), function(cname) {
        d <- de_concordance_list[[cname]]
        have <- intersect(cols, names(d))
        if (!all(c("rna_log2FC", "protein_log2FC") %in% have)) return(NULL)
        out <- d[, have, drop = FALSE]
        out$contrast <- cname
        out
    })
    parts <- Filter(Negate(is.null), parts)
    if (length(parts) == 0) return(invisible(NULL))

    tbl <- do.call(rbind, parts)
    dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
    f <- file.path(out_dir, "tables", "rna_protein_log2FC_pairs.csv")
    write.csv(tbl, f, row.names = FALSE)
    message("  Wrote ", nrow(tbl), " gene-protein log2FC pairs to ", basename(f))
    invisible(f)
}


#' First contrast name from the config, for labelling the MAE fallback
#'
#' The fallback path has no contrast list of its own and used to hard-code
#' "contrast_1", which surfaced verbatim as a report heading and a directory
#' name. The design's own first contrast is the honest label.
#'
#' @param config Full config object.
#' @return Single contrast name, or "contrast_1" when the config has none.
.first_contrast_name <- function(config) {
    contrasts <- config$design$contrasts
    if (is.null(contrasts) || length(contrasts) == 0) return("contrast_1")
    first <- contrasts[[1]]
    nm <- if (is.list(first)) (first$name %||% first[[1]]) else first
    nm <- as.character(nm)[1]
    if (is.na(nm) || !nzchar(nm)) "contrast_1" else nm
}


#' Per-contrast DE tables from one layer's DE result
#'
#' RNA results carry one table per contrast (\code{$tables}); proteomics
#' results one wide \code{summary_df} with contrast-suffixed columns. Each
#' returned table holds feature_id, log2FC, padj and sig, where sig is the
#' layer's own hit call: the proteomics \code{pass.imputs.<contrast>} flag
#' (which carries the multi-imputation vote), and for RNA the rule
#' \code{build_rnaseq_summary_df()} writes to \code{<contrast>_pass}.
#'
#' @param de_obj DE result of one layer, or NULL.
#' @param omics_type "rna" or "proteomics".
#' @param config Full config object.
#' @return Named list of data frames, one per contrast; empty when the result
#'   has neither shape.
.de_tables_by_contrast <- function(de_obj, omics_type, config) {
    if (is.null(de_obj)) return(list())

    if (omics_type == "rna" && is.list(de_obj$tables) && length(de_obj$tables) > 0) {
        de_cfg <- config$modes$rna$de %||% list()
        p_cut <- as.numeric(de_cfg$p_cutoff %||% de_cfg$padj_cutoff %||% 0.05)
        lfc_cut <- log2(as.numeric(de_cfg$linear_fc_cutoff %||% 1.5))
        return(lapply(de_obj$tables, function(tbl) {
            tbl <- .normalize_de_columns(tbl)
            lfc <- as.numeric(tbl$log2FC %||% rep(NA_real_, nrow(tbl)))
            padj <- as.numeric(tbl$padj %||% rep(NA_real_, nrow(tbl)))
            # Same rule as build_rnaseq_summary_df() (R/domain/rnaseq/04_de_summary.R)
            sig <- !is.na(padj) & padj <= p_cut & !is.na(lfc) & abs(lfc) >= lfc_cut
            data.frame(feature_id = as.character(tbl$feature_id), log2FC = lfc,
                       padj = padj, sig = sig, stringsAsFactors = FALSE)
        }))
    }

    if (omics_type == "proteomics" && is.data.frame(de_obj$summary_df)) {
        df <- de_obj$summary_df
        id_col <- intersect(c("FeatureID", "ID"), names(df))[1]
        if (is.na(id_col)) return(list())
        contrasts <- sub("^padj\\.imputs\\.", "",
                         grep("^padj\\.imputs\\.", names(df), value = TRUE))
        out <- lapply(contrasts, function(cn) {
            pass <- df[[paste0("pass.imputs.", cn)]] %||% rep(NA, nrow(df))
            data.frame(feature_id = as.character(df[[id_col]]),
                       log2FC = resolve_log2fc(df, cn),
                       padj = as.numeric(df[[paste0("padj.imputs.", cn)]]),
                       sig = !is.na(pass) & pass == 1,
                       stringsAsFactors = FALSE)
        })
        return(setNames(out, contrasts))
    }

    list()
}


#' Pearson and Spearman correlation of two log2FC vectors
#'
#' @param x,y Numeric vectors of equal length.
#' @return One-row data frame: n, pearson_r, pearson_p, spearman_rho,
#'   spearman_p (NA statistics when fewer than 3 complete pairs).
.log2fc_cor <- function(x, y) {
    ok <- is.finite(x) & is.finite(y)
    out <- data.frame(n = sum(ok), pearson_r = NA_real_, pearson_p = NA_real_,
                      spearman_rho = NA_real_, spearman_p = NA_real_)
    if (sum(ok) < 3) return(out)
    pr <- stats::cor.test(x[ok], y[ok], method = "pearson")
    # exact = FALSE: fold changes tie, and the exact test is undefined with ties.
    sr <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
    out$pearson_r <- unname(pr$estimate)
    out$pearson_p <- pr$p.value
    out$spearman_rho <- unname(sr$estimate)
    out$spearman_p <- sr$p.value
    out
}


#' Write per-contrast RNA-protein log2FC correlations
#'
#' One row per contrast and subset: all pairs, pairs where RNA is a hit,
#' where the protein is a hit, and where both are. The hit subsets select on
#' the fold changes being correlated, so their r is not comparable with the
#' all-pairs r.
#'
#' @param de_concordance_list Named list of per-contrast concordance tables
#'   from \code{compute_de_concordance()}.
#' @param out_dir Directory whose tables/ subdirectory receives the file.
#' @return Invisibly the summary data frame, or NULL when there is nothing to write.
.write_de_correlation_summary <- function(de_concordance_list, out_dir) {
    rows <- list()
    for (cname in names(de_concordance_list)) {
        d <- de_concordance_list[[cname]]
        if (!all(c("rna_sig", "protein_sig") %in% names(d))) next
        subsets <- list(all_pairs = rep(TRUE, nrow(d)),
                        rna_hit = d$rna_sig,
                        protein_hit = d$protein_sig,
                        both_hit = d$rna_sig & d$protein_sig)
        for (s in names(subsets)) {
            keep <- subsets[[s]]
            rows[[length(rows) + 1]] <- cbind(
                data.frame(contrast = cname, subset = s, stringsAsFactors = FALSE),
                .log2fc_cor(d$rna_log2FC[keep], d$protein_log2FC[keep]),
                n_genes = length(unique(d$gene_id[keep])),
                n_protein_groups = length(unique(d$protein_id[keep])))
        }
    }
    if (length(rows) == 0) return(invisible(NULL))

    tbl <- do.call(rbind, rows)
    dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
    write.csv(tbl, file.path(out_dir, "tables", "rna_protein_de_correlation_summary.csv"),
              row.names = FALSE)
    invisible(tbl)
}


#' Load all precomputed DE tables from config (one per contrast)
#'
#' @param config Full config object
#' @param omics_type "rna" or "proteomics"
#' @return Named list of normalized DE data frames (one per contrast)
.load_all_precomputed_de <- function(config, omics_type) {
    data_dir <- file.path(config$project$dir, config$paths$raw)

    if (omics_type == "proteomics") {
        de_files <- config$modes$proteomics$files$de_table
        contrasts <- config$modes$proteomics$de$contrasts
    } else if (omics_type == "rna") {
        de_files <- config$modes$rna$files$de_table
        contrasts <- config$modes$rna$de$contrasts
    } else {
        return(list())
    }

    if (is.null(de_files) || length(de_files) == 0) return(list())

    result <- list()
    for (i in seq_along(de_files)) {
        de_path <- file.path(data_dir, de_files[[i]])
        if (!file.exists(de_path)) next

        df <- read.csv(de_path, stringsAsFactors = FALSE, check.names = FALSE)
        df <- .normalize_de_file_columns(df)

        if (is.null(df) || !"log2FC" %in% colnames(df)) next

        # Name by contrast if available, otherwise by file
        label <- if (!is.null(contrasts) && i <= length(contrasts)) {
            contrasts[[i]]
        } else {
            tools::file_path_sans_ext(basename(de_files[[i]]))
        }

        message("  Loaded precomputed DE: ", nrow(df), " features from ",
                basename(de_path), " (", label, ")")
        result[[label]] <- df
    }

    result
}


#' Normalize columns in a precomputed DE file
.normalize_de_file_columns <- function(df) {
    # feature ID
    if (!"feature_id" %in% colnames(df)) {
        id_candidates <- c("ID", "FeatureID", "gene_id", "protein_id", "Row.names")
        found_id <- intersect(id_candidates, colnames(df))
        if (length(found_id) > 0) {
            df$feature_id <- df[[found_id[1]]]
        } else {
            df$feature_id <- rownames(df)
        }
    }

    # log2FC
    if (!"log2FC" %in% colnames(df)) {
        fc_candidates <- c("log2FoldChange", "logFC", "log2fc")
        found_fc <- intersect(fc_candidates, colnames(df))
        if (length(found_fc) > 0) df$log2FC <- df[[found_fc[1]]]
    }

    # padj
    if (!"padj" %in% colnames(df)) {
        padj_candidates <- c("adj.P.Val", "FDR", "p.adjust", "qvalue")
        found_padj <- intersect(padj_candidates, colnames(df))
        if (length(found_padj) > 0) df$padj <- df[[found_padj[1]]]
    }

    df
}


#' Label the RNA vs protein log2FC correlation over all and significant pairs
#'
#' One line per subset: every joined pair, and pairs significant in RNA or in
#' protein (FDR < 0.05, the union drawn in colour on the scatter). The union
#' filters one axis at a time, so unlike the both-significant same-sign
#' "concordant" set it does not force a positive r.
#'
#' @param rna_log2FC,protein_log2FC Numeric log2FC per joined pair.
#' @param is_sig_union Logical, TRUE where the pair is significant in either layer.
#' @return Character vector of two lines; a subset with fewer than 4 complete
#'   pairs reads "n < 4".
rna_protein_fc_cor_lines <- function(rna_log2FC, protein_log2FC, is_sig_union) {
    one <- function(keep, label) {
        ok <- keep & is.finite(rna_log2FC) & is.finite(protein_log2FC)
        n <- sum(ok)
        if (n < 4) return(sprintf("%s: n < 4", label))
        pe <- suppressWarnings(stats::cor.test(rna_log2FC[ok], protein_log2FC[ok], method = "pearson"))
        sp <- suppressWarnings(stats::cor.test(rna_log2FC[ok], protein_log2FC[ok], method = "spearman", exact = FALSE))
        sprintf("%s (n = %d): Pearson r = %.3f (p = %.2g) \u00b7 Spearman's \u03c1 = %.3f (p = %.2g)",
                label, n, pe$estimate, pe$p.value, sp$estimate, sp$p.value)
    }
    c(one(rep(TRUE, length(rna_log2FC)), "All pairs"),
      one(is_sig_union %in% TRUE, "RNA or protein FDR<0.05"))
}


#' Save a combined DE scatter plot showing all contrasts as facets
.save_combined_de_scatter <- function(de_concordance_list, out_dir) {
    # Combine all concordance data frames with a contrast column
    combined <- do.call(rbind, lapply(names(de_concordance_list), function(cname) {
        df <- de_concordance_list[[cname]]
        df$contrast <- cname
        df
    }))

    if (nrow(combined) == 0) return(invisible(NULL))

    # Compute per-contrast correlations for subtitles
    cor_labels <- sapply(split(combined, combined$contrast), function(d) {
        n_conc <- sum(d$concordant, na.rm = TRUE)
        paste(c(rna_protein_fc_cor_lines(d$rna_log2FC, d$protein_log2FC,
                                         d$category != "Non-sig"),
                sprintf("same sign: %d/%d", n_conc, nrow(d))),
              collapse = "\n")
    })

    # Add correlation info to contrast labels
    combined$contrast_label <- paste0(combined$contrast, "\n",
                                       cor_labels[combined$contrast])

    custom_colors <- c(
        "Non-sig" = "gray80",
        "Sig RNA (Gold)" = "gold3",
        "Sig Protein (Purple)" = "purple",
        "Sig Both (Red)" = "red"
    )

    p <- ggplot2::ggplot(combined, ggplot2::aes(x = rna_log2FC, y = protein_log2FC)) +
        ggplot2::geom_vline(xintercept = 0, color = "gray90") +
        ggplot2::geom_hline(yintercept = 0, color = "gray90") +
        ggplot2::geom_point(ggplot2::aes(color = category), alpha = 0.6, size = 1.5) +
        ggplot2::geom_smooth(method = "lm", color = "black", linetype = "dashed",
                             se = FALSE, linewidth = 0.5) +
        ggplot2::scale_color_manual(values = custom_colors) +
        ggplot2::facet_wrap(~ contrast_label, scales = "free") +
        ggplot2::theme_minimal() +
        ggplot2::labs(
            title = "RNA-Protein Differential Concordance by Contrast",
            x = "RNA log2 Fold Change",
            y = "Protein log2 Fold Change",
            color = "Significance"
        ) +
        ggplot2::theme(legend.position = "bottom")

    ggplot2::ggsave(file.path(out_dir, "plots", "rna_protein_de_scatter.png"),
                    p, width = 14, height = 7, dpi = 300)

    # Combined TE histogram
    p_te <- ggplot2::ggplot(combined, ggplot2::aes(x = te_log2FC)) +
        ggplot2::geom_histogram(bins = 40, fill = "darkcyan", color = "white", alpha = 0.8) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
        ggplot2::facet_wrap(~ contrast, scales = "free_y") +
        ggplot2::theme_minimal() +
        ggplot2::labs(
            title = "Translation Efficiency Changes by Contrast",
            subtitle = "log2(TE) = log2(Protein FC) - log2(RNA FC)",
            x = "TE log2 Fold Change",
            y = "Count"
        )
    ggplot2::ggsave(file.path(out_dir, "plots", "translation_efficiency_hist.png"),
                    p_te, width = 14, height = 6)

    # Combined TE scatter
    p_te2 <- ggplot2::ggplot(combined, ggplot2::aes(x = rna_log2FC, y = protein_log2FC,
                                                     color = te_log2FC)) +
        ggplot2::geom_hline(yintercept = 0, color = "gray90") +
        ggplot2::geom_vline(xintercept = 0, color = "gray90") +
        ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
        ggplot2::geom_point(alpha = 0.7, size = 1.5) +
        ggplot2::scale_color_gradient2(
            low = "blue", mid = "grey90", high = "red",
            midpoint = 0, name = "log2(TE)"
        ) +
        ggplot2::facet_wrap(~ contrast, scales = "free") +
        ggplot2::theme_minimal() +
        ggplot2::labs(
            title = "Translation Efficiency by Contrast",
            x = "RNA log2 Fold Change",
            y = "Protein log2 Fold Change"
        )
    ggplot2::ggsave(file.path(out_dir, "plots", "translation_efficiency_scatter.png"),
                    p_te2, width = 14, height = 7, dpi = 300)
}


#' Compute differential expression concordance between RNA and protein
#'
#' Pairs the two layers with \code{build_rna_protein_pairs()}, the single join
#' shared with \code{analyze_rna_protein_concordance()}, then adds the
#' significance category, sign agreement and translation-efficiency columns this
#' path reports.
#'
#' @param rna_de RNA DE table (must have feature_id and log2FC columns).
#' @param prot_de Protein DE/DA table (must have feature_id and log2FC columns).
#' @param mapping Gene-protein mapping with gene_id and protein_id columns, in
#'   the original ID space of both DE tables.
#' @param out_dir Output directory; NULL writes nothing.
#' @param contrast_label Contrast name used in plot titles.
#' @return Data frame with gene_id, protein_id, both log2FCs and padj values,
#'   category, concordant and te_log2FC; NULL when nothing joins.
compute_de_concordance <- function(rna_de, prot_de, mapping, out_dir = NULL,
                                   contrast_label = NULL) {

    # The pairing comes from build_rna_protein_pairs() so this path and the one
    # in 06_concordance.R cannot drift. They used to join independently and
    # disagreed -- every difference a semicolon-separated Protein.Group that
    # only the other path matched.
    pairs <- build_rna_protein_pairs(rna_de, prot_de, mapping)

    if (nrow(pairs) == 0) {
        message("  No RNA-protein pairs joined; skipping DE concordance")
        return(NULL)
    }

    # The legacy names are kept beside the identifiers: the report template and
    # other projects read rna_log2FC / protein_log2FC / gene_symbol. The symbol
    # is the mapping's own where it has one -- which is what this path used to
    # carry -- and falls back to the gene id where it does not.
    de_merged <- data.frame(
        gene_id        = pairs$gene_id,
        protein_id     = pairs$protein_id,
        gene_symbol    = pairs$gene_symbol %||% pairs$gene_id,
        rna_log2FC     = pairs$logFC_rna,
        rna_padj       = pairs$padj_rna,
        protein_log2FC = pairs$logFC_prot,
        protein_padj   = pairs$padj_prot,
        stringsAsFactors = FALSE
    )

    if (nrow(de_merged) < 10) {
        message("  Fewer than 10 genes merged, skipping DE concordance")
        return(NULL)
    }

    message("  Computing DE concordance for ", nrow(de_merged), " genes...")

    # Hits are each layer's own call (padj and fold-change cut-offs) when the
    # tables carry one (.de_tables_by_contrast()); padj < 0.05 alone otherwise.
    .hit <- function(de, ids, padj) {
        if ("sig" %in% names(de)) {
            s <- de$sig[match(ids, as.character(de$feature_id))]
            return(!is.na(s) & s)
        }
        !is.na(padj) & padj < 0.05
    }
    is_sig_rna <- .hit(rna_de, de_merged$gene_id, de_merged$rna_padj)
    is_sig_prot <- .hit(prot_de, de_merged$protein_id, de_merged$protein_padj)
    de_merged$rna_sig <- is_sig_rna
    de_merged$protein_sig <- is_sig_prot

    de_merged$category <- "Non-sig"
    de_merged$category[is_sig_rna & !is_sig_prot] <- "Sig RNA (Gold)"
    de_merged$category[!is_sig_rna & is_sig_prot] <- "Sig Protein (Purple)"
    de_merged$category[is_sig_rna & is_sig_prot] <- "Sig Both (Red)"

    de_merged$category <- factor(de_merged$category,
        levels = c("Non-sig", "Sig RNA (Gold)", "Sig Protein (Purple)", "Sig Both (Red)")
    )

    de_merged$concordant <- sign(de_merged$rna_log2FC) == sign(de_merged$protein_log2FC)

    # Annotate transcription factor status (dorothea)
    de_merged <- tryCatch({
        regulons <- get_tf_regulons("dorothea")
        if (!is.null(regulons)) {
            tf_names <- toupper(unique(regulons$tf))
            de_merged$is_transcription_factor <- toupper(de_merged$gene_symbol) %in% tf_names
            n_tf <- sum(de_merged$is_transcription_factor, na.rm = TRUE)
            message("  ", n_tf, "/", nrow(de_merged),
                    " RNA-protein concordance genes are known TFs")
        }
        de_merged
    }, error = function(e) {
        message("  TF annotation skipped: ", e$message)
        de_merged
    })

    # Compute correlations
    is_sig_union <- is_sig_rna | is_sig_prot

    cor_lines <- rna_protein_fc_cor_lines(
        de_merged$rna_log2FC, de_merged$protein_log2FC, is_sig_union)

    # Translation efficiency
    de_merged$te_log2FC <- de_merged$protein_log2FC - de_merged$rna_log2FC

    message("  DE concordance: ", paste(cor_lines, collapse = "; "),
            "; same sign ", sum(de_merged$concordant), "/", nrow(de_merged))

    # Save results and plots
    if (!is.null(out_dir)) {
        # Created here rather than by the caller: a contrast that joins nothing
        # returns above, so it no longer leaves empty plots/ and tables/ behind
        # for the report to discover and announce as a section.
        dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
        dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)

        write.csv(de_merged,
                  file.path(out_dir, "tables", "rna_protein_de_concordance.csv"),
                  row.names = FALSE)

        write.csv(de_merged[, c("gene_symbol", "rna_log2FC", "protein_log2FC", "te_log2FC", "category")],
                  file.path(out_dir, "tables", "translation_efficiency.csv"),
                  row.names = FALSE)

        # Scatter plot
        custom_colors <- c(
            "Non-sig" = "gray80",
            "Sig RNA (Gold)" = "gold3",
            "Sig Protein (Purple)" = "purple",
            "Sig Both (Red)" = "red"
        )

        subtitle_text <- paste(cor_lines, collapse = "\n")

        p1 <- ggplot2::ggplot(de_merged, ggplot2::aes(x = rna_log2FC, y = protein_log2FC)) +
            ggplot2::geom_vline(xintercept = 0, color = "gray90") +
            ggplot2::geom_hline(yintercept = 0, color = "gray90") +
            ggplot2::geom_point(ggplot2::aes(color = category), alpha = 0.6, size = 1.5) +
            ggplot2::geom_smooth(method = "lm", color = "black", linetype = "dashed",
                                 se = FALSE, linewidth = 0.5) +
            ggplot2::scale_color_manual(values = custom_colors) +
            ggplot2::theme_minimal() +
            ggplot2::labs(
                title = paste0("Differential Concordance: RNA vs Protein",
                               if (!is.null(contrast_label)) paste0(" (", contrast_label, ")") else ""),
                subtitle = subtitle_text,
                x = "RNA log2 Fold Change",
                y = "Protein log2 Fold Change",
                color = "Significance"
            ) +
            ggplot2::theme(legend.position = "bottom")

        ggplot2::ggsave(file.path(out_dir, "plots", "rna_protein_de_scatter.png"),
                        p1, width = 8, height = 7, dpi = 300)

        # TE histogram
        p2 <- ggplot2::ggplot(de_merged, ggplot2::aes(x = te_log2FC)) +
            ggplot2::geom_histogram(bins = 40, fill = "darkcyan", color = "white", alpha = 0.8) +
            ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
            ggplot2::theme_minimal() +
            ggplot2::labs(
                title = paste0("Distribution of Translation Efficiency Changes",
                               if (!is.null(contrast_label)) paste0(" (", contrast_label, ")") else ""),
                subtitle = "log2(TE) = log2(Protein FC) - log2(RNA FC)",
                x = "TE log2 Fold Change",
                y = "Count"
            )
        ggplot2::ggsave(file.path(out_dir, "plots", "translation_efficiency_hist.png"),
                        p2, width = 8, height = 6)

        # TE scatter
        te_cor <- cor(de_merged$rna_log2FC, de_merged$protein_log2FC, use = "complete.obs")
        te_subtitle <- paste0(
            "r = ", round(te_cor, 3),
            " | Red = protein > RNA (high TE), Blue = protein < RNA (low TE)"
        )

        p3 <- ggplot2::ggplot(de_merged, ggplot2::aes(x = rna_log2FC, y = protein_log2FC, color = te_log2FC)) +
            ggplot2::geom_hline(yintercept = 0, color = "gray90") +
            ggplot2::geom_vline(xintercept = 0, color = "gray90") +
            ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
            ggplot2::geom_point(alpha = 0.7, size = 1.5) +
            ggplot2::scale_color_gradient2(
                low = "blue", mid = "grey90", high = "red",
                midpoint = 0, name = "log2(TE)\n(Prot FC - RNA FC)"
            ) +
            ggplot2::theme_minimal() +
            ggplot2::labs(
                title = "Translation Efficiency: RNA vs Protein log2FC",
                subtitle = te_subtitle,
                x = "RNA log2 Fold Change",
                y = "Protein log2 Fold Change"
            )
        ggplot2::ggsave(file.path(out_dir, "plots", "translation_efficiency_scatter.png"),
                        p3, width = 8, height = 7, dpi = 300)
    }

    de_merged
}


#' Extract a simple DE data frame from complex DE result objects
#'
#' Handles various DE result formats:
#' - RNA-seq: list with $tables (list of per-contrast data frames)
#' - Proteomics: list with $summary_df
#' - Simple data frame: passed through
#'
#' @param de_obj DE result object from single-omics pipeline
#' @return Data frame with at least feature_id, log2FC columns, or NULL
.extract_de_table <- function(de_obj) {
    if (is.null(de_obj)) return(NULL)

    # Already a data frame
    if (is.data.frame(de_obj)) {
        return(.normalize_de_columns(de_obj))
    }

    # RNA-seq format: $tables is a list of per-contrast data frames
    if (is.list(de_obj) && "tables" %in% names(de_obj) && length(de_obj$tables) > 0) {
        # Use the first contrast table
        tbl <- de_obj$tables[[1]]
        return(.normalize_de_columns(tbl))
    }

    # Proteomics format: $summary_df with contrast-specific columns
    if (is.list(de_obj) && "summary_df" %in% names(de_obj)) {
        df <- de_obj$summary_df
        # Find log2FC/linearFC columns from the first contrast
        fc_cols <- grep("^linearFC\\.", colnames(df), value = TRUE)
        padj_cols <- grep("^padj\\.", colnames(df), value = TRUE)
        id_col <- if ("FeatureID" %in% colnames(df)) "FeatureID" else if ("ID" %in% colnames(df)) "ID" else NULL

        if (length(fc_cols) > 0 && !is.null(id_col)) {
            contrast <- sub("^linearFC\\.(imputs\\.)?", "", fc_cols[1])
            out <- data.frame(
                feature_id = df[[id_col]],
                # linearFC is written with signif(x, 3), so rebuilding log2 from
                # it shifts every value by up to ~0.007; the stored log2FC is
                # what the proteomics tables report.
                log2FC = resolve_log2fc(df, contrast),
                stringsAsFactors = FALSE
            )
            if (length(padj_cols) > 0) out$padj <- df[[padj_cols[1]]]
            return(out)
        }
    }

    # Metabolomics format: $de_tables or $summary_df
    if (is.list(de_obj) && "de_tables" %in% names(de_obj) && length(de_obj$de_tables) > 0) {
        tbl <- de_obj$de_tables[[1]]
        if (is.data.frame(tbl)) return(.normalize_de_columns(tbl))
    }

    NULL
}


#' Normalize DE column names to standard: feature_id, log2FC, padj
.normalize_de_columns <- function(df) {
    # Normalize feature ID column
    if (!"feature_id" %in% colnames(df)) {
        id_candidates <- c("FeatureID", "ID", "gene_id", "protein_id", "Row.names")
        found <- intersect(id_candidates, colnames(df))
        if (length(found) > 0) {
            df$feature_id <- df[[found[1]]]
        } else {
            df$feature_id <- rownames(df)
        }
    }

    # Normalize log2FC column
    if (!"log2FC" %in% colnames(df)) {
        fc_candidates <- c("log2FoldChange", "logFC", "log2fc")
        found <- intersect(fc_candidates, colnames(df))
        if (length(found) > 0) {
            df$log2FC <- df[[found[1]]]
        }
    }

    # Normalize padj column
    if (!"padj" %in% colnames(df)) {
        padj_candidates <- c("adj.P.Val", "FDR", "p.adjust", "qvalue")
        found <- intersect(padj_candidates, colnames(df))
        if (length(found) > 0) {
            df$padj <- df[[found[1]]]
        }
    }

    df
}


#' Convert MAE to legacy mae_data format (internal)
#'
#' Adapter function to minimize changes when porting from legacy code.
#'
#' @param mae MultiAssayExperiment object
#' @param de_results Named list of DE results per omics
#' @param gene_protein_mapping Gene-protein mapping table
#' @return List in legacy mae_data format
.mae_to_legacy <- function(mae, de_results = NULL, gene_protein_mapping = NULL) {

    harmonized_omics <- lapply(names(mae@ExperimentList), function(nm) {
        exp_data <- mae@ExperimentList[[nm]]
        raw_de <- if (!is.null(de_results) && nm %in% names(de_results)) de_results[[nm]] else NULL
        de_table <- .extract_de_table(raw_de)

        list(
            normalized_matrix = as.matrix(SummarizedExperiment::assay(exp_data)),
            de_table = de_table,
            da_table = de_table,
            feature_annotation = as.data.frame(SummarizedExperiment::rowData(exp_data))
        )
    })
    names(harmonized_omics) <- names(mae@ExperimentList)

    # Convert gene_protein_mapping (gene_id, protein_id) to the format expected
    # by run_rna_protein_correlation (omics, feature_id, gene_symbol)
    gene_mapping <- NULL
    if (!is.null(gene_protein_mapping) && nrow(gene_protein_mapping) > 0) {
        # gene_symbol is the key the two sides are joined on, so both sides must
        # carry the SAME value. Falling back to gene_id on one side and
        # protein_id on the other gave every row a key that existed nowhere
        # else, and the join matched nothing at all for any organism whose
        # mapping file has no gene_symbol column.
        merge_key <- if ("gene_symbol" %in% colnames(gene_protein_mapping)) {
            gene_protein_mapping$gene_symbol
        } else {
            gene_protein_mapping$gene_id
        }
        rna_rows <- data.frame(
            omics = "transcriptomics",
            feature_id = gene_protein_mapping$gene_id,
            gene_symbol = merge_key,
            stringsAsFactors = FALSE
        )
        prot_rows <- data.frame(
            omics = "proteomics",
            feature_id = gene_protein_mapping$protein_id,
            gene_symbol = merge_key,
            stringsAsFactors = FALSE
        )
        gene_mapping <- rbind(rna_rows, prot_rows)
    }

    list(
        mae = mae,
        harmonized_omics = harmonized_omics,
        metadata = as.data.frame(SummarizedExperiment::colData(mae)),
        common_samples = colnames(mae),
        gene_mapping = gene_mapping
    )
}
