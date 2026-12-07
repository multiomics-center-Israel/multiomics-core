# R/pipeline/metabolomics/00_pipe_metabolomics.R
#
# {targets} assembly for metabolomics.
#
# ── Conditional DAG ──────────────────────────────────────────────────────────
#
# The pipeline is controlled by preprocessing$chosen_norm in config:
#
#   chosen_norm = NULL  → Review mode (QC path):
#     base_targets + qc_targets → met_qc_summary_report (endpoint)
#
#   chosen_norm = "tss"|"median"|"pqn"  → Analysis mode (full pipeline):
#     base_targets + analysis_targets → metab_report (endpoint)
#
# ── Scale Contract ────────────────────────────────────────────────────────────
#
#   met_raw      (Linear)
#          └─ met_filtered (Linear) ─────────────────────────────┐
#               └─ met_log (Log2)                               │ (linear feed)
#                    ├─ met_norm_median  (Log2, log-shift)      │
#                    │                                          │
#                    │    ┌─ met_norm_tss  (Log2) ←─────────────┤
#                    │    ├─ met_norm_pqn  (Log2) ←─────────────┘
#                    │    │
#                    │    ├─ met_norm_comparison  (file: datasets/)
#                    │    │
#                    └────┴──── [chosen_norm] ──→ met_corrected
#                                                      └─ metab_pre (adapter)
#
# ── QC Layer (review mode only — leaf nodes) ─────────────────────────────────
#
#   met_qc_cfg  (derived: config$modes$metabolomics$qc)
#     ├─ met_log_qc          (file: qc/log/)
#     ├─ met_norm_tss_qc     (file: qc/norm_tss/)
#     ├─ met_norm_median_qc  (file: qc/norm_median/)
#     ├─ met_norm_pqn_qc     (file: qc/norm_pqn/)
#     └─ met_qc_comparison   (file: qc/comparison/)
#
# ── Downstream (analysis mode only) ─────────────────────────────────────────
#
#   metab_qc_pre_obj, metab_de_res, metab_feature_sel_res,
#   metab_enrichment_res, metab_standard_outputs,
#   metab_shiny_payload, metab_report


pipe_metabolomics <- function(chosen_norm = NULL) {

    # -- Validate chosen_norm at plan-definition time --------------------------
    valid_norms <- c("tss", "median", "pqn", "eigenms", "eigenms_forced", "bio_factor")
    if (!is.null(chosen_norm)) {
        chosen_norm <- tolower(chosen_norm)
        if (!chosen_norm %in% valid_norms) {
            stop(sprintf(
                "pipe_metabolomics: chosen_norm = '%s' is not valid. Must be NULL or one of: %s",
                chosen_norm, paste(valid_norms, collapse = ", ")
            ))
        }
    }

    review_mode <- is.null(chosen_norm)

    # ==================================================================
    # BASE TARGETS — always included (both modes)
    # ==================================================================
    base_targets <- list(

        # ------------------------------------------------------------------
        # Output directory (shared by all met_* and metab_* targets)
        # ------------------------------------------------------------------
        tar_target(
            metab_out_dir,
            {
                d <- get_mode_out_dir(run_dir, "metabolomics")
                ensure_dir(d)
                d
            },
            format = "file"
        ),

        # ------------------------------------------------------------------
        # Declare input files as a file target (invalidates on file change)
        #
        # For "multi_level": returns a vector of all level file paths in the
        # directory.  {targets} hashes each path and its contents, so adding,
        # removing, or modifying any level file invalidates this target and
        # every downstream met_* node.
        #
        # Strict [[ ]] indexing is used for "data" and "data_dir" to prevent
        # R partial-matching from resolving one key to the other.
        # ------------------------------------------------------------------
        tar_target(
            metab_input_files,
            {
                cfg <- config$modes$metabolomics
                fmt <- cfg$input[["format"]] %||% "cd_raw"

                # Helper: if a source path exists but the expected destination
                # does not, copy the file to the destination automatically.
                # This lets users supply full absolute paths (e.g. Dropbox) in
                # the config without manually copying files each time.
                ensure_input_file <- function(src) {
                    dest <- resolve_raw_path(config,
                                             cfg$files[[
                                                 if (src == cfg$files[["data"]]) "data"
                                                 else if (src == cfg$files[["metadata"]]) "metadata"
                                                 else basename(src)
                                             ]])
                    if (!file.exists(dest) && file.exists(src)) {
                        dir.create(dirname(dest), recursive = TRUE,
                                   showWarnings = FALSE)
                        file.copy(src, dest, overwrite = FALSE)
                        message("Auto-copied input file to: ", dest)
                    }
                    dest
                }

                paths <- if (fmt == "multi_level") {
                    dir_path <- resolve_raw_path(config, cfg$files[["data_dir"]])
                    pattern  <- cfg$input[["level_pattern"]] %||% "\\.xlsx$"
                    sort(list.files(dir_path, pattern = pattern,
                                    full.names = TRUE, recursive = FALSE))
                } else {
                    raw_data <- cfg$files[["data"]]
                    dest     <- resolve_raw_path(config, raw_data)
                    if (!file.exists(dest) && file.exists(raw_data)) {
                        dir.create(dirname(dest), recursive = TRUE,
                                   showWarnings = FALSE)
                        file.copy(raw_data, dest, overwrite = FALSE)
                        message("Auto-copied data file to: ", dest)
                    }
                    dest
                }

                meta_path <- cfg$files[["metadata"]]
                if (!is.null(meta_path) && nzchar(meta_path)) {
                    dest_meta <- resolve_raw_path(config, meta_path)
                    if (!file.exists(dest_meta) && file.exists(meta_path)) {
                        dir.create(dirname(dest_meta), recursive = TRUE,
                                   showWarnings = FALSE)
                        file.copy(meta_path, dest_meta, overwrite = FALSE)
                        message("Auto-copied metadata file to: ", dest_meta)
                    }
                    paths <- c(paths, dest_meta)
                }

                sm_path <- cfg$files[["sample_map"]]
                if (!is.null(sm_path) && nzchar(sm_path))
                    paths <- c(paths, resolve_raw_path(config, sm_path))

                paths
            },
            format = "file"
        ),

        # ------------------------------------------------------------------
        # metab_inputs: raw loaded inputs object (for Shiny payload)
        # ------------------------------------------------------------------
        tar_target(
            metab_inputs,
            {
                metab_input_files
                load_metabolomics_inputs(config)
            }
        ),

        # ==================================================================
        # met_* PREPROCESSING DAG
        # ==================================================================

        # met_raw: parse + sample filter + align metadata
        # Scale: Linear
        tar_target(
            met_raw,
            mod_met_raw(metab_inputs, config)
        ),

        # met_dedup_log: audit table of features dropped during cross-level
        # deduplication. NULL for single-level inputs. Can be written to CSV or
        # included in the HTML report via met_raw$duplicate_log.
        tar_target(
            met_dedup_log,
            met_raw$duplicate_log
        ),

        # met_filtered: threshold-based feature + sample removal
        # Scale: Linear
        tar_target(
            met_filtered,
            mod_met_filtered(met_raw, config)
        ),

        # met_missingness_stats: per-feature + per-sample missingness statistics
        # computed on the filtered matrix. Consumed by metab_pre$info$missingness
        # for reports and Shiny payloads. Basic counts only — no MNAR/MAR
        # classification (that machinery was removed; see 08_missingness.R
        # history if the classification is needed later).
        tar_target(
            met_missingness_stats,
            {
                mat        <- met_filtered$mat
                sample_col <- met_raw$sample_col

                # Per-feature missingness
                feat_n_miss   <- rowSums(is.na(mat))
                feat_pct_miss <- if (ncol(mat) > 0) feat_n_miss / ncol(mat) else numeric(nrow(mat))
                stats_df <- data.frame(
                    feature_id  = rownames(mat),
                    n_missing   = feat_n_miss,
                    pct_missing = feat_pct_miss,
                    stringsAsFactors = FALSE
                )

                # Per-sample missingness
                samp_n_miss   <- colSums(is.na(mat))
                samp_pct_miss <- if (nrow(mat) > 0) samp_n_miss / nrow(mat) else numeric(ncol(mat))
                samp_miss_df  <- data.frame(
                    sample_id   = colnames(mat),
                    n_missing   = samp_n_miss,
                    pct_missing = samp_pct_miss,
                    stringsAsFactors = FALSE
                )
                colnames(samp_miss_df)[1] <- sample_col

                list(
                    stats_df     = stats_df,
                    samp_miss_df = samp_miss_df
                )
            }
        ),

        # met_log: log2 transform (pseudocount from config)
        # Scale: Log2  ← canonical pre-norm log target for Median
        tar_target(
            met_log,
            mod_met_log(met_filtered, config)
        ),

        # ── Normalization targets ─────────────────────────────────────────
        #
        # Scale Contract enforcement:
        #   TSS and PQN are multiplicative operations → must receive Linear input.
        #   Both are wired from met_filtered (Linear); mod_met_normalize_linear()
        #   applies normalization first, then log2-transforms the result.
        #
        #   Median normalization on Log2 data is a log-shift (subtraction), not
        #   a multiplication → wired from met_log (Log2); mod_met_normalize_log()
        #   performs sweep(mat, 2, col_medians - global_median, "-").

        tar_target(
            met_norm_tss,
            mod_met_normalize_linear(met_filtered, method = "tss", config = config)
        ),

        tar_target(
            met_norm_median,
            mod_met_normalize_log(met_log, config = config)
        ),

        tar_target(
            met_norm_pqn,
            mod_met_normalize_linear(met_filtered, method = "pqn", config = config)
        ),

        tar_target(
            met_norm_eigenms,
            mod_met_normalize_eigenms(met_filtered, config = config)
        ),

        tar_target(
            met_norm_eigenms_forced,
            mod_met_normalize_eigenms_forced(met_filtered, config = config)
        ),

        # met_norm_bio_factor: divide by a per-sample biological factor
        # (e.g. cell count) then log2. Returns NULL unless
        # normalization$biological_factor_col is set, so it is harmless for
        # runs that use a data-driven normalization instead.
        tar_target(
            met_norm_bio_factor,
            mod_met_normalize_bio_factor(met_filtered, config = config)
        ),

        # met_norm_comparison: TSV of RSD + PC1 variance for all methods
        # RSD is computed on back-transformed linear values (2^val - pseudocount).
        tar_target(
            met_norm_comparison,
            mod_met_norm_comparison(
                norm_tss    = met_norm_tss,
                norm_median = met_norm_median,
                norm_pqn    = met_norm_pqn,
                logged      = met_log,
                out_dir     = metab_out_dir,
                config      = config
            ),
            format = "file"
        )

    )
    # end base_targets

    # ==================================================================
    # REVIEW MODE (chosen_norm = NULL): QC layer + summary report
    # ==================================================================
    if (review_mode) {
        qc_targets <- list(

            # met_qc_cfg: derived config target.
            # Invalidated only when config$modes$metabolomics$qc changes.
            tar_target(
                met_qc_cfg,
                config$modes$metabolomics$qc %||% list()
            ),

            # met_log_qc: QC suite on the post-log pre-normalization matrix.
            tar_target(
                met_log_qc,
                {
                    .qc_cfg <- met_qc_cfg
                    mod_met_qc_suite(met_log, stage = "log",
                                     out_dir = metab_out_dir, config = config)
                },
                format = "file"
            ),

            tar_target(
                met_norm_tss_qc,
                {
                    .qc_cfg <- met_qc_cfg
                    mod_met_qc_suite(met_norm_tss, stage = "norm_tss",
                                     out_dir = metab_out_dir, config = config)
                },
                format = "file"
            ),

            tar_target(
                met_norm_median_qc,
                {
                    .qc_cfg <- met_qc_cfg
                    mod_met_qc_suite(met_norm_median, stage = "norm_median",
                                     out_dir = metab_out_dir, config = config)
                },
                format = "file"
            ),

            tar_target(
                met_norm_pqn_qc,
                {
                    .qc_cfg <- met_qc_cfg
                    mod_met_qc_suite(met_norm_pqn, stage = "norm_pqn",
                                     out_dir = metab_out_dir, config = config)
                },
                format = "file"
            ),

            tar_target(
                met_norm_eigenms_qc,
                {
                    .qc_cfg <- met_qc_cfg
                    mod_met_qc_suite(met_norm_eigenms, stage = "norm_eigenms",
                                     out_dir = metab_out_dir, config = config)
                },
                format = "file"
            ),

            tar_target(
                met_norm_eigenms_forced_qc,
                {
                    .qc_cfg <- met_qc_cfg
                    mod_met_qc_suite(met_norm_eigenms_forced, stage = "norm_eigenms_forced",
                                     out_dir = metab_out_dir, config = config)
                },
                format = "file"
            ),

            # met_qc_comparison: aggregate benchmark TSV across all QC stages.
            tar_target(
                met_qc_comparison,
                mod_met_qc_comparison_table(
                    log_qc_files              = met_log_qc,
                    tss_qc_files              = met_norm_tss_qc,
                    median_qc_files           = met_norm_median_qc,
                    pqn_qc_files              = met_norm_pqn_qc,
                    eigenms_qc_files          = met_norm_eigenms_qc,
                    eigenms_forced_qc_files   = met_norm_eigenms_forced_qc,
                    out_dir                   = metab_out_dir,
                    config                    = config

                ),
                format = "file"
            ),

            # met_qc_summary_report: standalone normalization review report.
            tar_target(
                met_qc_summary_report,
                mod_met_qc_summary_report(
                    qc_comparison_file = met_qc_comparison,
                    qc_suite_files     = c(met_log_qc,
                                           met_norm_tss_qc,
                                           met_norm_median_qc,
                                           met_norm_pqn_qc,
                                           met_norm_eigenms_qc,
                                           met_norm_eigenms_forced_qc),
                    config  = config,
                    out_dir = metab_out_dir
                ),
                format = "file"
            )
        )

        return(c(base_targets, qc_targets))
    }

    # ==================================================================
    # ANALYSIS MODE (chosen_norm set): full pipeline
    # ==================================================================
    analysis_targets <- list(

        # met_corrected: select chosen_norm, apply optional LOESS drift correction
        tar_target(
            met_corrected,
            mod_met_corrected(
                norm_tss            = met_norm_tss,
                norm_median         = met_norm_median,
                norm_pqn            = met_norm_pqn,
                logged              = met_log,
                meta                = met_log$meta,
                out_dir             = metab_out_dir,
                config              = config,
                norm_eigenms        = met_norm_eigenms,
                norm_eigenms_forced = met_norm_eigenms_forced,
                norm_bio_factor     = met_norm_bio_factor
            )
        ),

        # metab_pre ADAPTER — bridges met_* targets → existing contract
        tar_target(
            metab_pre,
            {
                pre_cfg  <- config$modes$metabolomics$preprocessing %||% list()
                norm_cfg <- config$modes$metabolomics$normalization  %||% list()

                miss_stats <- met_missingness_stats$stats_df
                miss_samp  <- met_missingness_stats$samp_miss_df

                info <- list(
                    mode            = "metabolomics",
                    n_features_raw  = nrow(met_raw$expr_raw),
                    n_features_filt = nrow(met_filtered$mat),
                    n_samples       = ncol(met_corrected$mat),
                    missingness     = list(
                        per_sample  = stats::setNames(
                            miss_samp$pct_missing,
                            miss_samp[[met_raw$sample_col]]
                        ),
                        per_feature = stats::setNames(
                            miss_stats$pct_missing,
                            miss_stats$feature_id
                        )
                    ),
                    normalization   = met_corrected$info$normalization,
                    norm_comparison_file = met_norm_comparison,
                    drift           = met_corrected$info[c("drift_applied", "drift_info")]
                )

                # met_corrected may drop QC/pool samples (exclude_after_norm),
                # so its matrix/meta can have fewer samples than the pre-
                # normalization matrices (expr_raw/expr_filt/expr_log, which are
                # built before pool removal). Align every matrix to the final
                # biological sample set so the whole analysis-stage contract is
                # column-consistent (QC-pre plots, enrichment, shiny export, ...).
                bio_ids <- colnames(met_corrected$mat)
                .to_bio <- function(m) {
                    if (is.null(m)) return(m)
                    keep <- bio_ids[bio_ids %in% colnames(m)]
                    m[, keep, drop = FALSE]
                }

                list(
                    expr_raw         = .to_bio(met_raw$expr_raw),
                    expr_filt        = .to_bio(met_filtered$mat),
                    expr_log         = .to_bio(met_log$mat),
                    expr_work        = met_corrected$mat,
                    meta             = met_corrected$meta,
                    row_data         = met_corrected$row_data,
                    # With-QC/pool view for the QC-diagnostics section only.
                    # These retain the pool samples (removed from the biological
                    # matrices above) so the QC section can show With-QC vs
                    # Without-QC. NULL-safe: when no pools were removed these
                    # equal the biological matrices.
                    qc_full          = list(
                        expr_work = met_corrected$mat_with_qc,
                        expr_filt = met_filtered$mat,
                        expr_log  = met_log$mat,
                        meta      = met_corrected$meta_with_qc
                    ),
                    info             = info,
                    normalization_eval = NULL
                )
            }
        ),

        # Stage 1: QC diagnostics
        tar_target(
            metab_qc_pre_obj,
            mod_metabolomics_qc_pre(
                pre     = metab_pre,
                config  = config,
                out_dir = metab_out_dir
            )
        ),

        # Stage 2: DE, feature selection, enrichment
        tar_target(
            metab_de_res,
            mod_metabolomics_de(
                pre     = metab_pre,
                config  = config,
                inputs  = metab_inputs,
                out_dir = metab_out_dir
            )
        ),

        # Stage 2b: second, independent DE fit restricted to configured
        # identification levels (e.g. levels 1 & 2 only), with its own BH/FDR
        # correction — feeds report sections 6-8 (Volcano, DE Results,
        # Metabolite Explorer, Heatmaps, Feature Selection). NULL when no
        # identification_levels$de_levels restriction is configured, or the
        # input has no identification_level column — the report then falls
        # back to metab_de_res (all levels), identical to prior behavior.
        tar_target(
            metab_de_res_display,
            {
                de_levels <- config$modes$metabolomics$identification_levels$de_levels %||% "all"
                has_level_col <- "identification_level" %in% colnames(metab_pre$row_data)
                if (identical(de_levels, "all") || is.null(de_levels) || !has_level_col) {
                    NULL
                } else {
                    subset_ids <- filter_by_level(metab_pre$row_data,
                                                  rownames(metab_pre$expr_work),
                                                  de_levels)
                    mod_metabolomics_de(
                        pre            = metab_pre,
                        config         = config,
                        inputs         = metab_inputs,
                        out_dir        = metab_out_dir,
                        feature_subset = subset_ids,
                        out_subdir     = "levels_display"
                    )
                }
            }
        ),

        # Stage 2: Clustering (hierarchical + optional partition/binary patterns)
        tar_target(
            metab_clustering_obj,
            mod_metabolomics_clustering(
                pre     = metab_pre,
                de_res  = metab_de_res,
                config  = config,
                out_dir = metab_out_dir
            )
        ),

        tar_target(
            metab_feature_sel_res,
            {
                fs_levels <- config$modes$metabolomics$identification_levels$de_levels %||% "all"
                fs_feature_ids <- if (identical(fs_levels, "all") || is.null(fs_levels) ||
                                     !"identification_level" %in% colnames(metab_pre$row_data)) {
                    NULL
                } else {
                    filter_by_level(metab_pre$row_data, rownames(metab_pre$expr_work), fs_levels)
                }
                mod_metabolomics_feature_selection(
                    pre            = metab_pre,
                    config         = config,
                    out_dir        = metab_out_dir,
                    contrast_table = metab_inputs$contrasts,
                    feature_ids    = fs_feature_ids
                )
            }
        ),

        # 2026-11-18: mummichog all-signals input. When
        # enrichment$mummichog$signal_files / signal_dir is set, the Level 1-5
        # CD exports (Best Candidates) are merged into mummichog_signals.csv,
        # preprocessed + DE-tested exactly like the main data, and fed to
        # mummichog only. NULL otherwise (mummichog uses the main data file).
        # The hash target re-checks the files every run so editing/replacing a
        # signal file invalidates the signal set.
        tar_target(
            metab_mummichog_signal_hash,
            {
                .f <- resolve_mummichog_signal_files(config)
                if (length(.f)) unname(tools::md5sum(.f)) else character(0)
            },
            cue = tar_cue(mode = "always")
        ),

        tar_target(
            metab_mummichog_signals,
            {
                metab_mummichog_signal_hash
                build_mummichog_signal_set(config, metab_inputs, metab_out_dir)
            }
        ),

        tar_target(
            metab_enrichment_res,
            mod_metabolomics_enrichment(
                pre            = metab_pre,
                de_res         = metab_de_res,
                config         = config,
                out_dir        = metab_out_dir,
                contrast_table = metab_inputs$contrasts,
                signals        = metab_mummichog_signals
            )
        ),

        tar_target(
            metab_network,
            mod_metabolomics_network(
                de_res  = metab_de_res,
                pre     = metab_pre,
                config  = config,
                out_dir = metab_out_dir
            )
        ),

        # Standardized outputs, final results, Shiny payload, HTML report
        tar_target(
            metab_standard_outputs,
            write_metabolomics_outputs(
                pre     = metab_pre,
                config  = config,
                out_dir = metab_out_dir
            ),
            format = "file"
        ),

        tar_target(
            metab_final_results,
            write_metabolomics_final_results(
                pre            = metab_pre,
                de_res         = metab_de_res,
                config         = config,
                out_dir        = metab_out_dir,
                clustering_res = metab_clustering_obj
            ),
            format = "file"
        ),

        tar_target(
            metab_shiny_payload,
            save_shiny_payload_metabolomics(
                pre            = metab_pre,
                de_res         = metab_de_res,
                inputs         = metab_inputs,
                config         = config,
                pca_res        = metab_qc_pre_obj,
                clustering_res = metab_clustering_obj,
                rf_res         = if (!is.null(metab_feature_sel_res)) metab_feature_sel_res$rf else NULL,
                plsda_res      = if (!is.null(metab_feature_sel_res)) metab_feature_sel_res$plsda else NULL,
                enrichment_res = metab_enrichment_res,
                include_legacy = TRUE,
                out_file       = file.path(metab_out_dir,
                                           "shiny_payload_metabolomics.rds")
            ),
            format = "file"
        ),

        # ---- AI commentary ----
        tar_target(
            metab_commentary,
            mod_metabolomics_commentary(
                de_res     = metab_de_res,
                qc_pre_obj = metab_qc_pre_obj,
                config     = config,
                out_dir    = metab_out_dir
            ),
            format = "file"
        ),

        tar_target(
            metab_report,
            mod_metabolomics_report(
                pre                = metab_pre,
                qc_res             = metab_qc_pre_obj,
                de_res             = metab_de_res,
                de_res_display     = metab_de_res_display,
                clustering_res     = metab_clustering_obj,
                feature_sel_res    = metab_feature_sel_res,
                enrichment_res     = metab_enrichment_res,
                network_res        = metab_network,
                config             = config,
                out_dir            = metab_out_dir,
                qc_comparison_file = NULL,
                qc_suite_files     = NULL,
                commentary_file    = metab_commentary
            ),
            format = "file"
        ), 
        tar_target(
          metab_pipeline_summary,
          generate_metab_pipeline_summary(
            config          = config,
            pre             = metab_pre,
            de_res          = metab_de_res,
            feature_sel_res = metab_feature_sel_res,
            enrichment_res  = metab_enrichment_res,
            run_dir         = metab_out_dir
          ),
          format = "file"
        ),
        
        # ---- PowerPoint summary presentation ----
        tar_target(
          metab_pptx,
          mod_metabolomics_powerpoint(
            pre             = metab_pre,
            qc_res          = metab_qc_pre_obj,
            de_res          = metab_de_res,
            feature_sel_res = metab_feature_sel_res,
            enrichment_res  = metab_enrichment_res,
            config          = config,
            out_dir         = metab_out_dir
          ),
          format = "file"
        )
    )
    

    c(base_targets, analysis_targets)
}
