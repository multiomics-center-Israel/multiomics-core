# R/pipeline/metabolomics/00_pipe_metabolomics.R
#
# {targets} assembly for metabolomics.
#
# ── Conditional DAG ──────────────────────────────────────────────────────────
#
# The pipeline is controlled by:
#   chosen_norm  → preprocessing path (NULL = review QC mode, else analysis mode)
#   skip_outputs → if TRUE, only core targets needed by multiomics are returned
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
# ── Reference files ──────────────────────────────────────────────────────────
#
# `reference_files` carries the fingerprints (md5 by path) of the GMT libraries
# and the HMDB -> KEGG table, taken while the plan is defined
# (metab_reference_fingerprints(), called from _targets.R). They become two
# targets, so that a changed or newly present file reruns what reads it:
#   metab_kegg_mapping_ref    -> met_raw, metab_enrichment_res,
#                                metab_mummichog_sections
#   metab_enrichment_gmt_ref  -> metab_enrichment_res, metab_mummichog_sections
# The mummichog report sections are listed because they read both files
# themselves, to compare mummichog pathways with the identified-metabolite
# enrichment. Mummichog's own model files are not tracked here.
# See R/domain/metabolomics/06q_enrichment_reference_files.R.
pipe_metabolomics <- function(chosen_norm = NULL, skip_outputs = FALSE,
                              mummichog_enabled = FALSE,
                              mummichog_engine = "metaboanalyst",
                              reference_files = list(gmt = character(0),
                                                     mapping = character(0))) {
  # -- Validate chosen_norm at plan-definition time --------------------------
  # "none" = analysis mode on the transform-only matrix (met_log), for tables
  # that arrive already normalized; NULL stays QC-review mode.
  valid_norms <- c("none", "tss", "median", "pqn", "eigenms", "eigenms_forced", "bio_factor")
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
    tar_target(
      metab_out_dir,
      {
        d <- get_mode_out_dir(run_dir, "metabolomics")
        ensure_dir(d)
        d
      },
      format = "file"
    ),
    tar_target(
      metab_input_files,
      {
        cfg <- config$modes$metabolomics
        fmt <- cfg$input[["format"]] %||% "cd_raw"
        paths <- if (fmt == "multi_level") {
          dir_path <- resolve_raw_path(config, cfg$files[["data_dir"]])
          pattern  <- cfg$input[["level_pattern"]] %||% "\\.xlsx$"
          sort(list.files(dir_path, pattern = pattern,
                          full.names = TRUE, recursive = FALSE))
        } else {
          resolve_raw_path(config, cfg$files[["data"]])
        }
        meta_path <- cfg$files[["metadata"]]
        if (!is.null(meta_path) && nzchar(meta_path))
          paths <- c(paths, resolve_raw_path(config, meta_path))
        sm_path <- cfg$files[["sample_map"]]
        if (!is.null(sm_path) && nzchar(sm_path))
          paths <- c(paths, resolve_raw_path(config, sm_path))
        # The contrasts file (read by load_omics_inputs(), under paths.raw) and
        # the pre-computed DE tables (read by load_precomputed_metabolomics_de()
        # through resolve_input_path(), so an absolute path is taken as given).
        # Untracked, editing either would leave metab_de_res -- and everything
        # built from it, the bundle included -- looking up to date.
        ctr_path <- cfg$files[["contrasts"]]
        if (is.character(ctr_path) && length(ctr_path) == 1 && nzchar(ctr_path))
          paths <- c(paths, resolve_raw_path(config, ctr_path))
        de_tables <- unlist(cfg$files[["de_table"]])
        de_tables <- de_tables[is.character(de_tables) & nzchar(de_tables)]
        if (length(de_tables) > 0)
          paths <- c(paths, resolve_input_path(config, de_tables))
        unique(paths)
      },
      format = "file"
    ),
    tar_target(
      metab_inputs,
      {
        metab_input_files
        load_metabolomics_inputs(config)
      }
    ),
    # The HMDB -> KEGG table fills row_data$KEGG in met_raw and is read again by
    # the enrichment stage, so both depend on its fingerprint.
    metab_reference_target("metab_kegg_mapping_ref", reference_files$mapping),
    tar_target(
      met_raw,
      {
        metab_kegg_mapping_ref
        mod_met_raw(metab_inputs, config)
      }
    ),
    tar_target(
      met_dedup_log,
      met_raw$duplicate_log
    ),
    tar_target(
      met_filtered,
      mod_met_filtered(met_raw, config)
    ),
    tar_target(
      met_missingness_stats,
      {
        mat        <- met_filtered$mat
        sample_col <- met_raw$sample_col
        feat_n_miss   <- rowSums(is.na(mat))
        feat_pct_miss <- if (ncol(mat) > 0) feat_n_miss / ncol(mat) else numeric(nrow(mat))
        stats_df <- data.frame(
          feature_id  = rownames(mat),
          n_missing   = feat_n_miss,
          pct_missing = feat_pct_miss,
          stringsAsFactors = FALSE
        )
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
    tar_target(
      met_log,
      mod_met_log(met_filtered, config)
    ),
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
    tar_target(
      met_norm_bio_factor,
      mod_met_normalize_bio_factor(met_filtered, config = config)
    ),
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
  
  # ==================================================================
  # REVIEW MODE (chosen_norm = NULL): QC layer + summary report
  # ==================================================================
  if (review_mode) {
    qc_targets <- list(
      tar_target(
        met_qc_cfg,
        config$modes$metabolomics$qc %||% list()
      ),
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
  # ANALYSIS MODE — Core targets (always needed; multiomics depends on these)
  # ==================================================================
  analysis_core <- list(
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
        list(
          expr_raw         = met_raw$expr_raw,
          expr_filt        = met_filtered$mat,
          expr_log         = met_log$mat,
          expr_work        = met_corrected$mat,
          # Normalized, transformed, not feature-scaled: the DE matrix (#287).
          expr_unscaled    = met_corrected$mat_unscaled,
          meta             = met_corrected$meta,
          row_data         = met_corrected$row_data,
          info             = info,
          normalization_eval = NULL
        )
      }
    ),
    tar_target(
      metab_de_res,
      mod_metabolomics_de(
        pre     = metab_pre,
        config  = config,
        inputs  = metab_inputs,
        out_dir = metab_out_dir
      )
    ),
    tar_target(
      metab_feature_sel_res,
      mod_metabolomics_feature_selection(
        pre     = metab_pre,
        config  = config,
        out_dir = metab_out_dir
      )
    ),
    # The GMT libraries are not read by met_raw, so a changed library reruns
    # enrichment (and the mummichog sections, below) and leaves met_raw alone.
    metab_reference_target("metab_enrichment_gmt_ref", reference_files$gmt),
    tar_target(
      metab_enrichment_res,
      {
        metab_kegg_mapping_ref
        metab_enrichment_gmt_ref
        mod_metabolomics_enrichment(
          pre     = metab_pre,
          de_res  = metab_de_res,
          config  = config,
          out_dir = metab_out_dir,
          inputs  = metab_inputs
        )
      }
    )
  )
  
  # ==================================================================
  # ANALYSIS MODE — Output targets (skipped when multiomics is active)
  # ==================================================================
  # Pinned mummichog v2 stage (06c/05b), opt-in via
  # modes.metabolomics.enrichment.mummichog.enabled. Added to the CORE targets so
  # it also runs in multiomics mode (as the previous engine did), but only when
  # enabled — a disabled config never needs the Python venv. Runs on the built-in
  # human_mfn model by default; a custom model via model_ref/model_json (06d)
  # overrides it (required for non-human organisms).
  #
  # Its report sections and their standalone exports (05c) are core for the same
  # reason: they are the stage's analytical outputs, so they belong with the
  # stage rather than with the HTML report that happens to display them.
  if (isTRUE(mummichog_enabled)) {
    analysis_core <- c(analysis_core, list(
      # Per-contrast run as ONE format = "file" target: mod_mummichog_pinned()
      # runs mummichog for every contrast (into mummichog_pinned/<contrast>/) and
      # returns the flat list of every produced file (mcg result trees incl.
      # mcg_modularanalysis_*, inputs, id-maps, manifests). Keeping the
      # side-effecting run as the file-target command means {targets} re-runs the
      # whole stage if any tracked output is deleted (self-healing).
      #
      # The engine is chosen at plan-definition time (mmc_engine() on
      # modes.metabolomics.enrichment.mummichog.engine): metaboanalyst (05d,
      # the MetaboAnalyst-compatible engine, also the default when the key
      # is absent) or python (the same call as before). Both fill this one
      # target and write under mummichog_pinned/, so every downstream target
      # reads either the same way.
      #
      # Both commands name metab_mummichog_engine_info first. Neither stage
      # reads it: the dependency only orders the two, so the selection is on
      # disk before any engine work that can stop the pipeline. Without it a
      # stage that failed first would leave no record, or the previous run's
      # record naming another engine.
      if (identical(mummichog_engine, "metaboanalyst")) {
        tar_target(
          metab_mummichog_pinned_files,
          {
            .engine_info <- metab_mummichog_engine_info
            mod_mummichog_metaboanalyst(
              pre     = metab_pre,
              de_res  = metab_de_res,
              config  = config,
              out_dir = metab_out_dir
            )
          },
          format = "file"
        )
      } else {
        tar_target(
          metab_mummichog_pinned_files,
          {
            .engine_info <- metab_mummichog_engine_info
            mod_mummichog_pinned(
              pre     = metab_pre,
              de_res  = metab_de_res,
              config  = config,
              out_dir = metab_out_dir
            )
          },
          format = "file"
        )
      },
      # Which engine the config selected and whether it named it or took the
      # default (06n). The config snapshot holds the config as written, so a
      # defaulted engine is recorded only here. Built before the stage above.
      tar_target(
        metab_mummichog_engine_info,
        write_mummichog_engine_info(config = config, out_dir = metab_out_dir),
        format = "file"
      ),
      # Report-facing pathways: read each contrast's pathway table back from the
      # tracked files (grouped by contrast dir). Always-defined so the report
      # target depends on one stable symbol (NULL in the disabled branch below).
      tar_target(
        metab_mummichog_report_pathways,
        read_mummichog_pathways_by_contrast(metab_mummichog_pinned_files)
      ),
      # Report-facing file list: the same tracked paths under a stable symbol
      # the report target can depend on in both branches. The supporting-
      # evidence layer (06f) reads the EmpiricalCompound tables from these; the
      # pathway tables above do not carry them.
      #
      # format = "file" here too, not just upstream: as an ordinary target this
      # would hash the path vector rather than the files, so a rerun that
      # rewrote an EmpiricalCompound table without renaming it would leave this
      # target's hash -- and therefore metab_report -- unchanged, and the report
      # would keep serving the previous run's evidence.
      tar_target(
        metab_mummichog_report_files,
        metab_mummichog_pinned_files,
        format = "file"
      ),
      # Per-contrast report sections (05c -> 06e): the ORA plot and table, the
      # complementary GSEA and the supporting evidence, built once. A target of
      # its own rather than a step inside the report module, so the exports
      # below and the HTML report consume the SAME sections instead of each
      # rebuilding them -- which also keeps the embedded plot and the exported
      # PNG from drifting apart. Writes nothing. Holds ggplot objects, so it is
      # transient in memory; the store keeps them as RDS.
      #
      # The two reference targets are named here, not left to arrive through
      # metab_enrichment_res or metab_pre: the sections read the GMT libraries
      # (which pathways are comparable) and the HMDB -> KEGG table (the evidence
      # layer) themselves, and neither upstream value has to change when a file
      # does -- enrichment switched off stays NULL whatever the GMT says.
      tar_target(
        metab_mummichog_sections,
        {
          metab_kegg_mapping_ref
          metab_enrichment_gmt_ref
          mod_mummichog_sections(
            pathways = metab_mummichog_report_pathways,
            files    = metab_mummichog_report_files,
            pre      = metab_pre,
            de_res   = metab_de_res,
            config   = config,
            enrichment_res = metab_enrichment_res
          )
        },
        memory = "transient"
      ),
      # The sections' standalone exports. In the CORE targets beside the stage
      # that produced them, not in the outputs block, because they are
      # analytical artefacts rather than report furniture: they used to be
      # written inside mod_metabolomics_report(), which made them conditional on
      # `rmarkdown` and absent in multiomics mode (issue #306). A leaf -- nothing
      # consumes it -- and format = "file" so a deleted export rebuilds just this
      # target, without re-running the GSEA permutations behind it.
      tar_target(
        metab_mummichog_exports,
        mod_mummichog_exports(
          sections = metab_mummichog_sections,
          files    = metab_mummichog_report_files,
          out_dir  = metab_out_dir
        ),
        format = "file"
      )
    ))
  } else {
    analysis_core <- c(analysis_core, list(
      tar_target(metab_mummichog_report_pathways, NULL),
      tar_target(metab_mummichog_report_files, NULL),
      # Stable symbol for the report target in both branches; no exports target
      # here, because a disabled stage has nothing to export.
      tar_target(metab_mummichog_sections, NULL)
    ))
  }

  if (skip_outputs) {
    return(c(base_targets, analysis_core))
  }
  
  analysis_outputs <- list(
    # Omics bundle: this run's finished scientific objects (preprocessing, DE,
    # enrichment, mummichog results), packaged for later integration
    # (R/core/20_omics_bundle.R). Written next to the Results_<name>_<round>
    # folder, as <paths.out>/bundles/metabolomics/<id>/, where a rerun of the
    # round does not overwrite it. A leaf: nothing reads it, so it cannot
    # change any analysis, report or output.
    #
    # Same contract as rna_bundle and prot_bundle: complete when its scientific
    # inputs are available and its own integrity checks pass. It does not wait
    # for the reporting targets and does not certify them. error = "continue":
    # a failed bundle write is recorded as an errored target without stopping
    # reporting, nothing is published (staged write, checksums last), the
    # target is retried on the next tar_make(), and run.R reports it. The two
    # mummichog targets are NULL when mummichog is disabled.
    tar_target(
      metab_bundle,
      write_omics_bundle(
        parts      = build_metabolomics_bundle_parts(
          pre                = metab_pre,
          de_res             = metab_de_res,
          enrichment_res     = metab_enrichment_res,
          mummichog_pathways = metab_mummichog_report_pathways,
          mummichog_sections = metab_mummichog_sections,
          config             = config
        ),
        info       = omics_bundle_info(config, "metabolomics"),
        root       = dirname(get_run_out_dir(config)),
        provenance = bundle_provenance()
      ),
      format = "file",
      error  = "continue"
    ),
    tar_target(
      metab_qc_pre_obj,
      mod_metabolomics_qc_pre(
        pre     = metab_pre,
        config  = config,
        out_dir = metab_out_dir
      )
    ),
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
      metab_network,
      mod_metabolomics_network(
        de_res  = metab_de_res,
        pre     = metab_pre,
        config  = config,
        out_dir = metab_out_dir
      )
    ),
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
        clustering_res = metab_clustering_obj,
        inputs         = metab_inputs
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
        xlsx_files     = metab_final_results,
        # The sections the HTML report renders, so the app gets the same
        # ORA and GSEA objects without anything being computed again.
        mummichog_sections = metab_mummichog_sections,
        out_file       = file.path(metab_out_dir,
                                   sprintf("shiny_payload_metabolomics_%s.rds",
                                           get_run_name(config)))
      ),
      format = "file"
    ),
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
        clustering_res     = metab_clustering_obj,
        feature_sel_res    = metab_feature_sel_res,
        enrichment_res     = metab_enrichment_res,
        network_res        = metab_network,
        config             = config,
        out_dir            = metab_out_dir,
        qc_comparison_file = NULL,
        qc_suite_files     = NULL,
        commentary_file    = metab_commentary,
        mummichog_sections = metab_mummichog_sections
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

  c(base_targets, analysis_core, analysis_outputs)
}


#' A target whose command is a fingerprint
#'
#' The fingerprint is written into the command as a literal, so a different
#' fingerprint is a different command and {targets} reruns the target. Its value
#' is the fingerprint itself, which downstream targets depend on.
#'
#' @param name Target name.
#' @param fingerprint Named character vector from
#'   \code{fingerprint_reference_files()} (may be empty).
#' @return A target object.
metab_reference_target <- function(name, fingerprint) {
    fingerprint <- fingerprint %||% character(0)
    if (!is.character(fingerprint) ||
        (length(fingerprint) > 0 && is.null(names(fingerprint)))) {
        stop("metab_reference_target(): 'fingerprint' must be a named character ",
             "vector (md5 by path) or empty; got ", class(fingerprint)[1], ".")
    }
    command <- if (length(fingerprint) == 0) {
        quote(character(0))
    } else {
        as.call(c(as.name("c"), as.list(fingerprint)))
    }
    targets::tar_target_raw(name, command)
}
