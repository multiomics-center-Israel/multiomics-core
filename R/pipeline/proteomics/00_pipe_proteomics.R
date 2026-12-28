# R/pipeline/proteomics/00_pipe_proteomics.R
pipe_proteomics <- function(skip_outputs = FALSE) {
  # ---- Core targets — always needed (multiomics depends on these) ----
  targets <- list(
    # ---- output dir ----
    # An ordinary value, not format = "file": the targets below write into
    # this folder, so tracking its contents would rerun everything downstream
    # on each run. A target's own output files are tracked by that target.
    tar_target(
      prot_out_dir,
      {
        d <- get_mode_out_dir(run_dir, "proteomics")
        ensure_dir(d)
        d
      }
    ),
    
    # ---- declare input files as file targets (so changes retrigger) ----
    tar_target(
      prot_input_files,
      {
        cfg <- config$modes$proteomics
        is_preprocessed <- identical(cfg$input$format, "preprocessed")
        paths <- c(
          resolve_raw_path(config, cfg$files$metadata),
          resolve_raw_path(config, cfg$files$contrasts)
        )
        if (is_preprocessed) {
          pp <- cfg$files$preprocessed_protein %||% ""
          if (nzchar(pp)) paths <- c(paths, resolve_raw_path(config, pp))
        } else {
          paths <- c(paths, resolve_raw_path(config, cfg$files$protein))
          if (nzchar(cfg$files$sample_map %||% ""))
            paths <- c(paths, resolve_raw_path(config, cfg$files$sample_map))
        }
        # Pre-computed DE tables are read by load_precomputed_proteomics_de()
        # (one file per contrast, or one wide file). Untracked, editing one
        # would leave prot_de_res -- and every result and bundle built from
        # it -- looking up to date with the old values.
        de_tables <- unlist(cfg$files$de_table)
        for (rel in de_tables) {
          if (is.character(rel) && nzchar(rel)) {
            paths <- c(paths, resolve_raw_path(config, rel))
          }
        }
        unique(paths)
      },
      format = "file"
    ),
    
    # ---- load inputs (forced dependency on prot_input_files) ----
    tar_target(
      prot_inputs,
      {
        prot_input_files
        load_proteomics_inputs(config)
      }
    ),
    
    # ---- preprocess ----
    tar_target(
      prot_pre_raw,
      preprocess_proteomics(prot_inputs, config)
    ),

    # ---- batch correction (no-op unless configured; see
    #      modes.proteomics.batch_correction). Downstream consumes prot_pre. ----
    tar_target(
      prot_pre,
      mod_proteomics_batch_correction(
        pre     = prot_pre_raw,
        config  = config,
        verbose = TRUE
      )
    ),

    # ---- DE ----
    tar_target(
      prot_de_res,
      mod_proteomics_de(
        pre     = prot_pre,
        inputs  = prot_inputs,
        config  = config,
        verbose = TRUE
      )
    ),

    # ---- Pathway enrichment (multiomics depends on this) ----
    tar_target(
      prot_pathway_res,
      mod_proteomics_pathway(
        de_res  = prot_de_res,
        pre     = prot_pre,
        config  = config,
        out_dir = prot_out_dir
      )
    )
  )
  
  # ---- Single-omics outputs — skipped when multiomics pipeline is active ----
  if (!skip_outputs) {
    targets <- c(targets, list(
      # ---- QC pre ----
      tar_target(
        prot_qc_pre_obj,
        mod_proteomics_qc_pre(
          pre     = prot_pre,
          config  = config,
          out_dir = prot_out_dir
        )
      ),
      
      # ---- Before/after batch-correction PCA (no-op unless a correction ran) ----
      tar_target(
        prot_batch_pca_file,
        mod_proteomics_batch_pca(
          pre_raw = prot_pre_raw,
          pre     = prot_pre,
          config  = config,
          out_dir = prot_out_dir
        )
      ),

      # ---- QC post ----
      tar_target(
        prot_qc_post_obj,
        mod_proteomics_qc_post(
          pre          = prot_pre,
          de_res       = prot_de_res,
          config       = config,
          out_dir      = prot_out_dir,
          de_source    = config$modes$proteomics$qc_post$de_source %||% "summary"
        )
      ),
      
      # ---- clustering (needed for excel_order) ----
      tar_target(
        prot_clustering_obj,
        mod_proteomics_clustering(
          pre     = prot_pre,
          de_res  = prot_de_res,
          config  = config,
          out_dir = prot_out_dir
        )
      ),
      
      # ---- Before/after batch-correction figures as R objects for the Shiny
      #      payload (NULL unless a correction ran). prot_batch_pca_file writes
      #      a file only, so its plots cannot be read from it. ----
      tar_target(
        prot_batch_qc_obj,
        mod_proteomics_batch_qc_payload(
          pre_raw    = prot_pre_raw,
          pre        = prot_pre,
          de_res     = prot_de_res,
          config     = config,
          qc_pre_obj = prot_qc_pre_obj
        )
      ),

      # ---- unified exports (TSV, Excel, Shiny payload) ----
      tar_target(
        prot_exports,
        mod_proteomics_exports(
          pre            = prot_pre,
          de_res         = prot_de_res,
          inputs         = prot_inputs,
          config         = config,
          qc_pre_obj     = prot_qc_pre_obj,
          clustering_res = prot_clustering_obj,
          out_dir        = prot_out_dir,
          batch_qc       = prot_batch_qc_obj
        )
      ),
      
      # ---- Enrichment on the Rubin-pooled ranking (opt-in; not consumed
      #      by multiomics, which reads prot_pathway_res) ----
      tar_target(
        prot_pathway_pooled_res,
        mod_proteomics_pathway_pooled(
          de_res  = prot_de_res,
          pre     = prot_pre,
          config  = config,
          out_dir = prot_out_dir
        )
      ),

      # ---- Omics bundle: this run's finished scientific objects
      #      (preprocessing, DE with its imputations, enrichment), packaged for
      #      later integration (R/core/20_omics_bundle.R). Written next to the
      #      Results_<name>_<round> folder, as <paths.out>/bundles/proteomics/<id>/,
      #      where a rerun of the round does not overwrite it. A leaf: nothing
      #      reads it, so it cannot change any analysis, report or output.
      #
      #      Same contract as rna_bundle: complete when its scientific inputs
      #      are available and its own integrity checks pass. It does not wait
      #      for the reporting targets and does not certify them. error =
      #      "continue": a failed bundle write is recorded as an errored target
      #      without stopping reporting, nothing is published (staged write,
      #      checksums last), the target is retried on the next tar_make(), and
      #      run.R reports it, since tar_make() returns normally in that case. ----
      tar_target(
        prot_bundle,
        write_omics_bundle(
          parts      = build_proteomics_bundle_parts(
            pre                = prot_pre,
            de_res             = prot_de_res,
            pathway_res        = prot_pathway_res,
            pathway_pooled_res = prot_pathway_pooled_res,
            config             = config
          ),
          info       = omics_bundle_info(config, "proteomics"),
          root       = dirname(get_run_out_dir(config)),
          provenance = bundle_provenance()
        ),
        format = "file",
        error  = "continue"
      ),

      # ---- PPI network analysis ----
      tar_target(
        prot_ppi_res,
        mod_proteomics_ppi(
          de_res  = prot_de_res,
          pre     = prot_pre,
          config  = config,
          out_dir = prot_out_dir
        )
      ),
      
      # ---- Advanced statistics ----
      tar_target(
        prot_adv_stats,
        mod_proteomics_advanced_stats(
          de_res  = prot_de_res,
          pre     = prot_pre,
          inputs  = prot_inputs,
          config  = config,
          out_dir = prot_out_dir
        )
      ),
      
      # ---- Executive summary ----
      tar_target(
        prot_exec_summary,
        mod_proteomics_executive_summary(
          de_res      = prot_de_res,
          pathway_res = prot_pathway_res,
          qc_pre_obj  = prot_qc_pre_obj,
          pre         = prot_pre,
          config      = config,
          out_dir     = prot_out_dir,
          ppi_res     = prot_ppi_res,
          adv_stats   = prot_adv_stats
        )
      ),
      
      # Proteomics HTML report
      tar_target(
        prot_report,
        {
          force(prot_qc_post_obj)
          force(prot_pathway_res)
          force(prot_pathway_pooled_res)
          force(prot_ppi_res)
          force(prot_adv_stats)
          force(prot_exec_summary)
          force(prot_exports)
          force(prot_batch_pca_file)
          render_proteomics_report(
            run_dir     = prot_out_dir,
            config      = config,
            config_file = config_file
          )
        },
        format = "file"
      ),
      
      # Pipeline summary — dark-themed workflow overview HTML
      tar_target(
        prot_pipeline_summary,
        {
          force(prot_report)
          mod_proteomics_pipeline_summary(
            config      = config,
            pre         = prot_pre,
            de_res      = prot_de_res,
            pathway_res = prot_pathway_res,
            run_dir     = run_dir
          )
        },
        format = "file"
      )
    ))
  }
  
  targets
}