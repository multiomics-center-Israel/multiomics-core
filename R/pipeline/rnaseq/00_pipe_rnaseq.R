pipe_rnaseq <- function(skip_outputs = FALSE) {
  # ---- Core targets — always needed (multiomics depends on these) ----
  targets <- list(
    # ---- declare input files as file targets (so changes retrigger) ----
    # Mirrors prot_input_files / metab_input_files. Without this the RNA counts,
    # metadata, contrasts and annotation were untracked, so editing any of them
    # left the pipeline believing it was up to date and the run silently kept
    # the previous results.
    #
    # Deliberately not a second opinion about which files are required: this
    # collects the configured paths and load_omics_inputs() remains the one
    # place that decides what RNA actually needs, which differs by input route
    # (counts / txi / preprocessed_counts).
    tar_target(
      rna_input_files,
      {
        files <- config$modes$rna$files
        paths <- character(0)
        for (nm in names(files)) {
          rel <- files[[nm]]
          # Scalar character entries, as load_omics_inputs() takes them: skips
          # flags (is_logtransformed) and multi-value keys, which are picked up
          # separately below where they are read separately too.
          if (is.null(rel) || !is.character(rel) || length(rel) != 1 ||
              !nzchar(rel)) {
            next
          }
          abs <- resolve_raw_path(config, rel)
          if (dir.exists(abs)) next   # directory entries (e.g. data_dir)
          paths <- c(paths, abs)
        }

        # de_table does not come through load_omics_inputs() at all -- that
        # loader skips multi-value keys -- and load_precomputed_rna_de() reads
        # it directly and supports a list of tables, one per contrast. Left out,
        # editing one of a set of pre-computed DE tables would leave this branch
        # looking up to date, which is the staleness this target exists to stop.
        de_tables <- files$de_table
        if (is.list(de_tables)) de_tables <- unlist(de_tables)
        for (rel in de_tables) {
          if (!is.character(rel) || !nzchar(rel)) next
          paths <- c(paths, resolve_raw_path(config, rel))
        }

        unique(paths)
      },
      format = "file"
    ),

    # ---- load inputs (forced dependency on rna_input_files) ----
    tar_target(
      rna_inputs,
      {
        rna_input_files
        load_rna_inputs(config)
      }
    ),
    # Optional annotation inputs (NULL if not configured).
    # These read config$modes$rna$files directly rather than going through
    # rna_inputs, so they need the file dependency of their own -- otherwise
    # editing the annotation or trinotate file rebuilds rna_inputs while these
    # two keep serving the cached objects built from the old file.
    tar_target(
      rna_annot,
      {
        rna_input_files
        load_and_process_annotation(config)
      }
    ),
    tar_target(
      rna_trinotate_main,
      {
        rna_input_files
        load_and_process_trinotate(config)
      }
    ),
    tar_target(rna_pre, preprocess_rna(rna_inputs, config, gene_lengths = NULL, verbose = TRUE)),
    tar_target(rna_out_dir, get_mode_out_dir(run_dir, "rna")),
    tar_target(rna_de_res, mod_rnaseq_de(rna_pre, rna_inputs, config, verbose = TRUE)),
    # Enrichment/gene_annotation.csv (gene symbols for the report and for
    # de_integration), from the annotation file. Declared here, before the
    # single-omics / multiomics split, so both graphs have it. It is the only
    # writer: the online enrichment route hands its own annotation over through
    # rna_pathway_res. format = "file" so that a deleted or edited copy is
    # rebuilt; with no symbols to write it returns character(0).
    tar_target(
      rna_gene_annotation,
      write_rna_gene_annotation(
        de_res      = rna_de_res,
        annot       = rna_annot,
        config      = config,
        out_dir     = rna_out_dir,
        pathway_res = rna_pathway_res
      ),
      format = "file"
    )
  )

  # ---- Pathway / enrichment (multiomics depends on this) ----
  # One stable target; its clustering input depends on the run mode:
  #   - multiomics (skip_outputs = TRUE): clustering is NOT produced, so pass
  #     clustering_res = NULL -> GSEA only, cluster-based ORA skipped with a warning.
  #   - single-omics (skip_outputs = FALSE): clustering_res = rna_clustering_obj
  #     -> GSEA + cluster-based ORA (target defined in the outputs block below).
  if (skip_outputs) {
    targets <- c(targets, list(
      tar_target(
        rna_pathway_res,
        mod_rnaseq_pathway(
          de_res         = rna_de_res,
          pre            = rna_pre,
          config         = config,
          out_dir        = rna_out_dir,
          clustering_res = NULL
        )
      )
    ))
    return(targets)
  }

  # ---- Single-omics outputs — skipped when multiomics pipeline is active ----
  if (!skip_outputs) {
    targets <- c(targets, list(
      tar_target(
        rna_qc_pre_obj,
        mod_rnaseq_qc_pre(
          pre     = rna_pre,
          config  = config,
          out_dir = rna_out_dir
        )
      ),
      # Batch-corrected copies of the display matrices (modes.rna.batch_correction).
      # A target of its own: rna_pre is not modified and stays the DE input, and
      # with the block absent or disabled this is list(ran = FALSE). It also
      # decides, once, whether the corrected values are canonical
      # (resolve_rna_batch_canonical()); select_rna_canonical() applies that
      # decision and nothing else re-derives it.
      tar_target(
        rna_batch_corrected,
        compute_rna_batch_correction(rna_pre, config)
      ),
      # The pre that the clustering and the Shiny payload use: rna_pre with the
      # corrected analysis matrix when the corrected values are canonical, else
      # rna_pre itself (same value, so nothing downstream rebuilds). Never DE,
      # Excel or GSEA input: those keep rna_pre.
      tar_target(
        rna_pre_canonical,
        select_rna_canonical(rna_pre, rna_corrected_pre(rna_pre, rna_batch_corrected),
                             rna_batch_corrected)
      ),
      # PCA, 3D PCA and sample distance heatmap of the corrected QC matrix, as
      # R objects (NULL when no correction ran): the canonical QC objects of the
      # payload when the corrected values are canonical, otherwise the
      # corrected side of batch_qc. Built once for both.
      tar_target(
        rna_qc_corrected_obj,
        mod_rnaseq_qc_corrected(rna_pre, rna_batch_corrected, config, rna_qc_pre_obj)
      ),
      # Corrected matrix + the record of what ran. Also runs when nothing was
      # corrected, to remove both from a reused output directory; it then
      # returns character(0), which a file target accepts. format = "file" so
      # that a deleted export or record is rewritten: the report reads the
      # record as its evidence that a correction ran.
      tar_target(
        rna_batch_corr_files,
        write_rna_batch_correction(
          rna_batch_corrected,
          create_legacy_output_dirs(rna_out_dir)$datasets
        ),
        format = "file"
      ),
      # Before/after QC: the batch-corrected side. The uncorrected side is the
      # output of rna_qc_pre_obj / rna_qc_post_obj, which is why this waits for
      # them: the report shows both sides together. format = "file" so that a
      # deleted plot is redrawn; with no correction it returns character(0).
      tar_target(
        rna_batch_qc_files,
        {
          force(rna_qc_pre_obj)
          force(rna_qc_post_obj)
          mod_rnaseq_batch_qc(
            pre             = rna_pre,
            batch_corrected = rna_batch_corrected,
            de_res          = rna_de_res,
            config          = config,
            out_dir         = rna_out_dir
          )
        },
        format = "file"
      ),
      # The canonical clustering (run before outputs to provide excel_order):
      # on the batch-corrected values when they are canonical, behind the
      # Excel order, the cluster-based ORA and the Shiny payload. Its titles
      # say which values were clustered, from the record of what ran.
      tar_target(
        rna_clustering_obj,
        mod_rnaseq_clustering(
          pre = rna_pre_canonical,
          de_res = rna_de_res,
          config = config,
          out_dir = rna_out_dir,
          title_tag = rna_clustering_title_tag(rna_batch_corrected$record)
        )
      ),
      # When the corrected values are canonical, the same clustering on the
      # uncorrected matrix, kept for comparison (Uncorrected_comparison/);
      # otherwise only the record of why the corrected values were not
      # clustered. This target tracks the files it writes (figures, comparison
      # table, record), so a deleted one is written again; nothing downstream
      # reads an R object from it, the report reads the files. It returns
      # character(0) when nothing was attempted.
      tar_target(
        rna_clustering_batch_corr_files,
        mod_rnaseq_clustering_batch_corr(
          pre             = rna_pre,
          batch_corrected = rna_batch_corrected,
          de_res          = rna_de_res,
          clustering_res  = rna_clustering_obj,
          config          = config,
          out_dir         = rna_out_dir
        )$files,
        format = "file"
      ),
      # Pathway / enrichment with clustering available (GSEA + cluster-based ORA)
      tar_target(
        rna_pathway_res,
        mod_rnaseq_pathway(
          de_res         = rna_de_res,
          pre            = rna_pre,
          config         = config,
          out_dir        = rna_out_dir,
          clustering_res = rna_clustering_obj
        )
      ),
      # Omics bundle: this run's finished scientific objects (preprocessing,
      # DE, pathway analysis, annotation), packaged for later integration
      # (R/core/20_omics_bundle.R). Written next to the Results_<name>_<round>
      # folder, as <paths.out>/bundles/rnaseq/<id>/, where a rerun of the round
      # does not overwrite it. A leaf: nothing reads it, so it cannot change any
      # analysis, report or output.
      #
      # Contract: a bundle is complete when its scientific inputs are available
      # and its own integrity checks pass. It deliberately does not wait for the
      # reporting targets (outputs, Shiny payload, fact sheet, report, summary)
      # and does not certify that they succeeded: a failed HTML render does not
      # make the DE or pathway results any less valid to integrate.
      #
      # The reverse holds too: error = "continue", so a failed bundle write is
      # recorded as an errored target without stopping the reporting targets.
      # Nothing is published on failure (staged write, checksums last), the
      # target is retried on the next tar_make(), and run.R reports it, since
      # tar_make() itself returns normally in that case.
      tar_target(
        rna_bundle,
        write_omics_bundle(
          parts      = build_rnaseq_bundle_parts(
            pre         = rna_pre,
            de_res      = rna_de_res,
            pathway_res = rna_pathway_res,
            annot       = rna_annot,
            trinotate   = rna_trinotate_main,
            config      = config
          ),
          info       = omics_bundle_info(config, "rnaseq"),
          root       = dirname(get_run_out_dir(config)),
          provenance = bundle_provenance()
        ),
        format = "file",
        error  = "continue"
      ),
      # Legacy outputs (TSV files) - now receives clustering_res
      tar_target(
        rna_outputs_legacy,
        write_rnaseq_outputs_legacy(
          pre = rna_pre,
          de_res = rna_de_res,
          inputs = rna_inputs,
          config = config,
          out_dir = rna_out_dir,
          clustering_res = rna_clustering_obj
        ),
        format = "file"
      ),
      # Headline numbers paired with the file each can be checked against.
      # Depends on the outputs, enrichment and execution-metadata targets so the
      # artifacts it reads are already written. run_dir alone would make it a
      # dependency on the path string, not on whoever writes into it.
      tar_target(
        rna_fact_sheet,
        mod_rnaseq_fact_sheet(
          pre            = rna_pre,
          inputs         = rna_inputs,
          config         = config,
          out_dir        = rna_out_dir,
          run_dir        = run_dir,
          outputs_legacy = rna_outputs_legacy,
          pathway_res    = rna_pathway_res,
          execution_info = execution_info_files,
          qc_pre_obj     = rna_qc_pre_obj,
          batch_record   = rna_batch_corrected$record
        )
        # deliberately not format = "file": the module returns character(0) if
        # it cannot assemble a sheet, and a convenience artifact must not be
        # able to fail an otherwise complete run
      ),
      tar_target(
        rna_qc_post_obj,
        mod_rnaseq_qc_post(
          pre     = rna_pre,
          de_res  = rna_de_res,
          config  = config,
          out_dir = rna_out_dir
        )
      ),
      # Before/after batch-correction figures as R objects for the Shiny payload
      # (NULL when no correction ran), with the side the canonical keys do not
      # hold (qc_keys_corrected). Built by the functions that draw the report's
      # figures; rna_batch_qc_files writes files only, so its objects cannot be
      # read from it.
      tar_target(
        rna_batch_qc_obj,
        mod_rnaseq_batch_qc_payload(
          pre              = rna_pre,
          batch_corrected  = rna_batch_corrected,
          de_res           = rna_de_res,
          config           = config,
          qc_pre_obj       = rna_qc_pre_obj,
          qc_post_obj      = rna_qc_post_obj,
          qc_corrected_obj = rna_qc_corrected_obj
        )
      ),
      # Shiny payload export (canonical v2.0 with legacy aliases)
      tar_target(
        rna_shiny_payload,
        save_shiny_payload_rnaseq(
          # Canonical: corrected expr_norm / de_expr_norm / expr_long, PCA and
          # sample distances when the corrected values are canonical. The final
          # table's .norm and Mean columns come from expr_filt and DE, not these.
          pre = rna_pre_canonical,
          de_res = rna_de_res,
          inputs = rna_inputs,
          config = config,
          pca_res = select_rna_canonical(rna_qc_pre_obj, rna_qc_corrected_obj,
                                         rna_batch_corrected),
          clustering_res = rna_clustering_obj,
          annot = rna_annot,                    # Optional: gene annotation
          trinotate_main = rna_trinotate_main,  # Optional: Trinotate annotation
          xlsx_files = rna_outputs_legacy,      # paths of Final_results_{ALL,DE}_P_*.xlsx
          pathway_res = rna_pathway_res,        # Stage 3C: enrichment -> payload$enrichment
          batch_qc = rna_batch_qc_obj,          # before/after batch-correction figures
          out_file = file.path(rna_out_dir,
                               sprintf("shiny_payload_rnaseq_%s.rds", get_run_name(config)))
        ),
        format = "file"
      ),
      # Executive summary
      tar_target(
        rna_exec_summary,
        mod_rnaseq_executive_summary(
          de_res      = rna_de_res,
          pathway_res = rna_pathway_res,
          qc_pre_obj  = rna_qc_pre_obj,
          pre         = rna_pre,
          config      = config,
          out_dir     = rna_out_dir
        ),
        format = "file"
      ),
      # Auto-report (final target — must wait for all analysis)
      tar_target(
        rna_report,
        {
          # Force dependencies so report renders AFTER all results are ready
          force(rna_pathway_res)
          force(rna_gene_annotation)
          force(rna_qc_post_obj)
          force(rna_outputs_legacy)
          force(rna_exec_summary)
          force(rna_batch_corr_files)
          force(rna_batch_qc_files)
          force(rna_clustering_batch_corr_files)
          render_rnaseq_report(
            run_dir     = rna_out_dir,
            config      = config,
            config_file = config_file,
            pre_info    = rna_pre$info
          )
        },
        format = "file"
      ),
      # Pipeline summary — dark-themed workflow overview HTML
      tar_target(
        rna_pipeline_summary,
        {
          force(rna_report)
          mod_rnaseq_pipeline_summary(
            config      = config,
            pre         = rna_pre,
            de_res      = rna_de_res,
            pathway_res = rna_pathway_res,
            run_dir     = run_dir
          )
        },
        format = "file"
      )
    ))
  }
  
  targets
}