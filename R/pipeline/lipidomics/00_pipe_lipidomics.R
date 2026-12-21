# R/pipeline/lipidomics/00_pipe_lipidomics.R
#
# Targets assembly for lipidomics:
#   Stage 1: load inputs, normalize, QC diagnostics
#   Stage 2: DE, clustering, feature selection, lipid class analysis, Excel
#   Stage 3: enhanced QC; biomarker discovery and pathway analysis (opt-in)
#   Stage 4: Shiny payload, HTML report, pipeline summary
#   lipid_bundle: omics bundle export of preprocessing and DE (a leaf)


pipe_lipidomics <- function() {
    list(
        # ---- output dir ----
        # An ordinary value, not format = "file": the targets below write
        # into this folder, so tracking its contents would rerun everything
        # downstream on each run. A target's own output files are tracked by
        # that target.
        tar_target(
            lipid_out_dir,
            {
                d <- get_mode_out_dir(run_dir, "lipidomics")
                ensure_dir(d)
                d
            }
        ),

        # ---- declare input files as file targets ----
        tar_target(
            lipid_input_files,
            {
                cfg <- config$modes$lipidomics
                paths <- resolve_raw_path(config, cfg$files$data)
                if (!is.null(cfg$files$metadata) && nzchar(cfg$files$metadata)) {
                    paths <- c(paths, resolve_raw_path(config, cfg$files$metadata))
                }
                sm_path <- cfg$files[["sample_map"]]
                if (!is.null(sm_path) && nzchar(sm_path)) {
                    paths <- c(paths, resolve_raw_path(config, sm_path))
                }
                paths
            },
            format = "file"
        ),

        # ---- load raw inputs ----
        tar_target(
            lipid_inputs,
            {
                lipid_input_files
                load_lipidomics_inputs(config)
            }
        ),

        # ---- preprocess (parse + normalize + annotate) ----
        tar_target(
            lipid_pre,
            {
                pre <- preprocess_lipidomics(lipid_inputs, config)
                # Enrich row_data with full lipid names and categories
                if (!is.null(pre$row_data)) {
                    pre$row_data <- annotate_lipid_row_data(pre$row_data)
                }
                pre
            }
        ),

        # ---- biological samples only ----
        # QC, pool and blank samples stay in lipid_pre for the QC diagnostics.
        # Everything that compares or models the experimental groups (DE,
        # clustering, feature selection, class analysis, biomarker, pathway,
        # PERMANOVA, final results, report) reads this view instead.
        tar_target(
            lipid_pre_bio,
            lipid_biological_pre(lipid_pre, config)
        ),

        # ---- standardized outputs (expr matrices, metadata, annotations) ----
        tar_target(
            lipid_standard_outputs,
            write_lipidomics_outputs(
                pre     = lipid_pre,
                config  = config,
                out_dir = lipid_out_dir
            ),
            format = "file"
        ),

        # ---- Pool CV QC (uses pool_matrix snapshot from lipid_pre) ----
        # Returns NULL when no pools were detected pre-filter, which the
        # report skips gracefully.
        tar_target(
            lipid_pool_cv,
            {
                cv_res <- compute_pool_cv(lipid_pre$pool_matrix)
                if (is.null(cv_res)) {
                    NULL
                } else {
                    dirs <- create_legacy_output_dirs(lipid_out_dir)
                    out_qc <- dirs$diagnostic_plots
                    out_ds <- dirs$datasets

                    f_tsv <- save_tsv(cv_res$per_feature, out_ds,
                                      "pool_cv_per_feature.tsv")

                    p <- plot_pool_cv_density(cv_res)
                    f_png <- file.path(out_qc, "pool_cv_density.png")
                    if (!is.null(p)) {
                        ggplot2::ggsave(f_png, p, width = 7, height = 5,
                                        dpi = 300)
                    } else {
                        f_png <- character(0)
                    }

                    list(
                        cv_result = cv_res,
                        plot      = p,
                        files     = c(f_tsv, f_png)
                    )
                }
            }
        ),

        # ---- QC diagnostics (Stage 1) ----
        tar_target(
            lipid_qc_pre_obj,
            mod_lipidomics_qc_pre(
                pre     = lipid_pre,
                config  = config,
                out_dir = lipid_out_dir
            )
        ),

        # ---- differential expression (Stage 2) ----
        tar_target(
            lipid_de_res,
            mod_lipidomics_de(
                pre     = lipid_pre_bio,
                config  = config,
                out_dir = lipid_out_dir
            )
        ),

        # ---- omics bundle ----
        # This run's biological-samples preprocessing and native DE, packaged
        # as an export (R/core/20_omics_bundle.R) under
        # <paths.out>/bundles/lipidomics/<id>/, beside the Results_ folder, so
        # a rerun of the round does not overwrite it. Lipidomics is not yet an
        # integration input; the bundle only records the run. A leaf: nothing
        # reads it.
        #
        # Same contract as rna_bundle, prot_bundle and metab_bundle: complete
        # when its scientific inputs are available and its own checks pass. It
        # does not wait for, or certify, the reports, and it does not read the
        # class analysis or the optional pathway module, neither of which is in
        # the bundle. error = "continue": a failed bundle write is recorded as
        # an errored target without stopping the reports, nothing is
        # published (staged write, checksums last), the target is retried on
        # the next tar_make(), and run.R reports it.
        tar_target(
            lipid_bundle,
            write_omics_bundle(
                parts      = build_lipidomics_bundle_parts(
                    pre    = lipid_pre_bio,
                    de_res = lipid_de_res,
                    config = config
                ),
                info       = omics_bundle_info(config, "lipidomics"),
                root       = dirname(get_run_out_dir(config)),
                provenance = bundle_provenance()
            ),
            format = "file",
            error  = "continue"
        ),

        # ---- clustering: hierarchical / partition / binary (Stage 2) ----
        tar_target(
            lipid_clustering_obj,
            mod_lipidomics_clustering(
                pre     = lipid_pre_bio,
                de_res  = lipid_de_res,
                config  = config,
                out_dir = lipid_out_dir
            )
        ),

        # ---- feature selection: RF + PLS-DA (Stage 2, optional) ----
        tar_target(
            lipid_feature_sel_res,
            mod_lipidomics_feature_selection(
                pre     = lipid_pre_bio,
                config  = config,
                out_dir = lipid_out_dir
            )
        ),

        # ---- final results: TSV + Excel (all lipids, DE lipids) ----
        tar_target(
            lipid_final_results,
            write_lipidomics_final_results(
                pre            = lipid_pre_bio,
                de_res         = lipid_de_res,
                config         = config,
                out_dir        = lipid_out_dir,
                clustering_res = lipid_clustering_obj
            ),
            format = "file"
        ),

        # ---- lipid class analysis (lipidomics-specific) ----
        tar_target(
            lipid_class_res,
            mod_lipidomics_class_analysis(
                pre     = lipid_pre_bio,
                de_res  = lipid_de_res,
                config  = config,
                out_dir = lipid_out_dir
            )
        ),

        # ---- biomarker discovery: ROC, AUC, Cohen's d (Stage 3) ----
        tar_target(
            lipid_biomarker_res,
            mod_lipidomics_biomarker(
                pre     = lipid_pre_bio,
                de_res  = lipid_de_res,
                config  = config,
                out_dir = lipid_out_dir
            )
        ),

        # ---- lipid pathway & network analysis (Stage 3) ----
        tar_target(
            lipid_pathway_res,
            mod_lipidomics_pathway(
                pre     = lipid_pre_bio,
                de_res  = lipid_de_res,
                config  = config,
                out_dir = lipid_out_dir
            )
        ),

        # ---- enhanced QC: PCA loading/scree, PLS-DA CV, PERMANOVA (Stage 3) ----
        tar_target(
            lipid_qc_enhanced,
            mod_lipidomics_qc_enhanced(
                pre             = lipid_pre_bio,
                qc_res          = lipid_qc_pre_obj,
                feature_sel_res = lipid_feature_sel_res,
                config          = config,
                out_dir         = lipid_out_dir
            )
        ),

        # ---- Shiny payload ----
        # QC views for the app: PCA and sample distances of the analysed
        # samples, and separately of every sample (QC / pools included).
        tar_target(
            lipid_shiny_qc,
            mod_lipidomics_shiny_qc(lipid_pre, lipid_pre_bio, config)
        ),
        tar_target(
            lipid_shiny_payload,
            save_shiny_payload_lipidomics(
                pre            = lipid_pre_bio,
                de_res         = lipid_de_res,
                clustering_res = lipid_clustering_obj,
                class_res      = lipid_class_res,
                qc_views       = lipid_shiny_qc,
                final_files    = lipid_final_results,
                config         = config,
                out_file       = file.path(lipid_out_dir,
                                           sprintf("shiny_payload_lipidomics_%s.rds",
                                                   get_run_name(config)))
            ),
            format = "file"
        ),

        # ---- standalone QC report (HTML) ----
        tar_target(
            lipid_qc_report,
            mod_lipidomics_qc_report(
                pre         = lipid_pre,
                qc_res      = lipid_qc_pre_obj,
                qc_enhanced = lipid_qc_enhanced,
                config      = config,
                out_dir     = lipid_out_dir
            ),
            format = "file"
        ),

        # ---- HTML report ----
        tar_target(
            lipid_report,
            mod_lipidomics_report(
                pre             = lipid_pre_bio,
                qc_res          = lipid_qc_pre_obj,
                de_res          = lipid_de_res,
                feature_sel_res = lipid_feature_sel_res,
                class_res       = lipid_class_res,
                clustering_res  = lipid_clustering_obj,
                config          = config,
                out_dir         = lipid_out_dir,
                biomarker_res   = lipid_biomarker_res,
                pathway_res     = lipid_pathway_res,
                qc_enhanced     = lipid_qc_enhanced,
                pool_cv         = lipid_pool_cv
            ),
            format = "file"
        ),

        # ---- pipeline summary HTML ----
        tar_target(
            lipid_pipeline_summary,
            generate_lipid_pipeline_summary(
                config          = config,
                pre             = lipid_pre_bio,
                de_res          = lipid_de_res,
                feature_sel_res = lipid_feature_sel_res,
                class_res       = lipid_class_res,
                run_dir         = lipid_out_dir
            ),
            format = "file"
        )
    )
}
