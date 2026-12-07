# R/pipeline/lipidomics/00_pipe_lipidomics_qc.R
#
# Targets for the lipidomics QC-only ("review") run, selected with
# modes$lipidomics$qc_only: true (wizard: "QC-only run").
#
#   inputs --> one preprocessing variant per sample-normalization method
#              (none / sum / median / pqn / eigenms / eigenms_forced)
#          --> QC suite per variant (PCA, density, boxplots, RLE, heatmaps)
#          --> benchmark table  --> normalization review report (HTML)
#   inputs --> RT model per lipid family (viewer in the same report; download of the
#              data without the marked lipids = input of the full run)
#
# No differential expression, feature selection, class analysis, pathway or
# FLA is run: the purpose is to choose the normalization first, then run the
# full analysis with it.

pipe_lipidomics_qc_only <- function() {
    list(
        tar_target(
            lipid_out_dir,
            {
                d <- get_mode_out_dir(run_dir, "lipidomics")
                ensure_dir(d)
                d
            },
            format = "file"
        ),

        tar_target(
            lipid_input_files,
            {
                cfg <- config$modes$lipidomics
                paths <- resolve_raw_path(config, cfg$files$data)
                if (!is.null(cfg$files$metadata) && nzchar(cfg$files$metadata)) {
                    paths <- c(paths, resolve_raw_path(config, cfg$files$metadata))
                }
                paths
            },
            format = "file"
        ),

        tar_target(
            lipid_inputs,
            {
                lipid_input_files
                load_lipidomics_inputs(config)
            }
        ),

        # ---- retention-time model per lipid family (interactive viewer in the report) ----
        tar_target(lip_rt_model, mod_lipid_rt_model(lipid_inputs, config)),
        tar_target(lip_rt_files,
                   mod_lipid_rt_model_files(lip_rt_model, lipid_out_dir, config),
                   format = "file"),

        # ---- one preprocessing variant per normalization --------------------
        tar_target(lip_pre_log,            lipid_norm_variant(lipid_inputs, config, "none")),
        tar_target(lip_pre_tss,            lipid_norm_variant(lipid_inputs, config, "sum")),
        tar_target(lip_pre_median,         lipid_norm_variant(lipid_inputs, config, "median")),
        tar_target(lip_pre_pqn,            lipid_norm_variant(lipid_inputs, config, "pqn")),
        tar_target(lip_pre_eigenms,        lipid_norm_variant(lipid_inputs, config, "eigenms")),
        tar_target(lip_pre_eigenms_forced, lipid_norm_variant(lipid_inputs, config, "eigenms_forced")),

        # ---- QC suite per variant -------------------------------------------
        tar_target(lip_log_qc,
                   mod_lipid_qc_suite(lip_pre_log, "log", lipid_out_dir, config),
                   format = "file"),
        tar_target(lip_norm_tss_qc,
                   mod_lipid_qc_suite(lip_pre_tss, "norm_tss", lipid_out_dir, config),
                   format = "file"),
        tar_target(lip_norm_median_qc,
                   mod_lipid_qc_suite(lip_pre_median, "norm_median", lipid_out_dir, config),
                   format = "file"),
        tar_target(lip_norm_pqn_qc,
                   mod_lipid_qc_suite(lip_pre_pqn, "norm_pqn", lipid_out_dir, config),
                   format = "file"),
        tar_target(lip_norm_eigenms_qc,
                   mod_lipid_qc_suite(lip_pre_eigenms, "norm_eigenms", lipid_out_dir, config),
                   format = "file"),
        tar_target(lip_norm_eigenms_forced_qc,
                   mod_lipid_qc_suite(lip_pre_eigenms_forced, "norm_eigenms_forced", lipid_out_dir, config),
                   format = "file"),

        # ---- benchmark table + review report --------------------------------
        tar_target(
            lip_qc_comparison,
            mod_lipid_qc_comparison(
                log_qc_files            = lip_log_qc,
                tss_qc_files            = lip_norm_tss_qc,
                median_qc_files         = lip_norm_median_qc,
                pqn_qc_files            = lip_norm_pqn_qc,
                eigenms_qc_files        = lip_norm_eigenms_qc,
                eigenms_forced_qc_files = lip_norm_eigenms_forced_qc,
                out_dir                 = lipid_out_dir,
                config                  = config
            ),
            format = "file"
        ),

        tar_target(
            lip_qc_summary_report,
            mod_lipid_qc_summary_report(
                qc_comparison_file = lip_qc_comparison,
                qc_suite_files     = c(lip_log_qc, lip_norm_tss_qc, lip_norm_median_qc,
                                       lip_norm_pqn_qc, lip_norm_eigenms_qc,
                                       lip_norm_eigenms_forced_qc),
                config  = config,
                out_dir = lipid_out_dir,
                rt_model = lip_rt_model
            ),
            format = "file"
        )
    )
}
