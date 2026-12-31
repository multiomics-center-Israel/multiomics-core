#' Multi-Omics Integration Pipeline
#'
#' Orchestrates multi-omics integration analysis using {targets}.
#' Requires that individual omics pipelines (rna, proteomics, metabolomics)
#' have already run and produced preprocessed data.
#'
#' @return List of target objects
pipe_multiomics <- function() {

    list(
        # Output directory for multi-omics results
        tar_target(
            multiomics_out_dir,
            get_mode_out_dir(run_dir, "multiomics")
        ),

        # Harmonization: Load data, build MAE, gene-protein mapping
        tar_target(
            multiomics_harmonization,
            {
                # Check if at least 2 omics pipelines have run
                available_omics <- character(0)
                rna_data <- if (exists("rna_pre")) rna_pre else NULL
                prot_data <- if (exists("prot_pre")) prot_pre else NULL
                metab_data <- if (exists("metab_pre")) metab_pre else NULL

                if (!is.null(rna_data)) available_omics <- c(available_omics, "transcriptomics")
                if (!is.null(prot_data)) available_omics <- c(available_omics, "proteomics")
                if (!is.null(metab_data)) available_omics <- c(available_omics, "metabolomics")

                if (length(available_omics) < 2) {
                    message(
                        "Multi-omics integration requires ≥2 omics layers. ",
                        "Found: ", paste(available_omics, collapse = ", "), ". ",
                        "Skipping multi-omics integration."
                    )
                    return(NULL)
                }

                mod_multiomics_harmonization(
                    config = config,
                    rna_pre = rna_data,
                    prot_pre = prot_data,
                    metab_pre = metab_data,
                    out_dir = multiomics_out_dir
                )
            }
        ),

        # Collect DE results from individual omics pipelines
        tar_target(
            multiomics_de_results,
            {
                de_list <- list()

                if (exists("rna_de_res") && !is.null(rna_de_res)) {
                    de_list$transcriptomics <- rna_de_res
                }

                if (exists("prot_de_res") && !is.null(prot_de_res)) {
                    de_list$proteomics <- prot_de_res
                }

                if (exists("metab_de_res") && !is.null(metab_de_res)) {
                    de_list$metabolomics <- metab_de_res
                }

                if (length(de_list) == 0) NULL else de_list
            }
        ),

        # Collect enrichment results from individual omics pipelines
        tar_target(
            multiomics_enrichment_results,
            {
                enrich_list <- list()

                if (exists("rna_pathway_res") && !is.null(rna_pathway_res)) {
                    enrich_list$transcriptomics <- rna_pathway_res
                }

                if (exists("prot_pathway_res") && !is.null(prot_pathway_res)) {
                    enrich_list$proteomics <- prot_pathway_res
                }

                if (exists("metab_enrichment_res") && !is.null(metab_enrichment_res)) {
                    enrich_list$metabolomics <- metab_enrichment_res
                }

                if (length(enrich_list) == 0) NULL else enrich_list
            }
        ),

        # GO hierarchy of the gene-based layers' GO fgsea results. Reads the
        # collected results above (proteomics and RNA); computes no enrichment.
        # NULL unless modes.multiomics.go_hierarchy.enabled.
        tar_target(
            multiomics_go_hierarchy_dags,
            mod_multiomics_go_hierarchy(
                enrichment_results = multiomics_enrichment_results,
                config = config
            )
        ),

        # Writes the figures, node/edge tables and index under
        # multiomics/go_hierarchy/, and <mode>/Datasets/go_dag_edges.tsv. Clears
        # the previous run's files first, also when disabled. Not format =
        # "file": a disabled run writes nothing and returns character(0).
        tar_target(
            multiomics_go_hierarchy,
            write_go_hierarchy_outputs(
                built   = multiomics_go_hierarchy_dags,
                out_dir = file.path(multiomics_out_dir, "go_hierarchy"),
                run_dir = run_dir
            )
        ),

        # Integration: DIABLO, SNF, etc.
        tar_target(
            multiomics_integration,
            {
                if (is.null(multiomics_harmonization)) {
                    message("Skipping integration: harmonization failed or <2 omics available")
                    return(NULL)
                }

                mod_multiomics_integration(
                    harmonization_res = multiomics_harmonization,
                    de_results = multiomics_de_results,
                    config = config,
                    out_dir = file.path(multiomics_out_dir, "integration")
                )
            }
        ),

        # Concordance analysis
        tar_target(
            multiomics_concordance,
            {
                if (is.null(multiomics_harmonization) ||
                    is.null(multiomics_de_results) ||
                    length(multiomics_de_results) < 2) {
                    message("Skipping concordance: insufficient DE results")
                    return(NULL)
                }

                mod_multiomics_concordance(
                    de_results = multiomics_de_results,
                    harmonization_res = multiomics_harmonization,
                    config = config,
                    out_dir = file.path(multiomics_out_dir, "concordance")
                )
            }
        ),

        # Cross-omics enrichment
        tar_target(
            multiomics_cross_enrichment,
            {
                mod_multiomics_enrichment(
                    enrichment_results = multiomics_enrichment_results,
                    de_results = multiomics_de_results,
                    harmonization_res = multiomics_harmonization,
                    config = config,
                    out_dir = file.path(multiomics_out_dir, "cross_enrichment")
                )
            }
        ),

        # Enzyme-metabolite pairs: what the changed enzymes could act on among
        # the measured metabolites. Depends on the cross-enrichment target so
        # that it reads the compound-pathway cache that step fills rather than
        # fetching one of its own.
        tar_target(
            multiomics_enzyme_metabolite,
            {
                force(multiomics_cross_enrichment)
                mod_multiomics_enzyme_metabolite(
                    de_results = multiomics_de_results,
                    harmonization_res = multiomics_harmonization,
                    config = config,
                    out_dir = file.path(multiomics_out_dir, "cross_enrichment")
                )
            }
        ),

        # RNA-protein correlation (extended analysis)
        tar_target(
            multiomics_rna_protein_corr,
            {
                if (is.null(multiomics_harmonization)) {
                    message("Skipping RNA-protein correlation: harmonization failed")
                    return(NULL)
                }

                tryCatch({
                    run_rna_protein_correlation(
                        mae = multiomics_harmonization$mae,
                        de_results = multiomics_de_results,
                        gene_protein_mapping = multiomics_harmonization$gene_protein_mapping,
                        config = config,
                        out_dir = file.path(multiomics_out_dir, "rna_protein_correlation")
                    )
                }, error = function(e) {
                    warning("RNA-protein correlation failed: ", e$message)
                    NULL
                })
            }
        ),

        # Loadings-based geneset enrichment (DIABLO + MOFA2 top features)
        tar_target(
            multiomics_loadings_enrichment,
            {
                loadings_dir <- file.path(multiomics_out_dir, "loadings_enrichment")
                # Skipped or failed, the previous run's record and files must
                # not be reported as this run's.
                if (is.null(multiomics_integration) || is.null(multiomics_harmonization)) {
                    message("Skipping loadings enrichment: integration or harmonization not available")
                    clear_loadings_enrichment_outputs(loadings_dir)
                    return(NULL)
                }

                tryCatch({
                    run_loadings_enrichment(
                        integration_res = multiomics_integration,
                        harmonization_res = multiomics_harmonization,
                        config = config,
                        out_dir = loadings_dir
                    )
                }, error = function(e) {
                    warning("Loadings enrichment failed: ", e$message)
                    clear_loadings_enrichment_outputs(loadings_dir)
                    NULL
                })
            }
        ),

        # MultiGSEA plots + Multi-ORA
        tar_target(
            multiomics_multigsea,
            {
                mg_dir <- file.path(multiomics_out_dir, "multigsea")

                if (is.null(multiomics_cross_enrichment)) {
                    message("Skipping MultiGSEA plots: no enrichment results")
                    # The report finds these figures by filename, so a skipped
                    # run must not leave the last run's to be shown as current.
                    clear_multigsea_outputs(mg_dir)
                    return(NULL)
                }

                gsea_plots <- tryCatch({
                    run_multigsea_plots(
                        enrichment_results = multiomics_cross_enrichment,
                        config = config,
                        out_dir = mg_dir
                    )
                }, error = function(e) {
                    warning("MultiGSEA plots failed: ", e$message)
                    # A failure after some pairs were drawn would otherwise
                    # leave a partial set for the report to show as complete.
                    clear_multigsea_outputs(mg_dir)
                    NULL
                })

                # Multi-ORA: combined cross-omics ORA
                multi_ora_res <- tryCatch({
                    run_multi_ora(
                        de_results = multiomics_de_results,
                        harmonization_res = multiomics_harmonization,
                        config = config,
                        out_dir = file.path(mg_dir, "multi_ora"),
                        # This run's own enrichment state, so the no-OrgDb
                        # pathview fallback selects pathways from it rather
                        # than from enrichment CSVs an earlier run left behind.
                        per_omics_enrichment = multiomics_cross_enrichment$per_omics
                    )
                }, error = function(e) {
                    warning("Multi-ORA failed: ", e$message)
                    NULL
                })

                list(
                    gsea_plots = gsea_plots,
                    multi_ora = multi_ora_res
                )
            }
        ),

        # Foundational cross-omics analysis (correlations, WGCNA, RNA-protein)
        tar_target(
            multiomics_foundational,
            {
                if (is.null(multiomics_harmonization)) {
                    message("Skipping foundational analysis: harmonization failed")
                    return(NULL)
                }

                mod_multiomics_foundational(
                    harmonization_res = multiomics_harmonization,
                    de_results = multiomics_de_results,
                    gene_protein_mapping = multiomics_harmonization$gene_protein_mapping,
                    config = config,
                    out_dir = file.path(multiomics_out_dir, "foundational")
                )
            }
        ),

        # Mechanistic inference (TF activity, regulatory networks, mediation)
        tar_target(
            multiomics_mechanistic,
            {
                if (is.null(multiomics_harmonization) || is.null(multiomics_foundational)) {
                    message("Skipping mechanistic analysis: dependencies not ready")
                    return(NULL)
                }

                mod_multiomics_mechanistic(
                    harmonization_res = multiomics_harmonization,
                    de_results = multiomics_de_results,
                    gene_protein_mapping = multiomics_harmonization$gene_protein_mapping,
                    foundational_results = multiomics_foundational$foundational_results,
                    config = config,
                    out_dir = file.path(multiomics_out_dir, "mechanistic")
                )
            }
        ),

        # Consensus and stability analysis
        tar_target(
            multiomics_consensus,
            {
                if (is.null(multiomics_harmonization) || is.null(multiomics_integration)) {
                    message("Skipping consensus analysis: dependencies not ready")
                    # The module is never called here, so its own cleanup never
                    # runs; the report must not show the last run's comparison.
                    clear_consensus_outputs(file.path(multiomics_out_dir,
                                                      "consensus", "consensus"))
                    return(NULL)
                }

                mod_multiomics_consensus(
                    harmonization_res = multiomics_harmonization,
                    integration_res = multiomics_integration,
                    config = config,
                    out_dir = file.path(multiomics_out_dir, "consensus")
                )
            }
        ),

        # Final report
        tar_target(
            multiomics_report,
            {
                # Wait for all analyses to complete
                force(multiomics_integration)
                force(multiomics_concordance)
                force(multiomics_cross_enrichment)
                force(multiomics_rna_protein_corr)
                force(multiomics_multigsea)
                force(multiomics_foundational)
                force(multiomics_mechanistic)
                force(multiomics_consensus)
                force(multiomics_loadings_enrichment)
                force(multiomics_enzyme_metabolite)
                force(multiomics_go_hierarchy)

                if (is.null(multiomics_harmonization)) {
                    message("Skipping multi-omics report: no harmonization results")
                    return(NULL)
                }

                mod_multiomics_report(
                    run_dir = multiomics_out_dir,
                    config = config,
                    config_file = config_file
                )
            },
            format = "file"
        )
    )
}


#' Multi-omics from omics bundles (bundle mode)
#'
#' Used instead of \code{pipe_multiomics()} when \code{modes.multiomics.bundles}
#' selects finished bundles. Builds the inputs (MVP WP3) -- loaded and
#' validated bundles, sample links, contrast correspondence, a union-sample
#' MultiAssayExperiment and standardized DE tables -- then the data-driven
#' engines (WP4a, \code{pipe_multiomics_bundle_engines()}) and the report
#' (\code{pipe_multiomics_bundle_report()}). Domain logic:
#' \code{R/domain/multiomics/00b_bundle_inputs.R}, \code{04c_engine_inputs.R}.
#'
#' @return List of target objects.
pipe_multiomics_bundle_inputs <- function() {
    c(list(
        # Every file of every selected bundle -- manifest, checksums and each
        # part -- plus the sample mapping file, so any change reruns the
        # loader, whose checksum check then refuses a changed part.
        tar_target(
            multiomics_bundle_files,
            bundle_input_files(config),
            format = "file"
        ),
        tar_target(
            multiomics_bundles,
            {
                multiomics_bundle_files
                load_selected_bundles(config)
            }
        ),
        # Reads the sample mapping file itself, so it depends on the file
        # target directly: an edited mapping can leave multiomics_bundles
        # unchanged, and the links must still be rebuilt.
        tar_target(
            multiomics_sample_links,
            {
                multiomics_bundle_files
                link_bundle_samples(multiomics_bundles, config)
            }
        ),
        tar_target(
            multiomics_contrasts,
            resolve_bundle_contrasts(multiomics_bundles, multiomics_sample_links, config)
        ),
        tar_target(
            multiomics_mae,
            build_mae_from_bundles(multiomics_sample_links, multiomics_bundles)
        ),
        tar_target(
            multiomics_de_std,
            standardize_bundle_de(multiomics_bundles, multiomics_contrasts)
        )
    ), pipe_multiomics_bundle_engines(), pipe_multiomics_bundle_report())
}


#' Data-driven integration engines in bundle mode (MVP WP4a)
#'
#' One target per engine. Each reads the union-sample MAE (and selects its
#' features, label-free, on the samples it analyses), only its own config
#' slice (never \code{config} itself) and its own software check, so editing one engine's parameters reruns that engine alone, and
#' installing an engine's missing software reruns it. Each is a file target over everything
#' it wrote, its engine_status.csv and MOFA2's model file included, so a
#' deleted output reruns it. A failed engine errors after recording why
#' (\code{error = "continue"}: the other engines go on, and it is retried on
#' the next run). \code{multiomics_engine_status} collects the records and
#' errors when no engine produced a result. Module logic:
#' \code{mod_multiomics_engine()} in \code{R/modules/multiomics/02_mod_integration.R}.
#'
#' @return List of target objects.
pipe_multiomics_bundle_engines <- function() {
    list(
        tar_target(
            multiomics_out_dir,
            get_mode_out_dir(run_dir, "multiomics")
        ),
        tar_target(multiomics_engine_cfg_mofa,   multiomics_engine_config(config, "MOFA2")),
        tar_target(multiomics_engine_cfg_diablo, multiomics_engine_config(config, "DIABLO")),
        tar_target(multiomics_engine_cfg_snf,    multiomics_engine_config(config, "SNF")),
        # Re-checked every run: installing a missing package or backend (or a
        # new version) changes the value, so the engine reruns rather than
        # keeping a cached skip.
        # MOFA2's check starts Python, so it runs only when MOFA2 is requested.
        tar_target(multiomics_engine_sw_mofa,
                   engine_software("MOFA2",
                                   multiomics_engine_cfg_mofa$modes$multiomics$engine$requested),
                   cue = tar_cue(mode = "always")),
        tar_target(multiomics_engine_sw_diablo, engine_software("DIABLO"),
                   cue = tar_cue(mode = "always")),
        tar_target(multiomics_engine_sw_snf, engine_software("SNF"),
                   cue = tar_cue(mode = "always")),
        tar_target(
            multiomics_mofa,
            mod_multiomics_engine("MOFA2", multiomics_mae, multiomics_engine_cfg_mofa,
                                  file.path(multiomics_out_dir, "integration"),
                                  multiomics_engine_sw_mofa),
            format = "file",
            # A failed engine errors after recording why; the others go on,
            # and {targets} retries it on the next run.
            error = "continue"
        ),
        tar_target(
            multiomics_diablo,
            mod_multiomics_engine("DIABLO", multiomics_mae, multiomics_engine_cfg_diablo,
                                  file.path(multiomics_out_dir, "integration"),
                                  multiomics_engine_sw_diablo),
            format = "file",
            # A failed engine errors after recording why; the others go on,
            # and {targets} retries it on the next run.
            error = "continue"
        ),
        tar_target(
            multiomics_snf,
            mod_multiomics_engine("SNF", multiomics_mae, multiomics_engine_cfg_snf,
                                  file.path(multiomics_out_dir, "integration"),
                                  multiomics_engine_sw_snf),
            format = "file",
            # A failed engine errors after recording why; the others go on,
            # and {targets} retries it on the next run.
            error = "continue"
        ),
        # Errors when an engine failed or none produced a result, so the run
        # ends saying so instead of "Pipeline complete.".
        tar_target(
            multiomics_engine_status,
            summarize_engine_status(c(multiomics_mofa, multiomics_diablo, multiomics_snf),
                                    file.path(multiomics_out_dir, "integration")),
            format = "file",
            error = "continue"
        )
    )
}


#' Data-driven integration report in bundle mode
#'
#' Reads what the inputs and engines left; no engine target depends on it. It
#' depends on each engine's files, so new results rerender it, and on
#' \code{multiomics_engine_records}, the status read from disk on every run:
#' an engine that errors keeps its last successful value in {targets}, so
#' without that a report of an earlier success would stay in place beside a
#' failed engine. It renders whatever the engines' status, failed included.
#'
#' @return List of target objects.
pipe_multiomics_bundle_report <- function() {
    list(
        tar_target(
            multiomics_engine_records,
            {
                multiomics_engine_status
                read_engine_records(file.path(multiomics_out_dir, "integration"))
            },
            cue = tar_cue(mode = "always")
        ),
        # Tracked, so a new version of the template rerenders the report.
        tar_target(
            multiomics_report_template,
            file.path("R", "domain", "multiomics", .BUNDLE_REPORT_TEMPLATE),
            format = "file"
        ),
        tar_target(
            multiomics_report,
            {
                multiomics_report_template
                multiomics_mofa
                multiomics_diablo
                multiomics_snf
                mod_multiomics_bundle_report(multiomics_out_dir, config, multiomics_bundles,
                                             multiomics_sample_links, multiomics_contrasts,
                                             multiomics_mae, multiomics_engine_records)
            },
            format = "file"
        )
    )
}
