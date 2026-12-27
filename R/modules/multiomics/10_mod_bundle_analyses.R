#' Module: inputs of the bundle-mode pathway and RNA-protein analyses
#'
#' Builds the legacy-shaped inputs (\code{build_bundle_analysis_inputs()}) and
#' writes the two tables the report reads beside them: the gene-protein mapping
#' and which bundles were used.
#'
#' @param loaded Output of \code{load_selected_bundles()}.
#' @param linked Output of \code{link_bundle_samples()}.
#' @param contrasts Output of \code{resolve_bundle_contrasts()}.
#' @param config Validated bundle-mode config.
#' @param out_dir The multi-omics output directory.
#' @return Output of \code{build_bundle_analysis_inputs()}.
mod_multiomics_bundle_inputs <- function(loaded, linked, contrasts, config, out_dir) {
    message("\n=== Multi-Omics: inputs from bundles ===\n")
    res <- build_bundle_analysis_inputs(loaded, linked, contrasts, config)

    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    write.csv(loaded$provenance, file.path(out_dir, "bundles_used.csv"), row.names = FALSE)
    map_csv <- file.path(out_dir, "gene_protein_mapping.csv")
    unlink(map_csv)
    mapping <- res$harmonization$gene_protein_mapping
    if (!is.null(mapping) && nrow(mapping) > 0) write.csv(mapping, map_csv, row.names = FALSE)
    res
}


#' Module: MultiGSEA figures and Multi-ORA with pathway maps
#'
#' @param cross_enrichment Output of \code{mod_multiomics_enrichment()}, or NULL.
#' @param de_results Named list of DE results per omics.
#' @param harmonization_res Harmonization result.
#' @param config Full config object.
#' @param out_dir The \code{multigsea} output directory.
#' @param kegg_sets Local KEGG gene sets, or NULL for the KEGG REST API.
#' @return List with \code{gsea_plots} and \code{multi_ora}, or NULL when there
#'   are no enrichment results.
mod_multiomics_multigsea <- function(cross_enrichment, de_results, harmonization_res,
                                     config, out_dir, kegg_sets = NULL) {
    # Cleared up front: the report finds these files by name, so a skipped or
    # failed step must not leave an earlier run's to be shown as current.
    ora_dir <- file.path(out_dir, "multi_ora")
    clear_multigsea_outputs(out_dir)
    unlink(ora_dir, recursive = TRUE)
    if (is.null(cross_enrichment)) {
        message("Skipping MultiGSEA and Multi-ORA: no enrichment results")
        return(NULL)
    }

    gsea_plots <- tryCatch(
        run_multigsea_plots(cross_enrichment, config = config, out_dir = out_dir),
        error = function(e) {
            warning("MultiGSEA plots failed: ", conditionMessage(e), call. = FALSE)
            clear_multigsea_outputs(out_dir)
            NULL
        })
    multi_ora <- tryCatch(
        run_multi_ora(de_results, harmonization_res, config = config, out_dir = ora_dir,
                      per_omics_enrichment = cross_enrichment$per_omics,
                      kegg_sets = kegg_sets),
        error = function(e) {
            warning("Multi-ORA failed: ", conditionMessage(e), call. = FALSE)
            unlink(ora_dir, recursive = TRUE)
            NULL
        })
    list(gsea_plots = gsea_plots, multi_ora = multi_ora)
}


#' Module: RNA log2FC vs protein log2FC per contrast, from bundles
#'
#' @param inputs Output of \code{build_bundle_analysis_inputs()}.
#' @param out_dir The \code{rna_protein_correlation} output directory.
#' @return Output of \code{run_rna_protein_correlation()}, or NULL when the
#'   bundles do not hold both layers or no gene-protein pair maps.
mod_multiomics_bundle_rna_protein <- function(inputs, out_dir) {
    clear_rna_protein_outputs(out_dir)
    mapping <- inputs$harmonization$gene_protein_mapping
    if (is.null(mapping) || nrow(mapping) == 0) {
        message("Skipping RNA-protein comparison: needs RNA-seq and proteomics bundles ",
                "and a gene-protein mapping")
        return(NULL)
    }
    run_rna_protein_correlation(mae = NULL, de_results = inputs$de_results,
                                gene_protein_mapping = mapping,
                                config = inputs$config, out_dir = out_dir)
}
