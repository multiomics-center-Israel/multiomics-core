#' Bundle mode: inputs for the pathway and RNA-protein analyses
#'
#' The cross-omics enrichment, MultiGSEA, Multi-ORA, pathway-map, RNA-protein
#' and report functions read the legacy route's inputs: a config holding each
#' layer's own mode block, a harmonization result, and each layer's DE and
#' pathway results. This file builds those shapes from selected bundles, so the
#' same functions run on both routes. Everything is read from the bundles;
#' nothing is refitted.
#'
#' Lipidomics takes no part here: lipid species names are not KEGG compound
#' ids, so no layer-wide pathway score can be formed for them.
#'
#' @name bundle_analysis_inputs
NULL

#' Omics whose bundles feed the pathway and RNA-protein analyses
.BUNDLE_PATHWAY_OMICS <- c("rnaseq", "proteomics", "metabolomics")

#' Keys of \code{modes.multiomics.enrichment} that bundle mode reads
.BUNDLE_ENRICHMENT_KEYS <- c("run_enrichment", "kegg_gmt", "methods", "ora_pvalue",
                             "min_set_size", "max_set_size", "exclude_pathway_classes",
                             "multigsea", "cross_lookup", "pathview")


#' Files the pathway and RNA-protein analyses read besides the bundles
#'
#' Tracked as a file target, so an edited mapping or GMT reruns its readers.
#'
#' @param config Validated bundle-mode config.
#' @return Character vector of existing files: the gene-protein mapping and the
#'   per-pathway scatter's GMT, where configured. Stops when a configured
#'   mapping file does not exist: matching on symbols instead would silently
#'   change which pairs are compared.
bundle_analysis_files <- function(config) {
    map <- config$modes$multiomics$gene_protein_mapping_file
    if (!is.null(map)) {
        map <- resolve_input_path(config, map)
        if (!file.exists(map)) {
            stop("modes$multiomics$gene_protein_mapping_file not found: ", map, call. = FALSE)
        }
    }
    as.character(c(map, resolve_rna_protein_pathway_gmt(config)))
}


#' Display name of each integrated contrast
#'
#' The name declared in \code{modes.multiomics.contrasts}; without that map the
#' canonical key is a stripped matching key ("bvsa"), so the first layer's own
#' label is used.
#'
#' @param contrasts Output of \code{resolve_bundle_contrasts()}.
#' @param config Validated config.
#' @return Character vector parallel to the rows of \code{contrasts}.
bundle_contrast_names <- function(contrasts, config) {
    if (!is.null(config$modes$multiomics$contrasts)) return(contrasts$canonical_key)
    contrasts$label[match(contrasts$canonical_key, contrasts$canonical_key)]
}


#' Rename and select a layer's contrast-keyed tables
#'
#' @param tables Named list, one element per contrast of the layer.
#' @param sel Data frame with \code{label} (the layer's name) and \code{name}
#'   (the integrated name).
#' @return The selected tables under their integrated names; contrasts without
#'   a table are left out.
.rename_contrast_tables <- function(tables, sel) {
    i <- match(normalize_contrast_key(sel$label), normalize_contrast_key(names(tables)))
    stats::setNames(tables[i[!is.na(i)]], sel$name[!is.na(i)])
}


#' One bundle's DE result in the shape the legacy analyses read
#'
#' Contrasts are limited to the integrated ones and carry their integrated
#' names. Proteomics fold changes come from the stored, unrounded
#' \code{log2FC.imputs.*}: the rounded \code{linearFC.imputs.*} columns that
#' some readers convert back are rewritten from it. Hit calls
#' (\code{pass.imputs.*}) are the run's own.
#'
#' @param b One loaded bundle.
#' @param om Its omics name.
#' @param sel Data frame with \code{label} and \code{name}, one row per contrast.
#' @return DE result list.
bundle_de_result <- function(b, om, sel) {
    if (om == "rnaseq") {
        return(list(tables = .rename_contrast_tables(b$de$tables, sel)))
    }
    if (om == "metabolomics") {
        return(list(method = b$de$method, de_tables = .rename_contrast_tables(b$de$de_tables, sel)))
    }

    sdf <- b$de$summary_df
    ids <- as.character(sdf[[bundle_protein_id_col(b)]])
    id_map <- bundle_protein_id_map(b)
    if (!is.null(id_map)) ids <- unname(id_map[ids])
    out <- data.frame(FeatureID = ids, stringsAsFactors = FALSE)
    for (i in seq_len(nrow(sel))) {
        sfx <- normalize_contrast_name(sel$label[i])
        col <- function(family) sdf[[paste0(family, ".imputs.", sfx)]]
        lfc <- as.numeric(col("log2FC"))
        if (length(lfc) == 0 || is.null(col("pvalue")) || is.null(col("padj"))) {
            stop("Proteomics bundle ", b$manifest$bundle_id, " lacks log2FC, pvalue or padj ",
                 "columns for contrast '", sel$label[i], "'.", call. = FALSE)
        }
        nm <- paste0(".imputs.", sel$name[i])
        out[[paste0("log2FC", nm)]]   <- lfc
        out[[paste0("linearFC", nm)]] <- ifelse(lfc >= 0, 2^lfc, -(2^-lfc))
        out[[paste0("pvalue", nm)]]   <- as.numeric(col("pvalue"))
        out[[paste0("padj", nm)]]     <- as.numeric(col("padj"))
        # Absent pass columns stay absent: NA would read as "no hits".
        out[[paste0("pass", nm)]]     <- col("pass")
    }
    list(method = b$de$method, summary_df = out)
}


#' One bundle's stored pathway results, under the integrated contrast names
#'
#' With \code{enrichment.kegg_gmt} set, a layer that scored both a KEGG GMT and
#' the online KEGG download keeps the GMT's tables only, so one KEGG release is
#' used throughout. A layer whose only KEGG source was the download is left as
#' it is, and \code{assert_layer_kegg_local()} then refuses the mix.
#'
#' @param b One loaded bundle.
#' @param om Its omics name (rnaseq or proteomics).
#' @param sel Data frame with \code{label} and \code{name}, one row per contrast.
#' @param drop_download TRUE to leave out the tables of the KEGG download.
#' @return \code{list(pathway_results = <contrast> -> <collection> -> table)},
#'   or NULL when the bundle holds none.
bundle_pathway_result <- function(b, om, sel, drop_download = FALSE) {
    res <- b$pathway$pathway_results %||% b$pathway
    if (is.null(res) || length(res) == 0) return(NULL)
    res <- .rename_contrast_tables(res, sel)
    if (length(res) == 0) return(NULL)
    for (cn in names(res)) {
        tabs <- Filter(is.data.frame, res[[cn]])
        if (drop_download) {
            tabs <- Filter(function(d) !any(as.character(d$database) == "KEGG"), tabs)
        }
        res[[cn]] <- lapply(tabs, function(d) {
            if ("contrast" %in% names(d)) d$contrast <- rep(cn, nrow(d))
            d
        })
    }
    list(pathway_results = res)
}


#' Whether a layer's downloaded KEGG tables can give way to its own KEGG GMT
#'
#' @param mode_cfg The layer's mode config.
#' @param key "rna" or "proteomics".
#' @return TRUE when the layer scored the KEGG download and a KEGG GMT whose
#'   collection name differs from the download's.
.has_kegg_gmt_and_download <- function(mode_cfg, key) {
    gmt <- unlist(mode_cfg$pathway$gmt_file, use.names = FALSE)
    coll <- tools::file_path_sans_ext(basename(as.character(gmt)))
    "KEGG" %in% resolve_pathway_databases(mode_cfg$pathway, key) &&
        any(grepl("^KEGG", coll)) && !"KEGG" %in% coll
}


#' Bundle-mode config completed with each layer's own settings
#'
#' Adds what the legacy analyses read from a combined config: each bundle's own
#' mode block (cut-offs, GMTs with absolute paths), \code{global} (organism,
#' layers) and \code{design} (contrast names, condition column). Input file
#' paths of the single-omics runs are removed, so no step can read a raw file
#' in place of the bundle.
#'
#' @param loaded Output of \code{load_selected_bundles()}.
#' @param contrast_names Integrated contrast names.
#' @param config Validated bundle-mode config.
#' @return Config list.
bundle_analysis_config <- function(loaded, contrast_names, config) {
    out <- config
    recorded <- NULL
    for (om in names(loaded$bundles)) {
        key <- .BUNDLE_MODE_KEY[[om]]
        bcfg <- loaded$bundles[[om]]$config
        mode_cfg <- bcfg$modes[[key]]
        if (!is.null(mode_cfg$pathway$gmt_file)) {
            mode_cfg$pathway$gmt_file <- resolve_input_path(bcfg, mode_cfg$pathway$gmt_file)
        }
        mode_cfg$files <- NULL
        if (om == "proteomics") mode_cfg$de_table <- list(id_col = "FeatureID")
        if (om %in% c("rnaseq", "proteomics")) {
            recorded <- recorded %||% mode_cfg$annotation$organism
        }
        out$modes[[key]] <- mode_cfg
    }
    if (!is.null(recorded) && tolower(recorded) == "auto") recorded <- NULL
    out$global <- utils::modifyList(out$global %||% list(), list(
        organism = config$modes$multiomics$organism %||% recorded %||% loaded$organism$organism,
        omics_present = unname(.BUNDLE_ASSAY[intersect(.BUNDLE_PATHWAY_OMICS,
                                                       names(loaded$bundles))])))
    out$design <- list(condition_column = resolve_multiomics_condition_column(config),
                       contrasts = as.list(contrast_names))
    # The bundle route runs every engine when none is named.
    out$modes$multiomics$integration$methods <-
        config$modes$multiomics$integration$methods %||% c("MOFA2", "DIABLO", "SNF")
    # Resolved here: the readers test the path as written, not under paths.raw.
    out$modes$multiomics$gene_protein_mapping_file <-
        resolve_input_path(config, config$modes$multiomics$gene_protein_mapping_file)
    # Legacy-route steps bundle mode does not run: no empty sections for them.
    off <- list(mechanistic = FALSE, sample_concordance = FALSE, consensus = FALSE,
                loadings_enrichment = FALSE)
    if (!"metabolomics" %in% names(loaded$bundles)) off$compound_enrichment <- FALSE
    out$modes$multiomics$report$sections <-
        utils::modifyList(config$modes$multiomics$report$sections %||% list(), off)
    out
}


#' Legacy-shaped inputs for the pathway and RNA-protein analyses
#'
#' @param loaded Output of \code{load_selected_bundles()}.
#' @param linked Output of \code{link_bundle_samples()}.
#' @param contrasts Output of \code{resolve_bundle_contrasts()}.
#' @param config Validated bundle-mode config.
#' @return List: \code{config} (\code{bundle_analysis_config()}),
#'   \code{harmonization} (\code{inputs}, \code{gene_protein_mapping},
#'   \code{omics_available}; \code{mae} is NULL, as these steps compare DE
#'   results, not samples), \code{de_results} and \code{enrichment_results}
#'   (both keyed by assay).
build_bundle_analysis_inputs <- function(loaded, linked, contrasts, config) {
    contrasts$name <- bundle_contrast_names(contrasts, config)
    cfg <- bundle_analysis_config(loaded, unique(contrasts$name), config)
    local_kegg <- length(kegg_gmt_path(config)) > 0

    inputs <- de <- enrich <- list()
    for (om in intersect(.BUNDLE_PATHWAY_OMICS, names(loaded$bundles))) {
        b <- loaded$bundles[[om]]
        key <- .BUNDLE_MODE_KEY[[om]]
        assay <- .BUNDLE_ASSAY[[om]]
        sel <- contrasts[contrasts$omics == om, c("label", "name"), drop = FALSE]
        o <- linked$omics[[om]]
        inputs[[assay]] <- list(expr_work = o$expr, meta = o$meta, row_data = o$row_data)
        if (nrow(sel) == 0) next
        de[[assay]] <- bundle_de_result(b, om, sel)
        if (om == "metabolomics") next

        drop <- local_kegg && .has_kegg_gmt_and_download(cfg$modes[[key]], key)
        enrich[[assay]] <- bundle_pathway_result(b, om, sel, drop_download = drop)
        if (drop) {
            message("  ", assay, ": the layer's online-KEGG tables are left out; its KEGG GMT ",
                    "is used, as enrichment.kegg_gmt asks for local gene sets")
            cfg$modes[[key]]$pathway$databases <-
                as.list(setdiff(resolve_pathway_databases(cfg$modes[[key]]$pathway, key), "KEGG"))
        }
    }

    mapping <- NULL
    if (all(c("transcriptomics", "proteomics") %in% names(inputs))) {
        mapping <- build_gene_protein_mapping(inputs$transcriptomics, inputs$proteomics, cfg)
        if (isTRUE(cfg$modes$multiomics$require_one_to_one_mapping)) {
            mapping <- filter_to_one_to_one_mapping(mapping)
        }
    }
    list(config = cfg,
         harmonization = list(mae = NULL, gene_protein_mapping = mapping, inputs = inputs,
                              omics_available = names(inputs)),
         de_results = de,
         enrichment_results = enrich)
}
