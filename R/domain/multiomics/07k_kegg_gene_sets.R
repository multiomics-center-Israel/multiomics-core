#' KEGG gene sets from a local GMT instead of the KEGG REST API
#'
#' The multiomics enrichment steps score KEGG pathways through clusterProfiler,
#' which downloads the pathway-gene links on every R session because its cache
#' lives in tempdir(). Setting \code{modes.multiomics.enrichment.kegg_gmt}
#' points every one of those steps at a GMT on disk instead, so the run is
#' repeatable and works offline. Unset, nothing changes: the online route runs
#' exactly as before.
#'
#' Every function here works in NCBI gene id space, the space the multiomics
#' steps already map features into, so a GMT keyed on gene symbols is
#' translated once, through the organism's OrgDb, when it is loaded.
NULL


#' Path of the configured KEGG GMT
#'
#' Resolves \code{modes.multiomics.enrichment.kegg_gmt} and checks it exists.
#' The pipeline tracks the result as a \code{format = "file"} target, so a
#' GMT replaced or deleted at the same path reruns every KEGG consumer.
#'
#' @param config Full pipeline config.
#' @return The absolute path, or \code{character(0)} when no KEGG GMT is
#'   configured (which a file target accepts).
kegg_gmt_path <- function(config) {
    path <- config$modes$multiomics$enrichment$kegg_gmt
    path <- as.character(unlist(path, use.names = FALSE))
    path <- path[nzchar(path)]
    if (length(path) == 0) return(character(0))
    if (length(path) > 1) {
        stop("modes.multiomics.enrichment.kegg_gmt takes one GMT file, but ",
             length(path), " were given. Merge them into one file, or keep the ",
             "one whose KEGG release you want this run to use.", call. = FALSE)
    }

    gmt_abs <- resolve_input_path(config, path)
    if (!file.exists(gmt_abs)) {
        stop("modes.multiomics.enrichment.kegg_gmt points at a file that does not ",
             "exist: ", gmt_abs, ". Relative paths resolve against paths.raw. ",
             "Fix the path, or remove the key to use the online KEGG download.",
             call. = FALSE)
    }
    gmt_abs
}


#' Load the configured KEGG GMT as NCBI-gene-id gene sets
#'
#' The one resolver for \code{modes.multiomics.enrichment.kegg_gmt}: every
#' multiomics KEGG producer asks this function, so they cannot disagree about
#' which gene sets a run used.
#'
#' A configured file that does not exist stops the run. Falling back to the
#' download would silently produce results from a different KEGG release than
#' the one the config names.
#'
#' @param config Full pipeline config.
#' @param organism Organism name as in \code{global.organism}; used to pick the
#'   OrgDb that translates gene symbols.
#' @param gmt_file Resolved GMT path, as \code{kegg_gmt_path()} returns it; the
#'   pipeline passes its tracked file target here.
#' @return NULL when no KEGG GMT is configured; otherwise a list with
#'   \code{t2g} (data.frame term, gene) and \code{t2n} (data.frame term, name),
#'   genes as NCBI gene ids.
load_kegg_gene_sets <- function(config, organism = config$global$organism,
                                gmt_file = kegg_gmt_path(config)) {
    if (length(gmt_file) == 0) return(NULL)
    gmt_abs <- gmt_file
    if (!file.exists(gmt_abs)) {
        stop("The KEGG GMT does not exist: ", gmt_abs, call. = FALSE)
    }

    gs <- read_gmt(gmt_abs)
    org_db <- get_organism_db(organism)
    map_symbols <- if (is.null(org_db)) NULL else function(symbols) {
        AnnotationDbi::mapIds(org_db, keys = symbols, keytype = "SYMBOL",
                              column = "ENTREZID", multiVals = "first")
    }
    sets <- kegg_gmt_to_entrez_sets(gs, map_symbols)
    message("  KEGG gene sets from local GMT: ", length(unique(sets$t2g$term)),
            " pathways (", basename(gmt_abs), ")")
    sets
}


#' Convert GMT gene sets to an NCBI-gene-id TERM2GENE / TERM2NAME pair
#'
#' A GMT whose members are all numeric is taken as NCBI gene ids already.
#' Otherwise the members are gene symbols and \code{map_symbols} translates
#' them; symbols it cannot place are dropped, and so is a set left empty.
#' The species suffix KEGG appends to pathway names
#' ("Glycolysis / Gluconeogenesis - Homo sapiens (human)") is removed, so the
#' names match those the online route reports.
#'
#' @param gs Named list of gene vectors, as \code{read_gmt()} returns it, with
#'   its \code{descriptions} attribute.
#' @param map_symbols Function taking a character vector of symbols and
#'   returning a vector of NCBI gene ids named by symbol (NA where unknown), or
#'   NULL when no OrgDb is available.
#' @return A list with \code{t2g} and \code{t2n} data frames.
#' @examples
#' gs <- list(hsa00001 = c("A1", "B2"), hsa00002 = c("B2", "C3"))
#' attr(gs, "descriptions") <- c(hsa00001 = "Path one - Homo sapiens (human)",
#'                               hsa00002 = "Path two - Homo sapiens (human)")
#' kegg_gmt_to_entrez_sets(gs, function(s) c(A1 = "1", B2 = "2", C3 = NA)[s])
kegg_gmt_to_entrez_sets <- function(gs, map_symbols) {
    if (length(gs) == 0) {
        stop("The KEGG GMT holds no gene sets.", call. = FALSE)
    }
    members <- unique(unlist(gs, use.names = FALSE))
    if (all(grepl("^[0-9]+$", members))) {
        to_id <- stats::setNames(members, members)
    } else {
        if (is.null(map_symbols)) {
            stop("The KEGG GMT lists gene symbols, and there is no OrgDb for this ",
                 "organism to translate them to NCBI gene ids. Use a GMT keyed on ",
                 "NCBI gene ids instead.", call. = FALSE)
        }
        to_id <- map_symbols(members)
        n_lost <- sum(is.na(to_id[members]))
        if (n_lost > 0) {
            message("  KEGG GMT: ", n_lost, " of ", length(members),
                    " gene symbols have no NCBI gene id and are left out")
        }
    }

    t2g <- data.frame(
        term = rep(names(gs), lengths(gs)),
        gene = unname(to_id[unlist(gs, use.names = FALSE)]),
        stringsAsFactors = FALSE
    )
    t2g <- unique(t2g[!is.na(t2g$gene), , drop = FALSE])
    if (nrow(t2g) == 0) {
        stop("None of the KEGG GMT's genes could be placed as NCBI gene ids.",
             call. = FALSE)
    }

    descr <- attr(gs, "descriptions")
    names_out <- if (is.null(descr)) names(gs) else unname(descr[names(gs)])
    unnamed <- is.na(names_out) | !nzchar(names_out)
    names_out[unnamed] <- names(gs)[unnamed]
    names_out <- sub("\\s+-\\s+[^-]*\\([^()]*\\)\\s*$", "", names_out)
    t2n <- data.frame(term = names(gs), name = names_out, stringsAsFactors = FALSE)
    t2n <- t2n[t2n$term %in% t2g$term, , drop = FALSE]

    list(t2g = t2g, t2n = t2n)
}


#' Gene layers whose own pathway step downloads KEGG
#'
#' Cross-omics enrichment takes RNA and proteomics results from those layers'
#' own pathway steps when they exist, and never rescores them with
#' \code{kegg_gmt}. Those steps follow their own config: built-in KEGG
#' (\code{"KEGG"} in \code{pathway.databases}) is the online download, while a
#' GMT in \code{pathway.gmt_file} or RNA's local annotation tables
#' (\code{enrichment.annotation_dir}) are files on disk. This names the layers
#' whose results would come from the download, so a run that asked for a local
#' KEGG release can refuse to mix in another one.
#'
#' @param config Full pipeline config.
#' @param layers Omics names to check ("transcriptomics", "proteomics").
#' @return Character vector, the subset of \code{layers} that requests the
#'   built-in KEGG download.
layers_with_kegg_download <- function(config, layers) {
    keys <- c(transcriptomics = "rna", proteomics = "proteomics")
    layers <- intersect(layers, names(keys))
    Filter(function(om) {
        mode_cfg <- config$modes[[keys[[om]]]] %||% list()
        if (om == "transcriptomics") {
            # mod_rnaseq_pathway() takes the local route whenever annotation_dir
            # is set, and then pathway.databases is not read.
            ann_dir <- mode_cfg$enrichment$annotation_dir
            if (!is.null(ann_dir) && nzchar(ann_dir)) return(FALSE)
        }
        "KEGG" %in% resolve_pathway_databases(mode_cfg$pathway, keys[[om]])
    }, layers)
}


#' Refuse cross-omics enrichment that would mix KEGG sources
#'
#' Called when \code{kegg_gmt} is set and a gene layer's precomputed results
#' are about to be used. Stops when that layer's own pathway step downloaded
#' KEGG, since the cross-omics table would then carry a different KEGG source
#' from the one Multi-ORA and the loadings analyses use.
#'
#' @param config Full pipeline config.
#' @param omics_type The layer whose precomputed results are being used.
#' @return Invisible NULL; called for its error.
assert_layer_kegg_local <- function(config, omics_type) {
    if (length(layers_with_kegg_download(config, omics_type)) == 0) {
        return(invisible(NULL))
    }
    key <- c(transcriptomics = "rna", proteomics = "proteomics")[[omics_type]]
    stop("modes.multiomics.enrichment.kegg_gmt is set, but the ", omics_type,
         " pathway results that cross-omics enrichment reuses were scored on the ",
         "online KEGG download (modes.", key, ".pathway.databases includes KEGG or ",
         "\"all\", or defaults to it). List the collections without KEGG and give the KEGG GMT as ",
         "modes.", key, ".pathway.gmt_file, so every layer uses the same release; ",
         "or remove kegg_gmt to keep the download everywhere.", call. = FALSE)
}


#' KEGG over-representation through the local GMT or the KEGG API
#'
#' \code{clusterProfiler::enricher()} on the local sets when they are given,
#' otherwise \code{clusterProfiler::enrichKEGG()}. Both return the same
#' enrichResult shape, and with the local sets the genes are NCBI gene ids
#' whatever \code{key_type} says.
#'
#' @param gene Query genes.
#' @param universe Background genes, or NULL.
#' @param kegg_org KEGG organism code, for the online route.
#' @param kegg_sets Result of \code{load_kegg_gene_sets()}, or NULL.
#' @param key_type keyType for \code{enrichKEGG()}.
#' @param ... Further arguments shared by both (size bounds, cutoffs).
#' @return An enrichResult, or NULL.
kegg_enrich <- function(gene, universe, kegg_org, kegg_sets = NULL,
                        key_type = "kegg", ...) {
    if (!is.null(kegg_sets)) {
        return(clusterProfiler::enricher(
            gene = gene, universe = universe,
            TERM2GENE = kegg_sets$t2g, TERM2NAME = kegg_sets$t2n, ...))
    }
    clusterProfiler::enrichKEGG(gene = gene, organism = kegg_org,
                                keyType = key_type, universe = universe, ...)
}


#' KEGG GSEA through the local GMT or the KEGG API
#'
#' \code{clusterProfiler::GSEA()} on the local sets when they are given,
#' otherwise \code{clusterProfiler::gseKEGG()}. The caller seeds the call.
#'
#' @param gene_list Named, decreasingly sorted ranking statistic.
#' @param kegg_org KEGG organism code, for the online route.
#' @param kegg_sets Result of \code{load_kegg_gene_sets()}, or NULL.
#' @param key_type keyType for \code{gseKEGG()}.
#' @param ... Further arguments shared by both.
#' @return A gseaResult, or NULL.
kegg_gsea <- function(gene_list, kegg_org, kegg_sets = NULL,
                      key_type = "kegg", ...) {
    if (!is.null(kegg_sets)) {
        return(clusterProfiler::GSEA(
            geneList = gene_list,
            TERM2GENE = kegg_sets$t2g, TERM2NAME = kegg_sets$t2n, ...))
    }
    clusterProfiler::gseKEGG(geneList = gene_list, organism = kegg_org,
                             keyType = key_type, ...)
}
