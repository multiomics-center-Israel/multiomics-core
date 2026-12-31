#' Core Enrichment Utilities
#'
#' Shared functions for gene set / pathway analysis across omics types.
#' Provides GMT reading, gene set loading, and ORA (Fisher's exact test).

# ==============================================================================
# GMT READING
# ==============================================================================

#' Read GMT file(s) for custom gene sets
#'
#' Accepts a single path or a character vector / list of paths. Multiple files
#' are read and merged into one collection so a config can point one omic's
#' `gmt_file` at several GMTs (e.g. GO + KEGG). Set names that repeat across
#' files keep the first occurrence.
#'
#' @param gmt_file Path to a GMT file, or a vector/list of GMT paths.
#' @return Named list of gene sets (character vectors), with a `descriptions`
#'   attribute mapping set name to its GMT description column.
#' @export
read_gmt <- function(gmt_file) {
    paths <- unlist(gmt_file, use.names = FALSE)
    if (length(paths) == 0L) {
        stop("gmt_file must be a non-empty path or list of paths")
    }
    # Merge branch: read each file singly, then concatenate (first name wins).
    if (length(paths) > 1) {
        merged <- list()
        descriptions <- character()
        for (gf in paths) {
            gs <- read_gmt(gf)
            new <- setdiff(names(gs), names(merged))
            merged[new] <- gs[new]
            d <- attr(gs, "descriptions")
            if (!is.null(d)) {
                d_new <- d[intersect(names(d), new)]
                descriptions[names(d_new)] <- d_new
            }
        }
        message("Merged ", length(merged), " gene sets from ",
                length(paths), " GMT files")
        attr(merged, "descriptions") <- descriptions
        return(merged)
    }

    if (!file.exists(paths)) {
        stop("GMT file not found: ", paths)
    }

    lines <- readLines(paths)
    gene_sets <- list()
    descriptions <- character()

    for (line in lines) {
        parts <- strsplit(line, "\t")[[1]]
        if (length(parts) >= 3) {
            set_name <- parts[1]
            genes <- parts[3:length(parts)]
            genes <- genes[genes != ""]
            gene_sets[[set_name]] <- genes
            descriptions[set_name] <- parts[2]
        }
    }

    message("Loaded ", length(gene_sets), " gene sets from GMT file")
    attr(gene_sets, "descriptions") <- descriptions
    gene_sets
}

# ==============================================================================
# GENE SET LOADING
# ==============================================================================

#' Pathway collections a gene layer's pathway step requests
#'
#' The one reading of \code{pathway.databases} with its per-layer default, so
#' the layer's own pathway step and the multiomics checks that depend on what
#' it loaded cannot disagree. An explicit empty list stays empty. The
#' \code{"all"} shorthand is expanded here, the same way
#' \code{load_gene_sets()} expands it, so a check for one collection sees it.
#'
#' @param pw_cfg The layer's \code{pathway} config block (may be NULL).
#' @param layer "rna" or "proteomics".
#' @return Character vector of requested collections.
#' @examples
#' resolve_pathway_databases(list(databases = list("GO")), "rna")  # "GO"
#' resolve_pathway_databases(NULL, "proteomics")  # "GO" "KEGG" "Reactome"
#' resolve_pathway_databases(list(databases = list("all")), "rna")  # all three
resolve_pathway_databases <- function(pw_cfg, layer = c("rna", "proteomics")) {
    layer <- match.arg(layer)
    defaults <- list(rna = c("GO", "KEGG"),
                     proteomics = c("GO", "KEGG", "Reactome"))
    dbs <- as.character(unlist(pw_cfg$databases %||% defaults[[layer]], use.names = FALSE))
    if ("all" %in% dbs) dbs <- c("GO", "KEGG", "Reactome")
    dbs
}

#' Load gene sets from various sources
#'
#' @param organism Organism name (used for OrgDb/KEGG lookups)
#' @param pathway_database Character vector of databases to use (e.g. "GO", "KEGG")
#' @param gmt_file Optional custom GMT path, or a vector/list of paths. A single
#'   path becomes one collection named "custom"; several paths stay separate,
#'   one collection per file named after its basename, so each source is scored
#'   and FDR-corrected on its own.
#' @param annotation Gene annotation data frame (with gene_id and entrez_id columns)
#' @return Named list of gene set collections (each a named list of character vectors)
#' @export
load_gene_sets <- function(organism,
                           pathway_database = c("GO", "KEGG"),
                           gmt_file = NULL,
                           annotation = NULL,
                           target_id_type = "ensembl") {

    # Expand "all" shorthand to all supported databases
    if ("all" %in% pathway_database) {
        pathway_database <- c("GO", "KEGG", "Reactome")
    }

    gene_sets <- list()
    org_info <- get_organism_info(organism)

    # Custom GMT takes priority. gmt_file may be a vector/list of paths (GO +
    # KEGG, etc.); keep only those that exist and merge via read_gmt().
    # as.character() matters: gmt_file is NULL whenever the config says
    # `gmt_file: null`, and unlist(NULL) stays NULL. file.exists(NULL) is an
    # error, not FALSE, so without the coercion every built-in GO/KEGG run
    # aborted here and was reported as "no gene sets" by the caller's tryCatch.
    requested_gmt_paths <- as.character(unlist(gmt_file, use.names = FALSE))
    requested_gmt_paths <- requested_gmt_paths[nzchar(requested_gmt_paths)]
    missing_gmt_paths <- requested_gmt_paths[!file.exists(requested_gmt_paths)]
    if (length(missing_gmt_paths) > 0) {
        warning("Some GMT files were not found and will be skipped: ",
                paste(missing_gmt_paths, collapse = ", "))
    }
    gmt_paths <- requested_gmt_paths[file.exists(requested_gmt_paths)]
    if (length(gmt_paths) > 0) {
        # One GMT keeps the historical "custom" collection name. Several GMTs
        # stay separate, one collection per file, so that each source gets its
        # own result table and its own multiple-testing correction — merging
        # them would pool unrelated (and often redundant) sets into a single
        # FDR family.
        if (length(gmt_paths) == 1) {
            collection_names <- "custom"
        } else {
            # Uniqueness has to be established on the name the output will
            # actually carry. save_pathway_results() writes each collection
            # through gsub("[^a-zA-Z0-9_-]", "_", ...), so GO.v1.gmt and
            # GO_v1.gmt are two collections that land on one filename and the
            # second overwrites the first. Normalise first, then make unique.
            #
            # The reserved names are those this function gives its own
            # collections further down. The GMTs are loaded first, so a file
            # called KEGG.gmt would take the gene_sets$KEGG slot and then be
            # silently overwritten when KEGG is requested as well -- a collision
            # the pooled "custom" name could not produce. Seeding make.unique()
            # with them renames only a file that actually collides,
            # deterministically, and leaves every other name exactly as it is.
            # Uniqueness is decided on the lower-cased name, because the files
            # these become collide on a case-insensitive filesystem: kegg.gmt
            # beside the built-in KEGG writes pathway_<contrast>_kegg_fgsea.csv
            # and pathway_<contrast>_KEGG_fgsea.csv, which are one file on macOS
            # and Windows. The file's own capitalisation is put back afterwards,
            # so a name that did not collide is untouched and one that did keeps
            # its case with the suffix appended.
            reserved <- c("GO", "GO_BP", "GO_CC", "GO_MF", "KEGG", "Reactome")
            output_safe <- gsub("[^a-zA-Z0-9_-]", "_",
                                tools::file_path_sans_ext(basename(gmt_paths)))
            keys <- make.unique(
                c(tolower(reserved), tolower(output_safe)),
                sep = "_")[-seq_along(reserved)]
            collection_names <- vapply(seq_along(output_safe), function(i) {
                lower <- tolower(output_safe[i])
                if (identical(keys[i], lower)) {
                    output_safe[i]
                } else {
                    # make.unique() only ever appends to the string it was given
                    paste0(output_safe[i], substring(keys[i], nchar(lower) + 1L))
                }
            }, character(1))
        }

        for (i in seq_along(gmt_paths)) {
            gene_sets[[collection_names[i]]] <- read_gmt(gmt_paths[i])
            message("Loaded gene set collection '", collection_names[i],
                    "' from: ", gmt_paths[i])
        }

        # Validate GMT coverage against annotation features if available
        if (!is.null(annotation) && "gene_id" %in% colnames(annotation)) {
            feature_ids <- annotation$gene_id
        } else if (!is.null(annotation)) {
            feature_ids <- annotation[[1]]
        } else {
            feature_ids <- NULL
        }

        if (!is.null(feature_ids) && length(feature_ids) > 0) {
            for (nm in collection_names) {
                gmt_val <- tryCatch(
                    validate_gmt(gene_sets[[nm]], feature_ids, verbose = TRUE),
                    error = function(e) {
                        warning("GMT validation failed for '", nm, "': ", e$message)
                        NULL
                    }
                )
                # An empty result is a real answer: falling back to the
                # unfiltered sets would test the pathways validation just
                # rejected. The collection stays, empty, so a non-model run is
                # not sent to the GO/KEGG fallback below, and
                # run_pathway_analysis() skips it.
                if (!is.null(gmt_val)) {
                    gene_sets[[nm]] <- gmt_val$filtered_pathways
                    if (length(gmt_val$filtered_pathways) == 0) {
                        warning("GMT '", nm, "': none of its ",
                                gmt_val$n_pathways_original,
                                " pathways passed validation against the data ",
                                "(too few or too many members found); the ",
                                "collection is left empty and will not be tested.",
                                call. = FALSE)
                    } else {
                        message("GMT '", nm, "' filtered to ",
                                length(gmt_val$filtered_pathways),
                                " pathways with coverage in data")
                    }
                }
            }
        }
    }

    # For non-model organisms with a KEGG code, auto-fetch KEGG pathways
    if (!org_info$supported && length(gene_sets) == 0 && !is.na(org_info$kegg)) {
        message("Non-model organism with KEGG code '", org_info$kegg,
                "' — attempting to fetch KEGG pathways via KEGGREST...")
        kegg_sets <- tryCatch(
            fetch_kegg_via_rest(org_info$kegg),
            error = function(e) {
                warning("Failed to fetch KEGG pathways via REST: ", e$message)
                list()
            }
        )
        if (length(kegg_sets) > 0) {
            gene_sets$KEGG <- kegg_sets
            message("Loaded ", length(kegg_sets), " KEGG pathways via KEGGREST")
        }
    }

    if (!org_info$supported && length(gene_sets) == 0) {
        # Fallback: try to generate GMT from GO or KEGG via biomaRt/KEGGREST
        message("Attempting to generate gene sets for non-model organism: ", organism)

        go_sets <- tryCatch({
            generate_gmt_from_go(organism, id_type = "symbol", verbose = TRUE)
        }, error = function(e) {
            message("  GO GMT generation failed: ", e$message)
            list()
        })

        if (length(go_sets) > 0) {
            gene_sets$GO <- go_sets
            message("Generated ", length(go_sets), " GO gene sets via biomaRt")
        } else if (!is.na(org_info$kegg)) {
            kegg_sets <- tryCatch({
                generate_gmt_from_kegg(org_info$kegg, verbose = TRUE)
            }, error = function(e) {
                message("  KEGG GMT generation failed: ", e$message)
                list()
            })
            if (length(kegg_sets) > 0) {
                gene_sets$KEGG <- kegg_sets
                message("Generated ", length(kegg_sets), " KEGG gene sets")
            }
        }

        if (length(gene_sets) == 0) {
            warning("Organism '", organism, "' not supported for standard pathway databases. ",
                    "Provide a GMT file for pathway analysis.")
            return(gene_sets)
        }
    }

    if (org_info$supported) {

        # GO terms via OrgDb — split by ontology (BP, CC, MF)
        # Accept "GO" (loads all 3 ontologies separately) or specific "GO_BP", "GO_CC", "GO_MF"
        go_requested <- any(grepl("^GO", pathway_database))
        if (go_requested) {
            tryCatch({
                if (!is.na(org_info$orgdb) && requireNamespace(org_info$orgdb, quietly = TRUE)) {
                    orgdb <- getExportedValue(org_info$orgdb, org_info$orgdb)

                    go_keytype <- if (target_id_type == "symbol") "SYMBOL" else "ENSEMBL"

                    available_keytypes <- AnnotationDbi::keytypes(orgdb)
                    if (!go_keytype %in% available_keytypes) {
                        message("Keytype '", go_keytype, "' not available in OrgDb. ",
                                "Falling back to ENSEMBL.")
                        go_keytype <- "ENSEMBL"
                    }

                    go_all <- AnnotationDbi::select(
                        orgdb,
                        keys = AnnotationDbi::keys(orgdb, keytype = go_keytype),
                        columns = c(go_keytype, "GO", "ONTOLOGY"),
                        keytype = go_keytype
                    )
                    go_all <- go_all[!is.na(go_all$GO) & !is.na(go_all$ONTOLOGY), ]

                    # Determine which GO ontologies to load
                    if ("GO" %in% pathway_database) {
                        go_onts <- c("BP", "CC", "MF")
                    } else {
                        go_onts <- sub("^GO_", "", grep("^GO_", pathway_database, value = TRUE))
                    }

                    for (ont in go_onts) {
                        go_sub <- go_all[go_all$ONTOLOGY == ont, ]
                        if (nrow(go_sub) == 0) next
                        go_sets <- split(go_sub[[go_keytype]], go_sub$GO)
                        go_sets <- go_sets[lengths(go_sets) >= 10 & lengths(go_sets) <= 500]
                        gs_name <- paste0("GO_", ont)
                        gene_sets[[gs_name]] <- go_sets
                        message("Loaded ", length(go_sets), " ", gs_name,
                                " gene sets (keytype: ", go_keytype, ")")
                    }
                }
            }, error = function(e) {
                warning("Failed to load GO terms: ", e$message)
            })
        }

        # Reactome pathways via ReactomePA
        if ("Reactome" %in% pathway_database) {
            tryCatch({
                if (requireNamespace("ReactomePA", quietly = TRUE)) {
                    orgdb <- getExportedValue(org_info$orgdb, org_info$orgdb)

                    # ReactomePA needs Entrez IDs — build gene set lists keyed by target_id_type
                    all_keys <- AnnotationDbi::keys(orgdb, keytype = if (target_id_type == "symbol") "SYMBOL" else "ENSEMBL")
                    id_map <- tryCatch(
                        AnnotationDbi::select(orgdb,
                            keys = all_keys,
                            keytype = if (target_id_type == "symbol") "SYMBOL" else "ENSEMBL",
                            columns = c(if (target_id_type == "symbol") "SYMBOL" else "ENSEMBL", "ENTREZID")),
                        error = function(e) NULL
                    )

                    if (!is.null(id_map) && nrow(id_map) > 0) {
                        id_map <- id_map[!is.na(id_map$ENTREZID), ]
                        entrez_to_target <- setNames(
                            id_map[[if (target_id_type == "symbol") "SYMBOL" else "ENSEMBL"]],
                            id_map$ENTREZID
                        )

                        # Fetch Reactome pathway-gene mappings
                        reactome_organism <- gsub(" ", "_", organism)
                        reactome_db <- tryCatch(
                            ReactomePA:::get_Reactome_Env(),
                            error = function(e) NULL
                        )
                        if (is.null(reactome_db)) {
                            # Fallback: use enrichPathway on a dummy gene to trigger DB download,
                            # then extract the gene sets
                            reactome_gene2path <- tryCatch({
                                rpa <- reactome.db::reactomeEXTID2PATHID
                                rpa_df <- AnnotationDbi::toTable(rpa)
                                rpa_df
                            }, error = function(e) NULL)
                        } else {
                            reactome_gene2path <- tryCatch(
                                AnnotationDbi::toTable(reactome_db),
                                error = function(e) NULL
                            )
                        }

                        # Build Reactome gene sets from reactome.db directly
                        reactome_sets <- tryCatch({
                            if (requireNamespace("reactome.db", quietly = TRUE)) {
                                path2ext <- AnnotationDbi::toTable(reactome.db::reactomePATHID2EXTID)
                                path2name <- AnnotationDbi::toTable(reactome.db::reactomePATHID2NAME)
                                # Filter to organism
                                org_key <- organism
                                path2name_org <- path2name[grepl(org_key, path2name$path_name, ignore.case = TRUE), ]
                                if (nrow(path2name_org) == 0) path2name_org <- path2name
                                path2ext_org <- path2ext[path2ext$DB_ID %in% path2name_org$DB_ID, ]

                                # Map Entrez to target ID type
                                path2ext_org$target_id <- entrez_to_target[path2ext_org$gene_id]
                                path2ext_org <- path2ext_org[!is.na(path2ext_org$target_id), ]

                                # Create named gene sets
                                r_sets <- split(path2ext_org$target_id, path2ext_org$DB_ID)
                                r_sets <- r_sets[lengths(r_sets) >= 10 & lengths(r_sets) <= 500]

                                # Use pathway names instead of IDs
                                name_map <- setNames(path2name_org$path_name, path2name_org$DB_ID)
                                name_map <- sub(paste0("^", org_key, ": "), "", name_map)
                                new_names <- name_map[names(r_sets)]
                                has_name <- !is.na(new_names) & nzchar(new_names)
                                names(r_sets)[has_name] <- new_names[has_name]
                                r_sets
                            } else NULL
                        }, error = function(e) {
                            message("reactome.db extraction failed: ", e$message)
                            NULL
                        })

                        if (!is.null(reactome_sets) && length(reactome_sets) > 0) {
                            gene_sets$Reactome <- reactome_sets
                            message("Loaded ", length(reactome_sets), " Reactome pathways")
                        }
                    }
                } else {
                    message("ReactomePA not installed. Install with: BiocManager::install('ReactomePA')")
                }
            }, error = function(e) {
                warning("Failed to load Reactome pathways: ", e$message)
            })
        }

        # KEGG pathways
        if ("KEGG" %in% pathway_database && !is.na(org_info$kegg)) {
            tryCatch({
                # Cache clusterProfiler KEGG download (network call)
                kegg_cache_dir <- file.path(tempdir(), "kegg_cache")
                kegg_cp_cache <- file.path(kegg_cache_dir, paste0("kegg_cp_", org_info$kegg, ".rds"))
                if (file.exists(kegg_cp_cache) &&
                    difftime(Sys.time(), file.mtime(kegg_cp_cache), units = "days") < 7) {
                    kegg_gene <- readRDS(kegg_cp_cache)
                    message("Using cached clusterProfiler KEGG data for '", org_info$kegg, "'")
                } else {
                    kegg_gene <- clusterProfiler::download_KEGG(org_info$kegg, keggType = "KEGG")
                    dir.create(kegg_cache_dir, recursive = TRUE, showWarnings = FALSE)
                    tryCatch(saveRDS(kegg_gene, kegg_cp_cache), error = function(e) NULL)
                }

                if (!is.null(kegg_gene) && nrow(kegg_gene$KEGGPATHID2EXTID) > 0) {
                    kegg_df <- kegg_gene$KEGGPATHID2EXTID

                    if (!is.null(annotation) && "entrez_id" %in% colnames(annotation)) {
                        entrez_to_gene <- annotation[!is.na(annotation$entrez_id),
                                                     c("gene_id", "entrez_id")]
                        kegg_df <- merge(kegg_df, entrez_to_gene,
                                         by.x = "to", by.y = "entrez_id")
                        kegg_sets <- split(kegg_df$gene_id, kegg_df$from)
                    } else {
                        kegg_sets <- split(kegg_df$to, kegg_df$from)
                    }

                    kegg_sets <- kegg_sets[lengths(kegg_sets) >= 10 & lengths(kegg_sets) <= 500]

                    # Attach pathway ID -> name lookup so the report shows readable
                    # names, not bare IDs. KEGGPATHID2NAME keys often drop the
                    # organism prefix (e.g. "04110" vs "hsa04110"), so fall back to
                    # matching on the digit portion when the prefixed ID misses.
                    if (!is.null(kegg_gene$KEGGPATHID2NAME) &&
                        nrow(kegg_gene$KEGGPATHID2NAME) > 0) {
                        id2name <- setNames(kegg_gene$KEGGPATHID2NAME$to,
                                            kegg_gene$KEGGPATHID2NAME$from)
                        set_ids <- names(kegg_sets)
                        kegg_names <- id2name[set_ids]
                        miss <- is.na(kegg_names)
                        kegg_names[miss] <- id2name[sub("^[a-z]+", "", set_ids[miss])]
                        names(kegg_names) <- set_ids
                        attr(kegg_sets, "descriptions") <- kegg_names
                    }

                    gene_sets$KEGG <- kegg_sets
                    message("Loaded ", length(kegg_sets), " KEGG pathways")
                }
            }, error = function(e) {
                warning("Failed to load KEGG pathways via clusterProfiler: ", e$message)
            })

            # Fallback: fetch KEGG directly via KEGGREST (works for non-model organisms
            # where clusterProfiler fails due to missing Entrez ID mappings)
            if (is.null(gene_sets$KEGG) || length(gene_sets$KEGG) == 0) {
                message("Trying KEGGREST fallback for organism code '", org_info$kegg, "'...")
                kegg_sets <- tryCatch(
                    fetch_kegg_via_rest(org_info$kegg),
                    error = function(e) {
                        warning("KEGGREST fallback also failed: ", e$message)
                        list()
                    }
                )
                if (length(kegg_sets) > 0) {
                    gene_sets$KEGG <- kegg_sets
                    message("Loaded ", length(kegg_sets), " KEGG pathways via KEGGREST")
                }
            }
        }
    }

    if (length(gene_sets) == 0) {
        warning("No gene sets loaded. Pathway analysis will be skipped.")
    }

    gene_sets
}

# ==============================================================================
# OVER-REPRESENTATION ANALYSIS
# ==============================================================================

#' Run over-representation analysis (Fisher's exact test)
#'
#' @param sig_genes Significant gene IDs
#' @param gene_sets Named list of gene sets
#' @param background Background gene IDs
#' @param min_size Minimum gene set size
#' @param max_size Maximum gene set size
#' @return Data frame of ORA results
#' @export
run_ora <- function(sig_genes, gene_sets, background, min_size = 10, max_size = 500) {

    # Size-filter on the members actually measured, not on raw GMT size. A set
    # with 300 GMT members but 3 in the background carries no information yet
    # still consumed a slot in the BH denominator, and could surface as a
    # "significant" term backed by a handful of features. This also makes ORA
    # test the same collection fgsea() does, which filters the same way.
    gs_measured <- lapply(gene_sets, intersect, y = background)
    gs_sizes <- lengths(gs_measured)
    gs_filtered <- gs_measured[gs_sizes >= min_size & gs_sizes <= max_size]

    if (length(gs_filtered) == 0) return(data.frame())

    results <- lapply(names(gs_filtered), function(gs_name) {
        gs_genes <- gs_filtered[[gs_name]]
        sig_in_gs <- length(intersect(sig_genes, gs_genes))
        sig_not_gs <- length(sig_genes) - sig_in_gs
        gs_not_sig <- length(gs_genes) - sig_in_gs
        neither <- length(background) - length(sig_genes) - gs_not_sig

        mat <- matrix(c(sig_in_gs, gs_not_sig, sig_not_gs, neither), nrow = 2)
        if (any(mat < 0)) return(NULL)

        test <- fisher.test(mat, alternative = "greater")

        data.frame(
            pathway = gs_name,
            size = length(gs_genes),
            overlap = sig_in_gs,
            pvalue = test$p.value,
            odds_ratio = test$estimate,
            stringsAsFactors = FALSE
        )
    })

    results_df <- do.call(rbind, results[!sapply(results, is.null)])

    if (nrow(results_df) > 0) {
        results_df$padj <- p.adjust(results_df$pvalue, method = "BH")
        results_df <- results_df[order(results_df$pvalue), ]
    }

    results_df
}

# ==============================================================================
# KEGG VIA KEGGREST (FOR NON-MODEL ORGANISMS)
# ==============================================================================

#' Fetch KEGG pathways directly via KEGGREST for any organism with a KEGG code
#'
#' @param kegg_code Three-letter KEGG organism code (e.g. "gla", "hsa")
#' @param min_size Minimum genes per pathway (default 3)
#' @return Named list of gene sets (character vectors of gene IDs)
fetch_kegg_via_rest <- function(kegg_code, min_size = 3, cache_dir = NULL,
                                cache_days = 7) {
    if (!requireNamespace("KEGGREST", quietly = TRUE)) {
        stop("KEGGREST package required. Install with: BiocManager::install('KEGGREST')")
    }

    # --- Local cache: avoid hitting KEGG REST API every run ---
    if (is.null(cache_dir)) {
        cache_dir <- file.path(tempdir(), "kegg_cache")
    }
    cache_file <- file.path(cache_dir, paste0("kegg_", kegg_code, ".rds"))

    if (file.exists(cache_file)) {
        cache_age <- difftime(Sys.time(), file.mtime(cache_file), units = "days")
        if (cache_age < cache_days) {
            cached <- readRDS(cache_file)
            message("Using cached KEGG data for '", kegg_code,
                    "' (", round(as.numeric(cache_age), 1), " days old)")
            return(cached)
        }
    }

    # Bulk fetch: all gene <-> pathway links for this organism
    links <- KEGGREST::keggLink("pathway", kegg_code)
    if (length(links) == 0) return(list())

    # links: names = "org:GENEID", values = "path:orgNNNNN"
    gene_ids <- sub(paste0("^", kegg_code, ":"), "", names(links))
    pathway_ids <- sub("^path:", "", unname(links))

    pw_genes <- split(gene_ids, pathway_ids)
    pw_genes <- pw_genes[lengths(pw_genes) >= min_size]

    # Fetch pathway names for readable labels
    pw_names <- tryCatch({
        pw_list <- KEGGREST::keggList("pathway", kegg_code)
        setNames(sub(" - .*$", "", pw_list), names(pw_list))
    }, error = function(e) NULL)

    # Rename from IDs to readable names where possible
    if (!is.null(pw_names)) {
        new_names <- pw_names[names(pw_genes)]
        has_name <- !is.na(new_names)
        names(pw_genes)[has_name] <- paste0(names(pw_genes)[has_name], " ", new_names[has_name])
    }

    # Save to cache
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    tryCatch(saveRDS(pw_genes, cache_file), error = function(e) NULL)

    pw_genes
}

# ==============================================================================
# PATHWAY ANALYSIS (fGSEA + ORA + Plots)
# Shared pathway helpers used by rnaseq and proteomics pipelines.
# Expects generic DE table interface (FeatureID, log2FoldChange, pvalue, padj, stat).
# ==============================================================================

#' Look up GO term names from GO IDs
#'
#' @param go_ids Character vector of GO IDs (e.g., "GO:0000001")
#' @return Named vector with GO IDs as names and term names as values
lookup_go_term_names <- function(go_ids) {
    if (length(go_ids) == 0) return(character(0))

    # Initialize with IDs as fallback
    term_names <- setNames(go_ids, go_ids)

    # Try GO.db package first
    if (requireNamespace("GO.db", quietly = TRUE)) {
        tryCatch({
            # Filter to valid GO IDs present in GO.db (some may be obsolete)
            valid_keys <- AnnotationDbi::keys(GO.db::GO.db, keytype = "GOID")
            valid_ids <- go_ids[go_ids %in% valid_keys]
            if (length(valid_ids) > 0) {
                go_terms <- AnnotationDbi::select(
                    GO.db::GO.db,
                    keys = valid_ids,
                    columns = "TERM",
                    keytype = "GOID"
                )
                # Update names where we got results
                matched <- match(go_ids, go_terms$GOID)
                has_term <- !is.na(matched) & !is.na(go_terms$TERM[matched])
                term_names[has_term] <- go_terms$TERM[matched[has_term]]
            }
        }, error = function(e) {
            message("Could not look up GO terms: ", e$message)
        })
    }

    term_names
}

# =============================================================================
# KEGG pathway classification
# =============================================================================

#' Fetch and cache KEGG's BRITE classification of pathway maps
#'
#' KEGG's reference maps are pan-species. An organism with no KEGG code of its
#' own is therefore tested against the whole map universe, and vertebrate organ
#' or human-disease maps can score well purely because the orthologs underneath
#' them are generic -- kinases, ion channels, cytoskeleton -- that KEGG happens
#' to file under a human organ. Knowing each map's class lets a project exclude
#' those from its report rather than read them as findings.
#'
#' Fail-open by contract: every failure path -- no network, timeout, an
#' unexpected BRITE layout, an empty parse, an unreadable cache -- returns NULL,
#' which \code{keep_kegg_pathways()} treats as "classification unavailable, keep
#' everything". It never returns an empty table, because a caller cannot tell
#' that apart from "nothing is classified" and would exclude the lot.
#'
#' @param cache_dir Directory for the cached RDS. Defaults to a `kegg_cache`
#'   folder under \code{tempdir()}, matching \code{fetch_kegg_via_rest()}. That
#'   spares repeated downloads within one R session; it does not persist across
#'   sessions, and is not meant to.
#' @param cache_days Refetch once the cached copy is older than this.
#' @param timeout_sec Bound on the download, so a hanging endpoint cannot stall
#'   a pipeline run.
#' @return Data frame with columns `pathway_id` (the bare five-digit map
#'   number), `category`, `subcategory`, `pathway_name`; or NULL when the
#'   classification could not be obtained.
kegg_pathway_categories <- function(cache_dir = NULL, cache_days = 7,
                                    timeout_sec = 30) {
    if (is.null(cache_dir)) cache_dir <- file.path(tempdir(), "kegg_cache")
    cache_file <- file.path(cache_dir, "kegg_pathway_categories.rds")

    if (file.exists(cache_file)) {
        cache_age <- difftime(Sys.time(), file.mtime(cache_file), units = "days")
        cached <- if (as.numeric(cache_age) < cache_days) {
            tryCatch(readRDS(cache_file), error = function(e) NULL)
        } else NULL
        # A cache that is stale, unreadable or not the shape we wrote is simply
        # not a cache: fall through and fetch again.
        if (.is_kegg_category_table(cached)) return(cached)
    }

    lines <- tryCatch(
        withr::with_options(list(timeout = timeout_sec), {
            con <- url("https://rest.kegg.jp/get/br:br08901", open = "r")
            on.exit(close(con), add = TRUE)
            readLines(con, warn = FALSE)
        }),
        error = function(e) {
            message("  KEGG pathway classification unavailable (",
                    conditionMessage(e), ")")
            NULL
        }
    )
    res <- parse_kegg_brite_pathways(lines)
    if (is.null(res)) return(NULL)

    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    tryCatch(saveRDS(res, cache_file), error = function(e) NULL)
    res
}


#' Is this the classification table we wrote?
#'
#' @param x Object read back from the cache.
#' @return TRUE when \code{x} is a non-empty table with the expected columns.
#' @keywords internal
.is_kegg_category_table <- function(x) {
    is.data.frame(x) && nrow(x) > 0 &&
        all(c("pathway_id", "category", "subcategory", "pathway_name") %in% names(x))
}


#' Parse KEGG's br08901 hierarchy into one row per pathway map
#'
#' The flat file nests `A` categories over `B` subcategories over `C` pathway
#' lines; anything else in it (headers, markup, blank lines) is not a pathway
#' and is skipped. Kept separate from the download so the parse can be tested
#' against a fixture without a network call.
#'
#' @param lines Character vector of the BRITE flat file's lines, or NULL.
#' @return Data frame of `pathway_id`, `category`, `subcategory`,
#'   `pathway_name`, or NULL when nothing parsed -- never an empty table, since
#'   "no pathway is classified" and "exclude everything" must not look alike.
parse_kegg_brite_pathways <- function(lines) {
    if (is.null(lines) || length(lines) == 0) return(NULL)

    # KEGG has shipped this hierarchy with and without bold markup around the
    # heading text, so headings are read with it stripped either way.
    strip_markup <- function(x) trimws(gsub("<[^>]*>", "", x))

    # A and B headings carry their own BRITE hierarchy code before the readable
    # name ("09150 Organismal Systems"). The config matches on the name, so the
    # code comes off; a heading that carries none is left as it is. Applied to
    # headings only -- a pathway's name has already had its map number removed,
    # and one that happened to begin with digits must keep them.
    heading <- function(x) sub("^[0-9]{5}[[:space:]]+", "", strip_markup(x))

    category <- NA_character_
    subcategory <- NA_character_
    ids <- character(0); cats <- character(0)
    subs <- character(0); names_ <- character(0)

    for (ln in lines) {
        if (grepl("^A", ln)) {
            category <- heading(sub("^A", "", ln))
            subcategory <- NA_character_
        } else if (grepl("^B", ln)) {
            subcategory <- heading(sub("^B", "", ln))
        } else if (grepl("^C\\s+[0-9]{5}\\s", ln)) {
            ids <- c(ids, sub("^C\\s+([0-9]{5})\\s+.*$", "\\1", ln))
            cats <- c(cats, category)
            subs <- c(subs, subcategory)
            names_ <- c(names_, strip_markup(sub("^C\\s+[0-9]{5}\\s+", "", ln)))
        }
    }
    if (length(ids) == 0) {
        message("  KEGG pathway classification: no pathway lines found, ",
                "so the hierarchy could not be read")
        return(NULL)
    }

    data.frame(pathway_id = ids, category = cats, subcategory = subs,
               pathway_name = names_, stringsAsFactors = FALSE)
}


#' Add pathway names to fGSEA/ORA results
#'
#' @param pathway_df Data frame with pathway analysis results (has 'pathway' column)
#' @param database Character string indicating the database ("GO", "KEGG", etc.)
#' @return Data frame with added 'pathway_name' column
add_pathway_names <- function(pathway_df, database, gene_sets = NULL) {
    if (is.null(pathway_df) || nrow(pathway_df) == 0) return(pathway_df)
    if (!"pathway" %in% colnames(pathway_df)) return(pathway_df)

    pathway_ids <- pathway_df$pathway

    if (database == "GO" || grepl("^GO", database, ignore.case = TRUE)) {
        # Prefer the names the collection already carries — a custom GO GMT
        # names its own terms, and the biomaRt-generated sets attach the same
        # GO term names — then fill any gap from GO.db.
        descriptions <- if (!is.null(gene_sets)) attr(gene_sets, "descriptions") else NULL
        names_vec <- if (!is.null(descriptions)) unname(descriptions[pathway_ids]) else
            rep(NA_character_, length(pathway_ids))
        unnamed <- is.na(names_vec) | !nzchar(names_vec)
        if (any(unnamed)) {
            looked_up <- lookup_go_term_names(pathway_ids[unnamed])
            names_vec[unnamed] <- unname(looked_up[pathway_ids[unnamed]])
        }
        pathway_df$pathway_name <- names_vec
    } else if (database == "KEGG" || grepl("KEGG", database, ignore.case = TRUE)) {
        # Use the ID -> name lookup attached by load_gene_sets(); fall back to the
        # bare ID for any pathway without a resolved name (e.g. KEGGREST fallback
        # sets, which already carry the name in the pathway ID itself).
        descriptions <- if (!is.null(gene_sets)) attr(gene_sets, "descriptions") else NULL
        if (!is.null(descriptions)) {
            names_vec <- unname(descriptions[pathway_ids])
            names_vec[is.na(names_vec)] <- pathway_ids[is.na(names_vec)]
            pathway_df$pathway_name <- names_vec
        } else {
            pathway_df$pathway_name <- pathway_ids
        }
    } else {
        # For custom GMT, use descriptions attribute if available
        descriptions <- if (!is.null(gene_sets)) attr(gene_sets, "descriptions") else NULL
        if (!is.null(descriptions)) {
            pathway_df$pathway_name <- unname(descriptions[pathway_ids])
        } else {
            pathway_df$pathway_name <- pathway_ids
        }
        # For entries where description is still a GO ID, look up the term name
        is_go_id <- grepl("^GO:[0-9]+$", pathway_df$pathway_name)
        if (any(is_go_id)) {
            go_names <- lookup_go_term_names(pathway_df$pathway_name[is_go_id])
            pathway_df$pathway_name[is_go_id] <- unname(go_names)
        }
    }

    # Reorder columns to put pathway_name right after pathway
    cols <- colnames(pathway_df)
    pathway_idx <- which(cols == "pathway")
    new_order <- c(
        cols[1:pathway_idx],
        "pathway_name",
        setdiff(cols[(pathway_idx + 1):length(cols)], "pathway_name")
    )
    pathway_df <- pathway_df[, new_order, drop = FALSE]

    pathway_df
}

#' Build the ranked gene vector fgsea scores one contrast on
#'
#' The ranking source is chosen for the whole table, on usable values rather
#' than on column presence. \code{load_precomputed_rna_de()} always emits a
#' `stat` column and fills it with NA when the source export carries no Wald or
#' t statistic, so testing presence alone selected a column of NAs, dropped
#' every rank, handed fgsea an empty vector, and reported "no gene set overlap"
#' for every collection -- with the fallback below never firing and nothing in
#' the log saying the ranking had failed rather than the biology.
#'
#' One source per table. A row the chosen source cannot rank is dropped, never
#' filled from the other one: two ranking scales mixed into one vector is not a
#' ranking, and the reader has no way to tell which rows came from which.
#'
#' \code{is.numeric()} states the requirement the gate actually has, rather than
#' leaning on \code{is.finite()} to reject a non-numeric column as a side
#' effect -- a factor is an integer vector underneath. A `stat` that is not a
#' usable numeric ranking source takes the fallback instead of erroring. No
#' coercion is attempted: every producer in this pipeline already emits numeric.
#'
#' @param res One contrast's DE table. Needs `FeatureID`, and either a usable
#'   `stat` column or `log2FoldChange` and `pvalue`.
#' @return Named numeric vector of finite ranks, sorted decreasing. Empty when
#'   neither source yields a finite value.
#' @keywords internal
.build_fgsea_ranks <- function(res) {
    stat_usable <- "stat" %in% colnames(res) &&
        is.numeric(res$stat) &&
        any(is.finite(res$stat))

    ranks <- if (stat_usable) {
        setNames(res$stat, res$FeatureID)
    } else {
        setNames(
            sign(res$log2FoldChange) * -log10(res$pvalue + 1e-300),
            res$FeatureID
        )
    }

    # is.finite() rather than !is.na(): Inf and -Inf survive an NA test, and
    # fgsea does not reject them, it ranks on them.
    ranks <- ranks[is.finite(ranks)]
    sort(ranks, decreasing = TRUE)
}


#' Restrict gene sets to the ranked genes and the size window
#'
#' Applies the rule fgsea applies internally (unique members found in the
#' ranking, then \code{min_size <= size <= max_size}), so a method given these
#' sets tests exactly the sets fgsea tests, with the same members. One
#' exception: a set holding every ranked gene is dropped (with a message),
#' because a competitive test has no genes outside it to compare against.
#'
#' @param gs Named list of character vectors (one gene set per element).
#' @param ranks Named numeric vector of ranks.
#' @param min_size,max_size Inclusive set-size window after intersection.
#' @return Named list of character vectors, each a proper subset of
#'   \code{names(ranks)}.
#' @keywords internal
.filter_sets_to_ranks <- function(gs, ranks, min_size, max_size) {
    ids <- names(ranks)
    kept <- lapply(gs, function(p) ids[unique(stats::na.omit(match(p, ids)))])
    sizes <- lengths(kept)
    kept <- kept[sizes >= min_size & sizes <= max_size]
    full <- lengths(kept) == length(ids)
    if (any(full)) {
        message("    cameraPR: dropped ", sum(full), " set(s) holding every ranked gene ",
                "(nothing outside the set to compare): ",
                paste(names(kept)[full], collapse = ", "))
    }
    kept[!full]
}

#' Competitive gene-set test on a pre-ranked statistic (limma::cameraPR)
#'
#' cameraPR compares the mean statistic of a set's members with that of the
#' other genes, allowing for a fixed inter-gene correlation. limma adds an FDR
#' column only when more than one set is tested, so the BH adjustment is done
#' here, always.
#'
#' @param ranks Named numeric vector of finite ranking statistics (one per gene).
#' @param sets Named list of character vectors, already restricted to
#'   \code{names(ranks)} (see \code{.filter_sets_to_ranks()}).
#' @param inter_gene_cor Assumed inter-gene correlation, at least 0 and below 1.
#'   Negative values are rejected: cameraPR's variance inflation factor
#'   1 + rho * (n - 1) is negative for sets larger than 1 - 1/rho, which
#'   gives NaN p-values.
#' @param use_ranks Logical; use the rank-based version of the test.
#' @return data.frame with \code{pathway}, \code{NGenes}, \code{Direction},
#'   \code{PValue}, \code{FDR}, \code{inter_gene_cor} and \code{use_ranks},
#'   ordered by \code{PValue}. Zero rows when there is nothing to test. The two
#'   settings are written into every row so the report can describe the test
#'   that produced the table.
run_camerapr <- function(ranks, sets, inter_gene_cor = 0.01, use_ranks = FALSE) {
    if (!is.numeric(inter_gene_cor) || length(inter_gene_cor) != 1L ||
        !is.finite(inter_gene_cor) || inter_gene_cor < 0 || inter_gene_cor >= 1) {
        stop("run_camerapr(): inter_gene_cor must be one number in [0, 1).",
             call. = FALSE)
    }
    if (!is.logical(use_ranks) || length(use_ranks) != 1L || is.na(use_ranks)) {
        stop("run_camerapr(): use_ranks must be TRUE or FALSE.", call. = FALSE)
    }
    if (any(!is.finite(ranks))) {
        stop("run_camerapr(): ranks must be finite; drop non-finite values before ",
             "filtering the sets, so every method sees the same genes.", call. = FALSE)
    }
    empty <- data.frame(pathway = character(0), NGenes = integer(0),
                        Direction = character(0), PValue = numeric(0), FDR = numeric(0),
                        inter_gene_cor = numeric(0), use_ranks = logical(0),
                        stringsAsFactors = FALSE)
    if (length(sets) == 0 || length(ranks) < 3L) return(empty)

    index <- lapply(sets, function(s) unique(match(s, names(ranks))))
    # cameraPR does not reject an NA index; it returns an NA p-value for the
    # set, which would pass through to the table unnoticed.
    if (any(vapply(index, anyNA, logical(1)))) {
        stop("run_camerapr(): every set member must be in names(ranks); filter the ",
             "sets with .filter_sets_to_ranks() first.", call. = FALSE)
    }
    # cameraPR divides by the number of genes outside the set, so a set of
    # every ranked gene gives a non-finite statistic written as a normal row.
    if (any(lengths(index) >= length(ranks))) {
        stop("run_camerapr(): a set holds every ranked gene, so there is nothing ",
             "outside it to compare; filter the sets with .filter_sets_to_ranks() first.",
             call. = FALSE)
    }
    tab <- limma::cameraPR(ranks, index, use.ranks = use_ranks,
                           inter.gene.cor = inter_gene_cor, sort = FALSE)
    out <- data.frame(
        pathway        = names(sets),
        NGenes         = as.integer(tab$NGenes),
        Direction      = tab$Direction,
        PValue         = tab$PValue,
        FDR            = stats::p.adjust(tab$PValue, method = "BH"),
        inter_gene_cor = inter_gene_cor,
        use_ranks      = use_ranks,
        stringsAsFactors = FALSE
    )
    out <- out[order(out$PValue), , drop = FALSE]
    rownames(out) <- NULL
    out
}

#' Run fgsea on one ranked vector with the pipeline's shared settings
#'
#' The single fgsea call used by the online path (run_pathway_analysis()) and
#' the offline RNA path (run_gsea_all() with engine "fgsea"), so both use the
#' same multilevel settings, seed handling and output shape. Every gene set
#' within the size limits is returned; no p-value cutoff is applied here, so
#' filtering for display stays with the caller. padj is fgsea's
#' Benjamini-Hochberg adjustment.
#'
#' @param ranks Named numeric vector of gene scores (names are gene IDs).
#' @param gene_sets Named list of character vectors (one per gene set).
#' @param min_size Minimum gene set size after matching to `ranks`.
#' @param max_size Maximum gene set size after matching to `ranks`.
#' @param seed Integer seed; fgseaMultilevel is stochastic, so without it terms
#'   near the cutoff change between otherwise identical runs.
#' @param n_perm_simple Number of permutations for the initial simple step.
#' @param bpparam Optional BiocParallel backend passed to fgsea; NULL keeps
#'   fgsea's default.
#' @param leading_edge_sep Separator used to collapse each leading edge into
#'   one string. The default is the comma the gene-based callers expect; a
#'   caller whose ids are listed with another separator passes it here rather
#'   than splitting the collapsed string again.
#' @return data.frame with fgsea's columns (pathway, pval, padj, log2err, ES,
#'   NES, size, leadingEdge), leadingEdge collapsed to a
#'   `leading_edge_sep`-separated string; zero rows when no set passes the
#'   size limits.
run_fgsea_core <- function(ranks, gene_sets, min_size = 10, max_size = 500,
                           seed = 1L, n_perm_simple = 10000L, bpparam = NULL,
                           leading_edge_sep = ",") {
    args <- list(pathways = gene_sets, stats = ranks, minSize = min_size,
                 maxSize = max_size, nPermSimple = n_perm_simple)
    if (!is.null(bpparam)) args$BPPARAM <- bpparam
    res <- withr::with_seed(seed, do.call(fgsea::fgsea, args))
    df <- as.data.frame(res)
    if (nrow(df) > 0) {
        df$leadingEdge <- vapply(df$leadingEdge, paste, character(1),
                                 collapse = leading_edge_sep)
    }
    df
}

#' Convert a TERM2GENE / TERM2NAME pair into an fgsea gene-set list
#'
#' Sets are listed in order of first appearance in `term2gene` rather than
#' sorted, because sorting depends on the locale and fgsea's random draws
#' follow the order of the sets. Term names are attached as the
#' `descriptions` attribute, the convention load_gene_sets() uses and
#' add_pathway_names() reads.
#'
#' @param term2gene Data.frame whose first two columns are term ID and gene ID.
#' @param term2name Optional data.frame whose first two columns are term ID and
#'   term name.
#' @return Named list of unique gene-ID vectors, with a named character
#'   `descriptions` attribute when `term2name` is given.
term2gene_to_gene_sets <- function(term2gene, term2name = NULL) {
    terms <- as.character(term2gene[[1]])
    genes <- as.character(term2gene[[2]])
    keep  <- !is.na(terms) & !is.na(genes) & nzchar(terms) & nzchar(genes)
    terms <- terms[keep]
    genes <- genes[keep]
    sets  <- lapply(split(genes, factor(terms, levels = unique(terms))), unique)

    if (!is.null(term2name) && nrow(term2name) > 0) {
        nm <- stats::setNames(as.character(term2name[[2]]), as.character(term2name[[1]]))
        nm <- nm[!duplicated(names(nm))]
        attr(sets, "descriptions") <- nm[intersect(names(sets), names(nm))]
    }
    sets
}


#' Run pathway analysis on DE results
#'
#' @param de_tables Named list of DE result data frames (from run_deseq2_de()$tables).
#'   Each table has columns: FeatureID, log2FoldChange, pvalue, padj, stat, etc.
#' @param gene_sets Named list of gene set collections from load_gene_sets()
#' @param annotation Gene annotation data frame (gene_id, symbol, entrez_id)
#' @param method One or more of "fgsea", "ora", "camerapr"; "both" means
#'   fgsea and ORA.
#' @param min_size Minimum gene set size (fGSEA, ORA and cameraPR)
#' @param max_size Maximum gene set size (fGSEA, ORA and cameraPR)
#' @param seed Integer seed for fgsea's stochastic multilevel step.
#' @param p_cutoff Adjusted-p cutoff defining a significant feature for ORA.
#' @param lfc_cutoff Absolute log2 fold-change cutoff for ORA.
#' @param camerapr_inter_gene_cor Inter-gene correlation for cameraPR.
#' @param camerapr_use_ranks Logical; rank-based cameraPR.
#' @return Named list (by contrast) of named lists (by db+method) of result data frames
#' @export
run_pathway_analysis <- function(de_tables,
                                  gene_sets,
                                  annotation = NULL,
                                  method = "fgsea",
                                  min_size = 10,
                                  max_size = 500,
                                  seed = 1L,
                                  p_cutoff = 0.05,
                                  lfc_cutoff = log2(1.5),
                                  camerapr_inter_gene_cor = 0.01,
                                  camerapr_use_ranks = FALSE) {

    if (length(gene_sets) == 0) {
        message("No gene sets available. Skipping pathway analysis.")
        return(list())
    }

    pathway_results <- list()

    for (contrast_name in names(de_tables)) {
        res <- de_tables[[contrast_name]]
        if (is.null(res) || nrow(res) == 0) next

        message("Running pathway analysis for: ", contrast_name)
        contrast_results <- list()

        for (db_name in names(gene_sets)) {
            gs <- gene_sets[[db_name]]
            if (length(gs) == 0) next

            message("  Database: ", db_name, " (", length(gs), " gene sets)")

            tryCatch({
                # ---- fGSEA ----
                if (any(method %in% c("fgsea", "both"))) {

                    # Prefer the Wald statistic, fall back to sign(lfc)*-log10(p);
                    # see .build_fgsea_ranks() for why the choice is made on
                    # values rather than on the column being present.
                    ranks <- .build_fgsea_ranks(res)

                    fgsea_df <- run_fgsea_core(
                        ranks     = ranks,
                        gene_sets = gs,
                        min_size  = min_size,
                        max_size  = max_size,
                        seed      = seed
                    )

                    if (nrow(fgsea_df) == 0) {
                        message("    fgsea: no gene set overlap — skipping ", db_name)
                    } else {
                        fgsea_df$contrast <- contrast_name
                        fgsea_df$database <- db_name
                        fgsea_df$method <- "fgsea"

                        # Add pathway names (GO term names, etc.)
                        fgsea_df <- add_pathway_names(fgsea_df, db_name, gs)

                        contrast_results[[paste0(db_name, "_fgsea")]] <- fgsea_df

                        n_sig <- sum(fgsea_df$padj < 0.05, na.rm = TRUE)
                        message("    fgsea: ", n_sig, " significant pathways (padj < 0.05)")
                    }
                }

                # ---- cameraPR ----
                # Same ranking and the same filtered sets as fgsea, so the two
                # tables cover identical sets with identical members (except a
                # set of every ranked gene, which cameraPR cannot test).
                if ("camerapr" %in% method) {
                    ranks <- .build_fgsea_ranks(res)
                    sets <- .filter_sets_to_ranks(gs, ranks, min_size, max_size)
                    cam_df <- run_camerapr(ranks, sets,
                                           inter_gene_cor = camerapr_inter_gene_cor,
                                           use_ranks = camerapr_use_ranks)
                    if (nrow(cam_df) == 0) {
                        message("    cameraPR: no gene set overlap — skipping ", db_name)
                    } else {
                        cam_df$contrast <- contrast_name
                        cam_df$database <- db_name
                        cam_df$method <- "camerapr"
                        cam_df <- add_pathway_names(cam_df, db_name, gs)
                        contrast_results[[paste0(db_name, "_camerapr")]] <- cam_df
                        message("    cameraPR: ", sum(cam_df$FDR < 0.05, na.rm = TRUE),
                                " pathways at FDR < 0.05")
                    }
                }

                # ---- ORA ----
                if (any(method %in% c("ora", "both"))) {

                    # Identify significant up/down genes. Cutoffs come from the
                    # caller's de: block rather than being hard-coded, so ORA
                    # and the DE tables agree on what "significant" means.
                    de_cfg_padj <- p_cutoff
                    de_cfg_lfc  <- lfc_cutoff
                    sig_up   <- res$FeatureID[!is.na(res$padj) &
                                              res$padj < de_cfg_padj &
                                              res$log2FoldChange > de_cfg_lfc]
                    sig_down <- res$FeatureID[!is.na(res$padj) &
                                              res$padj < de_cfg_padj &
                                              res$log2FoldChange < -de_cfg_lfc]
                    background <- res$FeatureID

                    if (length(sig_up) >= 5) {
                        ora_up <- run_ora(sig_up, gs, background, min_size, max_size)
                        if (nrow(ora_up) > 0) {
                            ora_up$contrast <- contrast_name
                            ora_up$database <- db_name
                            ora_up$method <- "ora"
                            ora_up$direction <- "up"
                            ora_up <- add_pathway_names(ora_up, db_name, gs)
                            contrast_results[[paste0(db_name, "_ora_up")]] <- ora_up
                        }
                    }

                    if (length(sig_down) >= 5) {
                        ora_down <- run_ora(sig_down, gs, background, min_size, max_size)
                        if (nrow(ora_down) > 0) {
                            ora_down$contrast <- contrast_name
                            ora_down$database <- db_name
                            ora_down$method <- "ora"
                            ora_down$direction <- "down"
                            ora_down <- add_pathway_names(ora_down, db_name, gs)
                            contrast_results[[paste0(db_name, "_ora_down")]] <- ora_down
                        }
                    }
                }
            }, error = function(e) {
                warning("Pathway analysis failed for ", db_name, ": ", e$message)
            })
        }

        pathway_results[[contrast_name]] <- contrast_results
    }

    pathway_results
}

#' Remove the pathway files an earlier run left in an Enrichment directory
#'
#' save_pathway_results() and generate_pathway_plots() write only the
#' collections that have results and never delete anything. A collection that
#' fails this run (a KEGG download error, say) or comes back empty would keep
#' the previous run's CSV and dotplot, and the report, which lists the
#' directory, would present them as this run's results. Call this before
#' writing, so the directory holds only what the current run produced.
#'
#' Only the files those two writers (and the RNA module's pathway-volcano
#' tables) produce are removed; subdirectories such as the offline route's
#' \code{ORA/} and \code{GSEA/} trees are left alone. \code{gene_annotation.csv}
#' is left too: it is not a pathway output. For RNA it belongs to
#' \code{write_rna_gene_annotation()}, which removes a stale copy itself.
#'
#' @param enrich_dir The Enrichment directory, e.g. \code{<out_dir>/Enrichment}.
#' @return The removed paths, invisibly (empty when there was nothing to remove).
#' @examples
#' d <- file.path(tempdir(), "Enrichment")
#' dir.create(d, showWarnings = FALSE)
#' file.create(file.path(d, "pathway_A_vs_B_KEGG_fgsea.csv"))
#' clear_pathway_outputs(d)
#' @export
clear_pathway_outputs <- function(enrich_dir) {
    if (!dir.exists(enrich_dir)) return(invisible(character()))
    old <- c(
        list.files(enrich_dir, pattern = "^pathway_.*\\.csv$", full.names = TRUE),
        list.files(file.path(enrich_dir, "plots"), pattern = "^pathway_.*\\.png$",
                   full.names = TRUE)
    )
    old <- old[file.exists(old)]
    if (length(old) > 0) {
        unlink(old)
        message("Removed ", length(old), " pathway file(s) left by an earlier run in ", enrich_dir)
    }
    invisible(old)
}

#' Save pathway results to CSV files
#'
#' @param pathway_results Output of run_pathway_analysis()
#' @param output_dir Directory to write CSV files
#' @return Character vector of output file paths
#' @export
save_pathway_results <- function(pathway_results, output_dir) {

    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    output_files <- c()

    for (contrast_name in names(pathway_results)) {
        contrast_res <- pathway_results[[contrast_name]]

        for (analysis_name in names(contrast_res)) {
            res_df <- contrast_res[[analysis_name]]
            if (is.null(res_df) || nrow(res_df) == 0) next

            clean_contrast <- gsub("[^a-zA-Z0-9_-]", "_", contrast_name)
            clean_analysis <- gsub("[^a-zA-Z0-9_-]", "_", analysis_name)

            output_file <- file.path(output_dir,
                                     paste0("pathway_", clean_contrast, "_", clean_analysis, ".csv"))
            write.csv(res_df, output_file, row.names = FALSE)
            output_files <- c(output_files, output_file)
        }
    }

    message("Saved ", length(output_files), " pathway result file(s) to ", output_dir)
    output_files
}

# ==============================================================================
# SEMANTIC CLUSTERING OF ENRICHMENT TERMS (rrvgo)
# ==============================================================================

#' Cluster enrichment terms to reduce redundancy
#'
#' For GO terms, uses rrvgo (semantic similarity via GOSemSim).
#' For KEGG/custom terms, uses Jaccard similarity on gene overlap.
#'
#' Which of the two applies is decided by the pathway identifiers, not by
#' \code{database}: collections are named after their GMT file, so the name is
#' not evidence of what the identifiers are.
#'
#' @param enrichment_df Data frame with enrichment results (must have 'pathway' and 'padj' columns)
#' @param database Character: "GO", "KEGG", or "custom". Retained for the
#'   existing call sites; no longer used to choose the clustering method.
#' @param gene_sets Named list of gene sets (needed for Jaccard clustering of non-GO terms)
#' @param organism Character: organism name for OrgDb lookup (needed for GO clustering)
#' @param threshold Numeric: similarity threshold for merging (0-1, default 0.7). Lower = more aggressive merging.
#' @param ont Character: GO ontology for rrvgo ("BP", "MF", "CC"). Default "BP".
#' @return Data frame with added columns: cluster, parentTerm, parentPadj
#' @export
cluster_enrichment_terms <- function(enrichment_df,
                                      database,
                                      gene_sets = NULL,
                                      organism = "Homo sapiens",
                                      threshold = 0.7,
                                      ont = "BP") {

    if (is.null(enrichment_df) || nrow(enrichment_df) == 0) return(enrichment_df)
    if (!"pathway" %in% colnames(enrichment_df)) return(enrichment_df)

    # Only cluster significant terms
    sig <- enrichment_df[!is.na(enrichment_df$padj) & enrichment_df$padj < 0.05, ]
    if (nrow(sig) < 2) return(NULL)

    # Decided by the identifiers, not by the collection's name. Collections are
    # now named after the GMT file, so a custom set called GOLD_domains would
    # otherwise be sent to rrvgo semantic clustering with identifiers that are
    # not GO terms at all. GO ids are what makes semantic similarity meaningful.
    is_go <- all(grepl("^GO:[0-9]+", sig$pathway))

    if (is_go) {
        clustered <- .cluster_go_terms(sig, organism, threshold, ont)
    } else {
        clustered <- .cluster_by_jaccard(sig, gene_sets, threshold)
    }

    clustered
}

#' Cluster GO terms using rrvgo semantic similarity
#' @keywords internal
.cluster_go_terms <- function(sig_df, organism, threshold, ont) {
    if (!requireNamespace("rrvgo", quietly = TRUE)) {
        message("rrvgo package not installed. Install with: BiocManager::install('rrvgo')")
        message("Falling back to Jaccard-based clustering.")
        return(NULL)
    }

    org_info <- get_organism_info(organism)
    if (is.na(org_info$orgdb)) {
        message("No OrgDb available for '", organism, "'. Cannot compute GO semantic similarity.")
        return(NULL)
    }

    if (!requireNamespace(org_info$orgdb, quietly = TRUE)) {
        message("OrgDb package '", org_info$orgdb, "' not installed.")
        return(NULL)
    }

    go_ids <- sig_df$pathway
    # Ensure all are valid GO IDs
    valid_go <- grepl("^GO:[0-9]+", go_ids)
    if (sum(valid_go) < 2) {
        message("Fewer than 2 valid GO IDs found. Skipping GO clustering.")
        return(NULL)
    }

    sig_df <- sig_df[valid_go, ]
    go_ids <- sig_df$pathway
    scores <- setNames(-log10(sig_df$padj + 1e-300), go_ids)

    sim_matrix <- tryCatch({
        rrvgo::calculateSimMatrix(
            go_ids,
            orgdb = org_info$orgdb,
            ont = ont,
            method = "Rel"
        )
    }, error = function(e) {
        message("rrvgo similarity matrix computation failed: ", e$message)
        NULL
    })

    if (is.null(sim_matrix) || nrow(sim_matrix) < 2) return(NULL)

    # Only keep GO IDs that appear in the similarity matrix
    common_ids <- intersect(go_ids, rownames(sim_matrix))
    if (length(common_ids) < 2) return(NULL)
    scores <- scores[common_ids]

    reduced <- tryCatch({
        rrvgo::reduceSimMatrix(sim_matrix, scores, threshold = threshold,
                               orgdb = org_info$orgdb)
    }, error = function(e) {
        message("rrvgo reduceSimMatrix failed: ", e$message)
        NULL
    })

    if (is.null(reduced) || nrow(reduced) == 0) return(NULL)

    # Build clustered result: merge reduced info back into enrichment data
    # reduced has columns: go, cluster, parent, parentSimScore, parentTerm, score
    sig_df <- sig_df[sig_df$pathway %in% reduced$go, ]
    sig_df$cluster <- reduced$cluster[match(sig_df$pathway, reduced$go)]
    sig_df$parentTerm <- reduced$parentTerm[match(sig_df$pathway, reduced$go)]
    sig_df$parent <- reduced$parent[match(sig_df$pathway, reduced$go)]

    # Build cluster summary: one row per cluster (representative = parent term)
    cluster_summary <- .build_cluster_summary(sig_df)

    cluster_summary
}

#' Cluster non-GO terms by Jaccard similarity on gene overlap
#' @keywords internal
.cluster_by_jaccard <- function(sig_df, gene_sets, threshold) {
    if (is.null(gene_sets) || length(gene_sets) == 0) {
        message("No gene sets provided for Jaccard clustering.")
        return(NULL)
    }

    pathways <- sig_df$pathway
    # Only use pathways that exist in gene_sets
    pathways <- pathways[pathways %in% names(gene_sets)]
    if (length(pathways) < 2) return(NULL)

    sig_df <- sig_df[sig_df$pathway %in% pathways, ]

    # Compute pairwise Jaccard similarity
    n <- length(pathways)
    sim_mat <- matrix(0, nrow = n, ncol = n, dimnames = list(pathways, pathways))

    for (i in seq_len(n)) {
        for (j in i:n) {
            a <- gene_sets[[pathways[i]]]
            b <- gene_sets[[pathways[j]]]
            inter <- length(intersect(a, b))
            union_size <- length(union(a, b))
            sim <- if (union_size > 0) inter / union_size else 0
            sim_mat[i, j] <- sim
            sim_mat[j, i] <- sim
        }
    }

    # Hierarchical clustering with complete linkage
    dist_mat <- as.dist(1 - sim_mat)
    hc <- hclust(dist_mat, method = "complete")
    clusters <- cutree(hc, h = 1 - threshold)

    sig_df$cluster <- clusters[sig_df$pathway]

    # Within each cluster, pick the term with the lowest padj as the representative
    sig_df$parentTerm <- NA_character_
    sig_df$parent <- NA_character_
    for (cl in unique(sig_df$cluster)) {
        cl_rows <- which(sig_df$cluster == cl)
        best <- cl_rows[which.min(sig_df$padj[cl_rows])]
        label <- if ("pathway_name" %in% colnames(sig_df) && nzchar(sig_df$pathway_name[best] %||% "")) {
            sig_df$pathway_name[best]
        } else {
            sig_df$pathway[best]
        }
        sig_df$parentTerm[cl_rows] <- label
        sig_df$parent[cl_rows] <- sig_df$pathway[best]
    }

    .build_cluster_summary(sig_df)
}

#' Build cluster summary table from clustered enrichment data
#' @keywords internal
.build_cluster_summary <- function(clustered_df) {
    clusters <- split(clustered_df, clustered_df$cluster)

    summaries <- lapply(clusters, function(cl_df) {
        # Representative is the parent term (lowest padj in cluster)
        rep_idx <- which.min(cl_df$padj)

        rep_name <- if ("pathway_name" %in% colnames(cl_df) && nzchar(cl_df$pathway_name[rep_idx] %||% "")) {
            cl_df$pathway_name[rep_idx]
        } else {
            cl_df$parentTerm[rep_idx]
        }

        # Collect member term names
        member_names <- if ("pathway_name" %in% colnames(cl_df)) {
            cl_df$pathway_name[cl_df$pathway_name != rep_name]
        } else {
            cl_df$pathway[cl_df$pathway != cl_df$pathway[rep_idx]]
        }

        # Carry over method-specific columns from the representative row
        rep_row <- cl_df[rep_idx, , drop = FALSE]

        data.frame(
            cluster_id = cl_df$cluster[1],
            representative_term = rep_name,
            representative_id = cl_df$pathway[rep_idx],
            n_members = nrow(cl_df),
            member_terms = paste(head(member_names, 10), collapse = "; "),
            padj = rep_row$padj,
            NES = if ("NES" %in% colnames(rep_row)) rep_row$NES else NA_real_,
            size = if ("size" %in% colnames(rep_row)) rep_row$size else NA_integer_,
            pvalue = if ("pvalue" %in% colnames(rep_row)) rep_row$pvalue else
                if ("pval" %in% colnames(rep_row)) rep_row$pval else NA_real_,
            stringsAsFactors = FALSE
        )
    })

    result <- do.call(rbind, summaries)
    rownames(result) <- NULL
    result <- result[order(result$padj), ]
    result
}

#' Dotplot of the top pathways for one contrast and one analysis
#'
#' cameraPR results (\code{PValue}, \code{Direction}) are drawn against
#' -log10(p-value) and coloured by direction, since cameraPR has no enrichment
#' score. GSEA results (with an NES column) are drawn against NES, with red
#' dashed lines at \code{nes_lines}; ORA results against -log10(p-value).
#'
#' @param top_pathways Data frame of the pathways to show, with \code{pathway_label}.
#' @param contrast_name Contrast, used in the title.
#' @param analysis_name Collection and method, used as the subtitle.
#' @param nes_lines NES values to mark; NULL draws none.
#' @return A ggplot object.
pathway_dotplot <- function(top_pathways, contrast_name, analysis_name, nes_lines = c(-2, 2)) {
    if (all(c("PValue", "Direction") %in% colnames(top_pathways))) {
        # cameraPR has no enrichment score: plot significance, with the
        # direction of the set's mean statistic as colour.
        p <- ggplot2::ggplot(top_pathways,
                             ggplot2::aes(x = -log10(PValue),
                                          y = reorder(pathway_label, -log10(PValue)))) +
            ggplot2::geom_point(ggplot2::aes(size = NGenes, color = Direction)) +
            ggplot2::scale_color_manual(values = c(Up = "#b2182b", Down = "#2166ac"),
                                        name = "Direction") +
            ggplot2::labs(
                title = paste("Top Pathways:", contrast_name),
                subtitle = analysis_name,
                x = "-log10(p-value)",
                y = "",
                size = "Gene Set Size"
            ) +
            ggplot2::theme_minimal() +
            ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))
    } else if ("NES" %in% colnames(top_pathways)) {
        p <- ggplot2::ggplot(top_pathways,
                             ggplot2::aes(x = NES, y = reorder(pathway_label, NES))) +
            (if (length(nes_lines) > 0)
                ggplot2::geom_vline(xintercept = nes_lines, linetype = "dashed",
                                    colour = "red", linewidth = 0.4)) +
            ggplot2::geom_point(ggplot2::aes(size = size, color = -log10(padj))) +
            ggplot2::scale_color_gradient(low = "blue", high = "red", name = "-log10(padj)") +
            ggplot2::labs(
                title = paste("Top Pathways:", contrast_name),
                subtitle = analysis_name,
                x = "Normalized Enrichment Score",
                y = "",
                size = "Gene Set Size"
            ) +
            ggplot2::theme_minimal() +
            ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))
    } else {
        p <- ggplot2::ggplot(top_pathways,
                             ggplot2::aes(x = -log10(pvalue),
                                          y = reorder(pathway_label, -log10(pvalue)))) +
            ggplot2::geom_point(ggplot2::aes(size = overlap, color = -log10(padj))) +
            ggplot2::scale_color_gradient(low = "blue", high = "red", name = "-log10(padj)") +
            ggplot2::labs(
                title = paste("Top Pathways:", contrast_name),
                subtitle = analysis_name,
                x = "-log10(p-value)",
                y = "",
                size = "Overlap"
            ) +
            ggplot2::theme_minimal() +
            ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))
    }
    p
}

#' Generate pathway visualization dotplots
#'
#' @param pathway_results Output of run_pathway_analysis()
#' @param output_dir Directory for PNG files
#' @param nes_lines NES values marked with red dashed vertical lines on GSEA
#'   (NES) dotplots, to set off the more pronounced enrichments. NULL draws none.
#' @return Named list of plot file paths
#' @export
generate_pathway_plots <- function(pathway_results, output_dir, nes_lines = c(-2, 2)) {

    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    plot_files <- list()

    for (contrast_name in names(pathway_results)) {
        contrast_res <- pathway_results[[contrast_name]]
        clean_contrast <- gsub("[^a-zA-Z0-9_-]", "_", contrast_name)

        for (analysis_name in names(contrast_res)) {
            res_df <- contrast_res[[analysis_name]]
            if (is.null(res_df) || nrow(res_df) == 0) next

            clean_analysis <- gsub("[^a-zA-Z0-9_-]", "_", analysis_name)

            if (all(c("PValue", "Direction") %in% colnames(res_df))) {
                top_pathways <- head(res_df[order(res_df$PValue), ], 20)
            } else if ("padj" %in% colnames(res_df)) {
                top_pathways <- head(res_df[order(res_df$padj), ], 20)
            } else if ("pvalue" %in% colnames(res_df)) {
                top_pathways <- head(res_df[order(res_df$pvalue), ], 20)
            } else {
                next
            }

            if (nrow(top_pathways) < 3) next

            # Use pathway_name if available, otherwise fall back to pathway ID
            label_col <- if ("pathway_name" %in% colnames(top_pathways)) "pathway_name" else "pathway"
            # Truncate long names for display (max 60 characters)
            top_pathways$pathway_label <- substr(top_pathways[[label_col]], 1, 60)

            p <- pathway_dotplot(top_pathways, contrast_name, analysis_name, nes_lines)

            plot_file <- file.path(output_dir,
                                   paste0("pathway_", clean_contrast, "_", clean_analysis, ".png"))
            ggplot2::ggsave(plot_file, p, width = 10, height = 8)
            plot_files[[paste0(clean_contrast, "_", clean_analysis)]] <- plot_file
        }
    }

    message("Generated ", length(plot_files), " pathway plots in ", output_dir)
    plot_files
}

#' Generate dotplots from clustered enrichment CSVs
#'
#' Reads clustered result CSVs and produces one dotplot per file showing
#' cluster representatives instead of redundant terms.
#'
#' @param clustered_dir Directory containing clustered CSV files
#' @param output_dir Directory for PNG output
#' @return Named list of plot file paths
#' @export
generate_clustered_dotplots <- function(clustered_dir, output_dir) {

    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    plot_files <- list()

    csv_files <- list.files(clustered_dir, pattern = "\\.csv$", full.names = TRUE)
    if (length(csv_files) == 0) return(plot_files)

    for (cf in csv_files) {
        cl_df <- read.csv(cf, stringsAsFactors = FALSE)
        if (is.null(cl_df) || nrow(cl_df) < 2) next

        label_raw <- gsub("^clustered_|\\.csv$", "", basename(cf))
        top <- head(cl_df[order(cl_df$padj), ], 25)

        # Build display label: "term (n members)" for clusters with >1 member
        top$display_label <- ifelse(
            top$n_members > 1,
            paste0(substr(top$representative_term, 1, 50), " (", top$n_members, ")"),
            substr(top$representative_term, 1, 55)
        )

        has_nes <- "NES" %in% colnames(top) && !all(is.na(top$NES))

        if (has_nes) {
            p <- ggplot2::ggplot(top,
                    ggplot2::aes(x = NES, y = reorder(display_label, NES))) +
                ggplot2::geom_point(ggplot2::aes(
                    size = n_members,
                    color = -log10(padj))) +
                ggplot2::scale_color_gradient(low = "blue", high = "red",
                                              name = "-log10(padj)") +
                ggplot2::labs(
                    title = paste("Clustered Pathways:", gsub("_", " ", label_raw)),
                    x = "NES (representative term)",
                    y = "",
                    size = "# Merged\nTerms"
                ) +
                ggplot2::theme_minimal() +
                ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))
        } else {
            pval_col <- if ("pvalue" %in% colnames(top)) top$pvalue else top$padj
            top$.neg_log10_p <- -log10(pval_col + 1e-300)

            p <- ggplot2::ggplot(top,
                    ggplot2::aes(x = .neg_log10_p,
                                 y = reorder(display_label, .neg_log10_p))) +
                ggplot2::geom_point(ggplot2::aes(
                    size = n_members,
                    color = -log10(padj))) +
                ggplot2::scale_color_gradient(low = "blue", high = "red",
                                              name = "-log10(padj)") +
                ggplot2::labs(
                    title = paste("Clustered Pathways:", gsub("_", " ", label_raw)),
                    x = "-log10(p-value)",
                    y = "",
                    size = "# Merged\nTerms"
                ) +
                ggplot2::theme_minimal() +
                ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))
        }

        plot_file <- file.path(output_dir, paste0(label_raw, ".png"))
        ggplot2::ggsave(plot_file, p, width = 10, height = 8)
        plot_files[[label_raw]] <- plot_file
    }

    message("Generated ", length(plot_files), " clustered dotplots in ", output_dir)
    plot_files
}


# ==============================================================================
# PHASE 1 — LOCAL OFFLINE ENRICHMENT (enrichment migration v2)
# Local table-driven KEGG/GO loading, ranked gene lists, GSEA, cluster-based ORA.
# Re-applied from reference branch claude/enrichment-migration-plan-cuduc.
# No online resources. GO simplify is optional/gated (see run_cluster_ora).
# ==============================================================================

#' Read a two-column term table, tolerant of a missing header row
#'
#' The offline TERM2GENE/TERM2NAME tables are documented as header-carrying, and
#' read.delim(header = TRUE) is correct for those. A genuinely headerless file with
#' >= 2 rows would otherwise silently lose its first mapping (row 1 consumed as
#' column names, and a >0-row result never triggers a fallback). read.delim mangles
#' an ID-shaped header cell (e.g. "GO:0008150" -> "GO.0008150", "00010" -> "X00010")
#' while a real text header ("term", "GO_ID") stays a word, so an ID-shaped first
#' column name signals a headerless file: re-read with header = FALSE to keep all rows.
#'
#' @param path Path to a tab-separated table.
#' @return A data.frame with every data row preserved.
.read_term_table <- function(path) {
    # colClasses = "character": keep bare-numeric identifiers (e.g. KEGG "00010",
    # numeric-looking gene IDs) as text so read.delim does not strip leading zeros
    # (00010 -> 10) and break the join with canonical IDs downstream.
    x <- read.delim(path, sep = "\t", header = TRUE, colClasses = "character",
                    stringsAsFactors = FALSE, row.names = NULL)
    first_name <- if (ncol(x) >= 1) colnames(x)[1] else ""
    looks_like_id <- grepl("^(GO\\.[0-9]|X[0-9]{4,}|[A-Za-z]{2,4}[0-9]{4,})", first_name)
    # Re-read headerless ONLY when the first column name is ID-shaped (a data row
    # was eaten as a header). Do NOT trigger on nrow == 0: a valid header-only file
    # (no mappings) must stay empty, not be rebuilt into a fabricated term/gene row
    # from its own header.
    if (isTRUE(looks_like_id)) {
        x <- read.delim(path, sep = "\t", header = FALSE, colClasses = "character",
                        stringsAsFactors = FALSE, row.names = NULL)
    }
    x
}

#' Load the local TERM2GENE / TERM2NAME tables of an annotation directory
#'
#' Each database is a fixed pair of tab-separated files with a header row:
#' \code{KEGG_pathway2gene.tab} + \code{KEGG_pathway2name.tab}, and
#' \code{GO2gene_<BP|MF|CC>.tab} + \code{GO2name_<BP|MF|CC>.tab}. Only the first
#' two columns are read (term and gene, term and name). The tables are used as
#' they are: GO tables are expected to be propagated to ancestor terms already,
#' and gene ids must be the ids the analysis tests on.
#'
#' One database failing does not stop the others. A database whose files are
#' missing, cannot be read, have fewer than two columns, or hold no usable row
#' in either table is skipped with a warning that names the file. What happened
#' to every requested database is returned in the \code{coverage} attribute, so
#' a caller can tell a resource that is missing or invalid from a valid one
#' that shares no id with the data.
#'
#' Repeated term-gene rows are reported and left in place: removing them here
#' would change what the enrichment functions receive.
#'
#' @param annotation_dir Directory holding the tables.
#' @param databases Databases to load: any of "KEGG", "GO_BP", "GO_MF", "GO_CC".
#' @param feature_ids Optional feature ids of the analysis. When given, the
#'   number of them found in each TERM2GENE table is counted and reported.
#' @return Named list, one element per loaded database, each a list of
#'   \code{TERM2GENE} (columns term, gene) and \code{TERM2NAME} (term, name).
#'   Its \code{coverage} attribute is a data frame with one row per requested
#'   database: \code{database}, \code{status} ("loaded", "unknown_database",
#'   "missing_file", "unreadable" or "invalid"), \code{n_pairs}, \code{n_terms},
#'   \code{n_duplicate_pairs}, \code{n_features} and \code{n_overlap} (NA where
#'   not applicable).
load_local_pathway_tables <- function(annotation_dir,
                                      databases = c("KEGG", "GO_BP", "GO_MF", "GO_CC"),
                                      feature_ids = NULL) {

    if (!dir.exists(annotation_dir)) {
        stop("Annotation directory not found: ", annotation_dir)
    }

    # Map database names to file pairs
    file_map <- list(
        KEGG  = list(gene = "KEGG_pathway2gene.tab", name = "KEGG_pathway2name.tab"),
        GO_BP = list(gene = "GO2gene_BP.tab",        name = "GO2name_BP.tab"),
        GO_MF = list(gene = "GO2gene_MF.tab",        name = "GO2name_MF.tab"),
        GO_CC = list(gene = "GO2gene_CC.tab",        name = "GO2name_CC.tab")
    )

    result <- list()
    coverage <- list()
    has_features <- !is.null(feature_ids) && length(feature_ids) > 0
    record <- function(db, status, n_pairs = NA_integer_, n_terms = NA_integer_,
                       n_duplicate_pairs = NA_integer_, n_overlap = NA_integer_) {
        data.frame(database = db, status = status, n_pairs = n_pairs,
                   n_terms = n_terms, n_duplicate_pairs = n_duplicate_pairs,
                   n_features = if (has_features) length(feature_ids) else NA_integer_,
                   n_overlap = n_overlap, stringsAsFactors = FALSE)
    }
    # A file read.delim cannot parse is one database's problem, not the run's.
    read_or_null <- function(path, db) {
        tryCatch(.read_term_table(path), error = function(e) {
            warning(db, ": could not read ", path, " (", conditionMessage(e),
                    ") — skipping", call. = FALSE)
            NULL
        })
    }

    for (db in databases) {
        if (!db %in% names(file_map)) {
            warning("Unknown database '", db, "' — skipping. ",
                    "Valid: ", paste(names(file_map), collapse = ", "))
            coverage[[db]] <- record(db, "unknown_database")
            next
        }

        fmap <- file_map[[db]]
        gene_file <- file.path(annotation_dir, fmap$gene)
        name_file <- file.path(annotation_dir, fmap$name)

        if (!file.exists(gene_file)) {
            warning("TERM2GENE file not found for ", db, ": ", gene_file, " — skipping")
            coverage[[db]] <- record(db, "missing_file")
            next
        }
        if (!file.exists(name_file)) {
            warning("TERM2NAME file not found for ", db, ": ", name_file, " — skipping")
            coverage[[db]] <- record(db, "missing_file")
            next
        }

        # Read two-column tab files. Header-carrying is the documented format;
        # .read_term_table() also tolerates a genuinely headerless file (which
        # would otherwise silently drop its first mapping row).
        term2gene <- read_or_null(gene_file, db)
        term2name <- if (!is.null(term2gene)) read_or_null(name_file, db)
        if (is.null(term2gene) || is.null(term2name)) {
            coverage[[db]] <- record(db, "unreadable")
            next
        }

        # Validate column count
        if (ncol(term2gene) < 2) {
            warning(db, " TERM2GENE file has fewer than 2 columns: ", gene_file, " — skipping")
            coverage[[db]] <- record(db, "invalid")
            next
        }
        if (ncol(term2name) < 2) {
            warning(db, " TERM2NAME file has fewer than 2 columns: ", name_file, " — skipping")
            coverage[[db]] <- record(db, "invalid")
            next
        }

        # Keep only first two columns, standardize names for clusterProfiler
        term2gene <- term2gene[, 1:2, drop = FALSE]
        term2name <- term2name[, 1:2, drop = FALSE]
        colnames(term2gene) <- c("term", "gene")
        colnames(term2name) <- c("term", "name")

        # Remove NAs and empty values
        term2gene <- term2gene[!is.na(term2gene$term) & !is.na(term2gene$gene) &
                               nzchar(term2gene$term) & nzchar(term2gene$gene), , drop = FALSE]
        term2name <- term2name[!is.na(term2name$term) & !is.na(term2name$name) &
                               nzchar(term2name$term) & nzchar(term2name$name), , drop = FALSE]

        if (nrow(term2gene) == 0) {
            warning(db, " TERM2GENE table is empty after cleaning: ", gene_file, " — skipping")
            coverage[[db]] <- record(db, "invalid")
            next
        }
        if (nrow(term2name) == 0) {
            warning(db, " TERM2NAME table is empty after cleaning: ", name_file, " — skipping")
            coverage[[db]] <- record(db, "invalid")
            next
        }

        n_dup <- sum(duplicated(term2gene))
        if (n_dup > 0) {
            message("  ", db, ": ", n_dup, " repeated term-gene row(s) in ",
                    gene_file, " (left in place)")
        }

        # Overlap check against pipeline feature IDs
        overlap <- NA_integer_
        if (has_features) {
            genes_in_db <- unique(term2gene$gene)
            overlap <- length(intersect(genes_in_db, feature_ids))
            pct <- round(100 * overlap / length(feature_ids), 1)
            message("  ", db, ": ", nrow(term2gene), " gene-term pairs, ",
                    length(unique(term2gene$term)), " terms, ",
                    overlap, "/", length(feature_ids), " features overlap (", pct, "%)")
            if (pct < 5) {
                warning(db, ": very low overlap (", pct, "%) between TERM2GENE genes and ",
                        "pipeline feature IDs. Check that gene ID types match.")
            }
        } else {
            message("  ", db, ": ", nrow(term2gene), " gene-term pairs, ",
                    length(unique(term2gene$term)), " terms")
        }

        coverage[[db]] <- record(db, "loaded", n_pairs = nrow(term2gene),
                                 n_terms = length(unique(term2gene$term)),
                                 n_duplicate_pairs = n_dup, n_overlap = overlap)
        result[[db]] <- list(TERM2GENE = term2gene, TERM2NAME = term2name)
    }

    if (length(result) == 0) {
        warning("No local pathway tables loaded from: ", annotation_dir)
    }

    attr(result, "coverage") <- if (length(coverage) > 0) {
        do.call(rbind, unname(coverage))
    } else {
        record("", "")[0, , drop = FALSE]
    }
    result
}

# ==============================================================================
# RANKED GENE LIST BUILDERS (Phase 1 — enrichment migration)
# ==============================================================================
# These functions build named numeric vectors suitable for clusterProfiler::GSEA().
# Each implements a specific ranking strategy from the legacy enrichment workflow.
# Input: per-contrast DE tables from the current pipeline (FeatureID, log2FoldChange, pvalue).

#' Build ranked gene list: -log10(pvalue), no direction
#'
#' Ranking value is always positive. Genes with the most significant p-values rank highest.
#'
#' @param de_table Data.frame with FeatureID and pvalue columns
#' @return Named numeric vector (gene IDs as names, ranking values as elements), sorted descending
rank_by_pval_wo_direction <- function(de_table) {
    df <- data.frame(
        gene = de_table$FeatureID,
        pval = de_table$pvalue,
        stringsAsFactors = FALSE
    )
    df <- df[!is.na(df$pval), , drop = FALSE]
    # Floor p at the smallest positive double so an underflowed p == 0 yields a
    # large FINITE score and stays at the TOP of the ranking. (The legacy
    # Inf -> 0 replacement pushed the strongest signal to the bottom — see PR #128.)
    df$rank_val <- -log10(pmax(df$pval, .Machine$double.xmin))
    df <- df[order(df$rank_val, decreasing = TRUE), , drop = FALSE]

    ranks <- df$rank_val
    names(ranks) <- df$gene
    ranks
}

#' Build ranked gene list: sign(FC) * -log10(pvalue)
#'
#' Signed ranking: positive values = upregulated and significant,
#' negative values = downregulated and significant.
#'
#' @param de_table Data.frame with FeatureID, log2FoldChange, and pvalue columns
#' @return Named numeric vector sorted descending
rank_by_pval_with_direction <- function(de_table) {
    df <- data.frame(
        gene = de_table$FeatureID,
        lfc  = de_table$log2FoldChange,
        pval = de_table$pvalue,
        stringsAsFactors = FALSE
    )
    df <- df[!is.na(df$lfc) & !is.na(df$pval), , drop = FALSE]
    # Floor p at the smallest positive double so an underflowed p == 0 yields a
    # large FINITE magnitude, kept at the significant end after signing rather
    # than collapsing to 0 as the legacy Inf -> 0 replacement did — see PR #128.
    df$neg_log_p <- -log10(pmax(df$pval, .Machine$double.xmin))
    # Apply direction: positive LFC -> positive rank, negative LFC -> negative rank
    # Legacy logic: if fc is NA, rank = 0; if fc > 0, rank = pval; else rank = -pval
    # Since we already filtered NA lfc, just apply sign
    df$rank_val <- ifelse(df$lfc > 0, df$neg_log_p, -df$neg_log_p)
    # Note: lfc == 0 → treated as downregulated (-neg_log_p), matching legacy behavior
    df <- df[order(df$rank_val, decreasing = TRUE), , drop = FALSE]

    ranks <- df$rank_val
    names(ranks) <- df$gene
    ranks
}

#' Build ranked gene list: log2 of signed fold change
#'
#' Legacy behavior: converts linear FC via ifelse(fc > 0, fc, -1/fc), then log2,
#' then signif(digits=4). The current pipeline provides log2FoldChange, so we
#' recover linear FC first: linearFC = 2^log2FoldChange.
#'
#' @param de_table Data.frame with FeatureID, log2FoldChange, and pvalue columns
#' @return Named numeric vector sorted descending
rank_by_fc <- function(de_table) {
    df <- data.frame(
        gene = de_table$FeatureID,
        lfc  = de_table$log2FoldChange,
        pval = de_table$pvalue,
        stringsAsFactors = FALSE
    )
    df <- df[!is.na(df$lfc) & !is.na(df$pval), , drop = FALSE]

    # Recover linear fold change from log2FC
    # Legacy input is linearFC where: up = positive value > 1, down = negative value (e.g. -2)
    # Convention: linearFC > 0 means upregulated, linearFC < 0 means downregulated
    # From log2FC: if lfc >= 0, linearFC = 2^lfc (positive, > 1)
    #              if lfc < 0,  linearFC = -(2^(-lfc)) = -(1/(2^lfc)) to get negative linear FC
    # This matches the legacy convention where downregulated genes have negative linearFC.
    linear_fc <- ifelse(df$lfc >= 0, 2^df$lfc, -(2^(-df$lfc)))

    # Legacy transform: ifelse(fc > 0, fc, -1/fc) then log2
    # Maps signed linear FC into a symmetric log2 scale:
    #   fc = +2 → log2(2) = 1;  fc = -2 → log2(-1/(-2)) = log2(0.5) = -1
    # Net effect is equivalent to log2FC, but we apply it to match legacy exactly.
    fc_transformed <- ifelse(linear_fc > 0, linear_fc, -1 / linear_fc)
    df$rank_val <- log2(fc_transformed)
    # Legacy: signif(digits = 4)
    df$rank_val <- signif(df$rank_val, digits = 4)

    df <- df[order(df$rank_val, decreasing = TRUE), , drop = FALSE]

    ranks <- df$rank_val
    names(ranks) <- df$gene
    ranks
}

#' Build ranked gene list: minimum p-value across all contrasts
#'
#' For each gene, takes the minimum raw p-value across all provided contrasts,
#' then ranks by -log10(min_pvalue). Always positive (no direction).
#'
#' @param de_tables Named list of DE tables (each with FeatureID and pvalue columns)
#' @return Named numeric vector sorted descending
rank_by_min_pval_any_contrast <- function(de_tables) {
    if (length(de_tables) == 0) return(numeric(0))

    # Collect pvalue columns from all contrasts, aligned by gene ID
    pval_list <- lapply(de_tables, function(dt) {
        df <- data.frame(
            gene = dt$FeatureID,
            pval = dt$pvalue,
            stringsAsFactors = FALSE
        )
        df[!duplicated(df$gene), , drop = FALSE]
    })

    # Merge all contrasts by gene, keeping all genes (full outer join)
    merged <- pval_list[[1]]
    colnames(merged)[2] <- "pval_1"
    if (length(pval_list) > 1) {
        for (i in 2:length(pval_list)) {
            p <- pval_list[[i]]
            colnames(p)[2] <- paste0("pval_", i)
            merged <- merge(merged, p, by = "gene", all = TRUE)
        }
    }

    # Compute row-wise minimum pvalue (matching legacy: min(x, na.rm = TRUE), NA if all NA)
    pval_cols <- grep("^pval_", colnames(merged), value = TRUE)
    if (length(pval_cols) == 1) {
        min_pval <- merged[[pval_cols]]
    } else {
        pval_mat <- as.matrix(merged[, pval_cols, drop = FALSE])
        min_pval <- apply(pval_mat, 1, function(x) {
            if (all(is.na(x))) NA else min(x, na.rm = TRUE)
        })
    }

    df <- data.frame(
        gene = merged$gene,
        min_pval = min_pval,
        stringsAsFactors = FALSE
    )
    df <- df[!is.na(df$min_pval), , drop = FALSE]
    # Floor p at the smallest positive double (see PR #128): an underflowed
    # min p == 0 stays at the TOP instead of collapsing to 0 via Inf -> 0.
    df$rank_val <- -log10(pmax(df$min_pval, .Machine$double.xmin))
    df <- df[order(df$rank_val, decreasing = TRUE), , drop = FALSE]

    ranks <- df$rank_val
    names(ranks) <- df$gene
    ranks
}

#' Build all ranked gene lists for GSEA
#'
#' Convenience wrapper that builds all four ranking variants from per-contrast DE tables.
#'
#' @param de_tables Named list of DE tables (each with FeatureID, log2FoldChange, pvalue)
#' @return Nested list: ranking_method -> contrast_name -> named numeric vector.
#'   The "any_contrast" method has a single entry keyed "any_contrast".
build_ranked_gene_lists <- function(de_tables) {
    ranked <- list(
        pval_wo_direction   = list(),
        pval_with_direction = list(),
        fc                  = list()
    )

    for (contrast in names(de_tables)) {
        dt <- de_tables[[contrast]]
        ranked[["pval_wo_direction"]][[contrast]]   <- rank_by_pval_wo_direction(dt)
        ranked[["pval_with_direction"]][[contrast]] <- rank_by_pval_with_direction(dt)
        ranked[["fc"]][[contrast]]                  <- rank_by_fc(dt)
    }

    # Cross-contrast: minimum pvalue across all contrasts
    ranked[["pval_wo_direction"]][["any_contrast"]] <- rank_by_min_pval_any_contrast(de_tables)

    ranked
}

# ==============================================================================
# LOCAL GSEA (Phase 1 — enrichment migration)
# ==============================================================================

#' Run GSEA using local TERM2GENE/TERM2NAME tables
#'
#' Wraps clusterProfiler::GSEA() with the legacy enrichment parameters.
#' maxGSSize is set to the total number of unique genes in TERM2GENE (legacy behavior).
#' Standalone helper for the clusterProfiler engine; the pipeline runs offline
#' GSEA through run_gsea_all(), whose default engine is fgsea.
#'
#' @param ranked_genes Named numeric vector (gene IDs as names, ranking metric as values).
#'   Must be sorted descending.
#' @param term2gene Two-column data.frame: term ID, gene ID
#' @param term2name Two-column data.frame: term ID, term name
#' @param pvalueCutoff Adjusted p-value cutoff (default 0.05)
#' @param pAdjustMethod P-value adjustment method (default "fdr")
#' @return gseaResult object, or NULL if GSEA fails or produces no results
run_gsea_local <- function(ranked_genes,
                           term2gene,
                           term2name,
                           pvalueCutoff = 0.05,
                           pAdjustMethod = "fdr") {

    if (length(ranked_genes) == 0) {
        message("    Empty ranked gene list — skipping GSEA")
        return(NULL)
    }

    if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
        warning("clusterProfiler package required for GSEA. ",
                "Install with: BiocManager::install('clusterProfiler')")
        return(NULL)
    }

    # Legacy behavior: maxGSSize = total unique genes in the pathway database
    nr_total_genes <- length(unique(term2gene[, 2]))

    res <- tryCatch({
        clusterProfiler::GSEA(
            geneList      = ranked_genes,
            TERM2GENE     = term2gene,
            TERM2NAME     = term2name,
            minGSSize     = 4,
            maxGSSize     = nr_total_genes,
            pAdjustMethod = pAdjustMethod,
            pvalueCutoff  = pvalueCutoff,
            # Run fgsea serially: our parallelism is the outer future.apply job
            # fan-out, so fgsea's default (Windows) SnowParam SOCK cluster would
            # be nested parallelism — fragile ("error writing to connection")
            # and redundant. SerialParam keeps each GSEA job single-process.
            BPPARAM       = BiocParallel::SerialParam()
        )
    }, error = function(e) {
        message("    GSEA failed: ", e$message)
        NULL
    })

    res
}

#' Run independent enrichment jobs, in parallel when workers > 1
#'
#' Generic, method-agnostic orchestration layer for the enrichment engine. A
#' "job" is any independent unit of enrichment work (e.g. one ORA over one gene
#' set and one database, or one GSEA over one ranked list and one database).
#' The same mechanism serves GO, KEGG, ORA, GSEA, and any future method
#' (Reactome, WikiPathways, MSigDB, ...) — callers just supply their own flat
#' job list and a pure worker function; the parallel logic lives here, once.
#'
#' Workers must be PURE compute: no file writing, no plotting, no messages
#' (those belong in the caller's serial assembly step). Results are returned in
#' the SAME order as `jobs`, so downstream assembly is deterministic regardless
#' of worker count or scheduling.
#'
#' @param jobs List of opaque job descriptors.
#' @param fun  Worker function mapping one job -> one result (pure compute).
#' @param workers Integer. Controls only the backend, never the results:
#'   `<= 1` uses a `future::sequential` plan (one job at a time, in-process);
#'   `> 1` uses `future::multisession` with that many workers (Windows-safe,
#'   separate processes). Both paths go through `future.apply::future_lapply()`.
#' @param seed Integer reproducibility seed (the project's `params$seed`). Passed
#'   as `future.seed = seed`, which derives each job's independent L'Ecuyer-CMRG
#'   RNG stream **from this fixed integer** — so results depend only on `seed` and
#'   job position, never on the ambient RNG state, the backend, or the worker
#'   count. This is the single source of truth for enrichment reproducibility:
#'   permutation-based methods (GSEA) return identical results for `workers = 1`,
#'   `4`, or any N, and across independent pipeline rebuilds. (Using
#'   `future.seed = TRUE` instead would key off the ambient RNG at call time, which
#'   drifts between builds — the bug this replaces.) Method-agnostic: any future
#'   RNG-using enrichment method inherits reproducibility for free. If
#'   `future`/`future.apply` are not installed, it degrades to plain `lapply()`.
#' @return List of results, one per job, in input order.
#' @param prefer_lapply_when_sequential When TRUE and `workers <= 1`, use a true
#'   base-R `lapply()` path (no `future_lapply`, hence no future global discovery
#'   and no `future.globals.maxSize` guard). Only safe for DETERMINISTIC stages
#'   with no RNG — ORA (`clusterProfiler::enricher`) qualifies; GSEA (fgsea
#'   permutations) must NOT opt in, so it keeps the `future_lapply(future.seed)`
#'   path at every worker count and its RNG streams / worker-count invariance are
#'   unchanged. Default FALSE preserves the previous behavior.
run_enrichment_jobs <- function(jobs, fun, workers = 1L, seed = 1L,
                                prefer_lapply_when_sequential = FALSE) {
    if (length(jobs) == 0) return(list())

    have_future <- requireNamespace("future", quietly = TRUE) &&
        requireNamespace("future.apply", quietly = TRUE)

    # True sequential base-R path. Taken when future is unavailable, OR when the
    # caller opts in for a deterministic (no-RNG) stage at workers <= 1 (ORA).
    # base::lapply performs NO global export/size check, so the ORA sequential
    # run never touches the future.globals.maxSize guard — the intended behavior
    # for workers = 1. withr::with_seed sets the RNG deterministically and
    # RESTORES the caller's global RNG state on exit (no leak); it has no effect
    # on ORA (which uses no RNG) and is not used for GSEA (see @param).
    use_lapply <- !have_future || (isTRUE(prefer_lapply_when_sequential) && workers <= 1)
    if (use_lapply) {
        if (!have_future && workers > 1) {
            message("  future/future.apply not available — running sequentially. ",
                    "Install with: renv::install(c('future', 'future.apply'))")
        }
        return(withr::with_seed(seed, lapply(jobs, fun)))
    }

    # Future path. Each job carries ONLY the data it needs (its single database's
    # TERM2GENE/TERM2NAME — see .make_ora_worker()/.make_gsea_worker()), so the
    # worker closure captures no large objects and future exports at most one
    # database's tables per job — well under the default 500 MiB guard, which is
    # intentionally left at its default as an early warning. Route through
    # future_lapply with an EXPLICIT integer future.seed: RNG streams depend only
    # on `seed` + job position — not on ambient RNG, backend, or worker count — so
    # results are worker-count-invariant AND identical across independent rebuilds.
    old_plan <- if (workers > 1) {
        future::plan(future::multisession, workers = workers)
    } else {
        future::plan(future::sequential)
    }
    on.exit(future::plan(old_plan), add = TRUE)

    future.apply::future_lapply(jobs, fun, future.seed = seed)
}

# ==============================================================================
# ENRICHMENT AVAILABILITY MANIFEST + INDEX — shared empty-schema builders
# ==============================================================================
# The enrichment manifest is the three-state availability index consumed by the
# Shiny payload (see rnaseq-enrichment-shiny.md §14.3). It is built INSIDE the
# enrichment engine — while every evaluated unit and its per-item significance
# count are still known — because empty units are dropped from pathway_results
# and leave no trace afterwards. The index records the storage coordinates of the
# stored ORA/GSEA objects so downstream (Stage 3B) export never parses the
# concatenated result keys. These helpers fix the column schema in ONE place so
# ORA (assembled in mod_rnaseq_pathway) and GSEA (assembled in run_gsea_all)
# fragments rbind together cleanly.

#' Empty enrichment manifest (canonical column schema)
#'
#' The three-state Shiny UX is derived from `status` (+ `n_significant`):
#'   - "significant" -> evaluated, n_significant > 0  -> enabled;
#'   - "empty"       -> evaluated, n_significant == 0 -> greyed "no significant results";
#'   - "failed"      -> technical/computational failure; n_significant = NA, and
#'                      `evaluated = FALSE` -> hidden (NOT shown as a successful
#'                      zero-result). A failure is never conflated with a
#'                      successful empty analysis.
#' `evaluated = (status != "failed")` is kept as a convenience boolean.
#'
#' @return A 0-row data.frame with the manifest columns.
#' @noRd
.empty_enrichment_manifest <- function() {
    # §17 R2: `subgroup` is the optional level under (group,item) — for ORA
    # contrasts it is up | down | up_down | all (contrast and subgroup are kept in
    # SEPARATE fields, never overloaded into `item`); NA for partition/binary/
    # all_DE/GSEA. `group_type` (direction | partition | pattern | NA) and
    # `group_label` (Up / Down / Up + Down / All / Cluster <x> / Pattern <x> /
    # Compare Clusters / Compare Patterns) are generic, omics-agnostic display
    # metadata driving the compare views without RNA-specific Shiny branches.
    data.frame(
        analysis      = character(0),
        database      = character(0),
        group         = character(0),
        item          = character(0),
        subgroup      = character(0),
        group_type    = character(0),
        group_label   = character(0),
        evaluated     = logical(0),
        status        = character(0),
        n_significant = integer(0),
        has_simplify  = logical(0),
        storage_key   = character(0),
        stringsAsFactors = FALSE
    )
}

#' Empty enrichment index (canonical column schema)
#' @return A 0-row data.frame with the index columns.
#' @noRd
.empty_enrichment_index <- function() {
    data.frame(
        analysis     = character(0),
        database     = character(0),
        group        = character(0),
        item         = character(0),
        container    = character(0),
        storage_key  = character(0),
        has_simplify = logical(0),
        simplify_key = character(0),
        stringsAsFactors = FALSE
    )
}

# ==============================================================================
# ENRICHMENT OUTPUT LAYOUT — centralized path builders
# ==============================================================================
# All enrichment output paths are constructed HERE (one place per subsystem) so
# the directory layout is defined once, not scattered across file.path() calls.
# The analysis context lives in the DIRECTORY path; filenames within a unit are
# short and fixed (results.csv, dotplot.pdf/png, ...) — no db/method/contrast/
# collection tokens repeated in the filename. GO_BP/GO_MF/GO_CC/KEGG all use the
# identical structure (db is just a directory level).

#' Directory for one GSEA result unit: <db>/ranking_by_<method>/<contrast>
#'
#' @param gsea_root The GSEA root (e.g. Enrichment/GSEA).
#' @param db_name Database (GO_BP/GO_MF/GO_CC/KEGG).
#' @param ranking_method Ranking method (fc / pval_with_direction / pval_wo_direction).
#' @param contrast Contrast (or the `any_contrast` pseudo-contrast).
#' @return The unit directory path (not created).
#' @noRd
gsea_unit_dir <- function(gsea_root, db_name, ranking_method, contrast) {
    # Sanitize the user-supplied contrast name before it becomes a path component:
    # a raw "/" or ".." would create unintended nested/parent paths, and ":" fails
    # dir.create()/write.csv() on Windows. Same rule as the online writer.
    contrast <- gsub("[^a-zA-Z0-9_-]", "_", contrast)
    file.path(gsea_root, db_name,
              paste0("ranking_by_", ranking_method), contrast)
}

#' Base directory for one ORA result unit under Enrichment/ORA/<db>/
#'
#' §17 R3 (Option B) — contrast-first physical tree. Returns the BASE directory
#' the unit's per-subgroup leaves hang under (see write_ora_unit_tree()); the
#' user-facing `with_direction`/`without_direction` and `clustering/` splits are
#' retired. Both `contrasts` (up/down/up_down_compare leaves) and
#' `contrasts_wo_direction` (the `all` leaf) share ONE base `contrasts/<round>`:
#'   all_DE               -> <db>/all_DE/<round>            (single whole-table leaf)
#'   contrasts            -> <db>/contrasts/<round>         (+ up/down/up_down_compare)
#'   contrasts_wo_direction -> <db>/contrasts/<round>       (+ all)
#'   partition            -> <db>/partition                 (+ cluster_<x>/compare_clusters)
#'   binary_patterns      -> <db>/binary_patterns           (+ pattern_<x>/compare_patterns)
#' Unknown collections fall back to <db>/<clust_method>/<clust_round> so nothing
#' is ever written outside ORA/<db>/.
#'
#' @param ora_root The ORA root (e.g. Enrichment/ORA).
#' @param db_name Database (GO_BP/GO_MF/GO_CC/KEGG).
#' @param clust_method Collection: all_DE / contrasts / contrasts_wo_direction /
#'   partition / binary_patterns.
#' @param clust_round Round within the collection (contrast name, "any_contrast",
#'   "k", or "best").
#' @return The unit base directory path (not created).
#' @noRd
ora_unit_dir <- function(ora_root, db_name, clust_method, clust_round) {
    db_dir <- file.path(ora_root, db_name)
    # clust_round is often a user-supplied contrast name and becomes a path
    # component; sanitize it (a raw "/" / ".." misroutes, ":" fails on Windows).
    clust_round <- gsub("[^a-zA-Z0-9_-]", "_", clust_round)
    switch(clust_method,
        all_DE                 = file.path(db_dir, "all_DE", clust_round),
        contrasts              = file.path(db_dir, "contrasts", clust_round),
        contrasts_wo_direction = file.path(db_dir, "contrasts", clust_round),
        partition              = file.path(db_dir, "partition"),
        binary_patterns        = file.path(db_dir, "binary_patterns"),
        # fallback: keep any unforeseen collection inside ORA/<db>/
        file.path(db_dir, clust_method, clust_round)
    )
}

#' Filter a 4-element ORA result to a subset of its `Cluster` labels (no recompute)
#'
#' §17 R3 — reuse the SAME biological result objects to materialize a per-subgroup
#' view (UP / DOWN / a single cluster / pattern). Subsets the compareCluster S4
#' objects (@compareClusterResult) and the enrichment tables by `Cluster`; drops
#' unused factor levels so a filtered dotplot renders only the kept group. No
#' enrichment is re-run — this is a pure row filter of existing results.
#'
#' @param ora_result The 4-element list from run_cluster_ora_compute()
#'   (allRes, allRes_simplify, enrichment_table, enrichment_table_simplify).
#' @param keep Character vector of `Cluster` labels to retain.
#' @return A new 4-element list with the same shape, each element filtered to
#'   `keep` (a compareCluster with no surviving rows becomes NULL; a table with
#'   no surviving rows becomes a 0-row data.frame).
#' @noRd
.filter_ora_result_by_cluster <- function(ora_result, keep) {
    keep <- as.character(keep)
    filt_df <- function(df) {
        if (is.null(df) || !("Cluster" %in% names(df))) return(df)
        df[as.character(df$Cluster) %in% keep, , drop = FALSE]
    }
    filt_cc <- function(cc) {
        if (is.null(cc)) return(NULL)
        r <- cc@compareClusterResult
        r <- r[as.character(r$Cluster) %in% keep, , drop = FALSE]
        if (nrow(r) == 0) return(NULL)
        r$Cluster <- droplevels(factor(r$Cluster))
        cc@compareClusterResult <- r
        cc
    }
    list(filt_cc(ora_result[[1]]), filt_cc(ora_result[[2]]),
         filt_df(ora_result[[3]]), filt_df(ora_result[[4]]))
}

# --- §17 R4B: static pipeline comparison plots (ALL significant terms) ---------
# Both operate on an already-computed ORA result table (process_enrichment_table
# output; columns Cluster, Description/ID, Count, p.adjust, in_term, Fold_enrichment).
# Pure plotting: NO enrichment recompute, NO RNG, fail-soft (missing ggplot2 / bad
# columns / plot error -> warn + skip, never stop the pipeline). Interactive hover
# + Top-N are the Shiny counterpart (§17 D10/D11); these are the complete-term
# static artifacts the pipeline is obliged to emit (§17 D9/D10).

# −log10(FDR) with a finite cap so p.adjust == 0 does not produce Inf.
.ora_neglog10 <- function(p) {
    p <- suppressWarnings(as.numeric(p))
    pmin(-log10(pmax(p, .Machine$double.xmin)), 300)
}
# Term label for the Y axis (Description, falling back to ID).
.ora_term_label <- function(df) {
    lab <- if ("Description" %in% names(df)) as.character(df$Description) else NA_character_
    idc <- if ("ID" %in% names(df)) as.character(df$ID) else NA_character_
    ifelse(is.na(lab) | !nzchar(lab), idc, lab)
}

#' UP+DOWN diverging horizontal bar plot (§17 D9) — static, all significant terms
#'
#' Y = term, RIGHT = UP / LEFT = DOWN, bar length = Gene Count (`Count`), fill =
#' −log10(FDR) (a continuous gradient — NOT a red/blue direction encoding). The
#' left side is negative for LAYOUT ONLY (the x axis shows positive magnitudes);
#' direction is read from side-of-zero + the axis title. Per-bar annotation is
#' `count/term size · FE <fold>`. Reuses the existing up-vs-down compareCluster
#' table verbatim (no recompute). Writes `out_file` (PDF). Fail-soft.
#' @noRd
plot_ora_diverging_bars <- function(df, out_file) {
    if (is.null(df) || !is.data.frame(df) || nrow(df) == 0 || is.null(out_file))
        return(invisible(NULL))
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        warning("ggplot2 not installed; skipping ORA diverging-bar plot: ", out_file)
        return(invisible(NULL))
    }
    if (!all(c("Cluster", "Count") %in% names(df))) {
        warning("plot_ora_diverging_bars(): missing Cluster/Count; skipping ", out_file)
        return(invisible(NULL))
    }
    d <- df[as.character(df$Cluster) %in% c("up", "down"), , drop = FALSE]
    if (nrow(d) == 0) return(invisible(NULL))
    d$.term   <- .ora_term_label(d)
    d$.count  <- suppressWarnings(as.numeric(d$Count))
    d$.signed <- ifelse(as.character(d$Cluster) == "up", d$.count, -d$.count)
    d$.neglog <- .ora_neglog10(d$p.adjust %||% NA)
    size_col  <- if ("in_term" %in% names(d)) d$in_term else NA
    fe_col    <- if ("Fold_enrichment" %in% names(d)) d$Fold_enrichment else NA
    d$.lab    <- paste0(d$.count,
                        ifelse(is.na(size_col), "", paste0("/", size_col)),
                        ifelse(is.na(fe_col),   "", paste0(" · FE ", fe_col)))
    # Order terms by strongest signal (max −log10 FDR) so the top of the plot is
    # the most significant; terms shared by up & down align on one row.
    ord <- stats::aggregate(.neglog ~ .term, data = d, FUN = max)
    d$.term <- factor(d$.term, levels = ord$.term[order(ord$.neglog)])

    p <- ggplot2::ggplot(d, ggplot2::aes(x = .signed, y = .term, fill = .neglog)) +
        ggplot2::geom_col(width = 0.7) +
        ggplot2::geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
        ggplot2::geom_text(ggplot2::aes(label = .lab,
                                        hjust = ifelse(.signed >= 0, -0.1, 1.1)),
                           size = 2.3) +
        ggplot2::scale_x_continuous(labels = function(x) abs(x),
                                    expand = ggplot2::expansion(mult = 0.18)) +
        ggplot2::scale_fill_viridis_c(name = "-log10(FDR)", option = "C") +
        ggplot2::labs(x = "Gene Count   (<- DOWN  |  UP ->)", y = NULL,
                      title = "UP vs DOWN enrichment (all significant terms)") +
        ggplot2::theme_minimal(base_size = 9) +
        ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())

    n_terms <- length(levels(d$.term))
    tryCatch(
        ggplot2::ggsave(out_file, p, device = "pdf",
                        width = 11, height = max(4, 0.28 * n_terms + 1),
                        limitsize = FALSE),
        error = function(e) message("    Diverging-bar plot failed: ", e$message))
    invisible(out_file)
}

#' Multi-group comparison dot matrix (§17 D10) — static, all significant terms
#'
#' Y = term, X = group (`Cluster`: cluster or pattern), dot size = Gene Count
#' §5/§9: Compare Contrasts — a static cross-contrast dot-matrix artifact. Combines
#' every contrast's direction-agnostic DE ORA table (`contrasts_without_direction`
#' result, passed as a named list contrast -> table) into ONE table with
#' `Cluster` = contrast name, writes the COMPLETE combined CSV, and (when >= 2
#' contrasts contribute significant rows) a dot-matrix PDF via
#' plot_ora_compare_dotmatrix (same X=group / Y=Term ID / size=Count / colour=FDR
#' semantics as Compare Clusters). No ORA recompute. Fail-soft. Returns `out_dir`.
#' @noRd
write_ora_compare_contrasts <- function(de_by_contrast, out_dir) {
    if (is.null(de_by_contrast) || !length(de_by_contrast) || is.null(out_dir))
        return(invisible(NULL))
    parts <- list()
    for (ct in names(de_by_contrast)) {
        d <- de_by_contrast[[ct]]
        if (is.data.frame(d) && nrow(d) > 0 &&
            all(c("ID", "Description", "geneID") %in% names(d))) {
            d$Cluster <- ct                       # compare group = contrast name
            parts[[length(parts) + 1L]] <- d
        }
    }
    if (!length(parts)) return(invisible(NULL))
    combined <- do.call(rbind, parts)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(combined, file.path(out_dir, "compare_contrasts.csv"),
                     quote = TRUE, row.names = FALSE)
    # >= 2 contributing contrasts -> a meaningful comparison figure (§14; else the
    # CSV is still written and the figure is skipped).
    if (length(unique(as.character(combined$Cluster))) >= 2L)
        plot_ora_compare_dotmatrix(combined,
                                   file.path(out_dir, "compare_contrasts.pdf"))
    invisible(out_dir)
}

#' (`Count`), dot colour = −log10(FDR). Reuses the whole unfiltered compareCluster
#' table verbatim (no recompute). Writes `out_file` (PDF). Fail-soft. Interactive
#' hover (Term/Group/Count/GeneRatio/FDR/Fold Enrichment) is the Shiny counterpart.
#' @noRd
plot_ora_compare_dotmatrix <- function(df, out_file) {
    if (is.null(df) || !is.data.frame(df) || nrow(df) == 0 || is.null(out_file))
        return(invisible(NULL))
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        warning("ggplot2 not installed; skipping ORA compare dot matrix: ", out_file)
        return(invisible(NULL))
    }
    if (!all(c("Cluster", "Count") %in% names(df))) {
        warning("plot_ora_compare_dotmatrix(): missing Cluster/Count; skipping ", out_file)
        return(invisible(NULL))
    }
    d <- df
    # §23 F: the Y-axis row identity is the biological Term ID (NOT the Description
    # label), so a term shared across groups is ONE row with multiple points and
    # two different IDs sharing a Description never collapse. Descriptions remain
    # the human-readable y tick labels via scale_y_discrete().
    d$.id     <- as.character(if ("ID" %in% names(d)) d$ID else .ora_term_label(d))
    d$.desc   <- .ora_term_label(d)
    d$.count  <- suppressWarnings(as.numeric(d$Count))
    d$.neglog <- .ora_neglog10(d$p.adjust %||% NA)
    d$.group  <- factor(as.character(d$Cluster),
                        levels = sort(unique(as.character(d$Cluster))))
    lab_map <- tapply(d$.desc, d$.id, function(x) x[1])       # ID -> display label
    ord <- stats::aggregate(.neglog ~ .id, data = d, FUN = max)
    d$.id <- factor(d$.id, levels = ord$.id[order(ord$.neglog)])

    p <- ggplot2::ggplot(d, ggplot2::aes(x = .group, y = .id,
                                         size = .count, colour = .neglog)) +
        ggplot2::geom_point() +
        ggplot2::scale_y_discrete(labels = function(ids) unname(lab_map[ids])) +
        ggplot2::scale_colour_viridis_c(name = "-log10(FDR)", option = "C") +
        ggplot2::scale_size_continuous(name = "Gene Count", range = c(1, 6)) +
        ggplot2::labs(x = NULL, y = NULL,
                      title = "Group comparison (all significant terms)") +
        ggplot2::theme_minimal(base_size = 9) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

    n_terms  <- length(levels(d$.id))
    n_groups <- length(levels(d$.group))
    tryCatch(
        ggplot2::ggsave(out_file, p, device = "pdf",
                        width = max(6, 1.1 * n_groups + 4),
                        height = max(4, 0.26 * n_terms + 1), limitsize = FALSE),
        error = function(e) message("    Compare dot-matrix plot failed: ", e$message))
    invisible(out_file)
}

#' Write the Option-B contrast-first ORA subtree for one unit (serial I/O)
#'
#' §17 R3 — materializes the new physical layout for one (collection, round, db)
#' unit by REUSING the existing result objects (no ORA recompute). Delegates each
#' leaf to write_cluster_ora_outputs() with a `Cluster`-filtered view:
#'   contrasts              -> <base>/{up, down}        (per-direction filter)
#'                             <base>/up_down_compare   (whole up-vs-down table)
#'   contrasts_wo_direction -> <base>/all               (whole direction-agnostic table)
#'   partition              -> <base>/cluster_<label>   (per cluster present in the table)
#'                             <base>/compare_clusters  (whole table; only if >=2 clusters)
#'   binary_patterns        -> <base>/pattern_<label>   (per pattern present)
#'                             <base>/compare_patterns  (whole table; only if >=2 patterns)
#'   all_DE / fallback      -> <base>                   (single whole-table leaf)
#' Per-direction / per-cluster leaves are written only for labels PRESENT in the
#' result table (an evaluated-but-empty cluster has no artifacts). Compare / all /
#' up_down_compare leaves hold ALL significant terms (no Top-N on disk — §17 D11).
#'
#' @param ora_result The 4-element list from run_cluster_ora_compute() (or NULL).
#' @param ora_root The ORA root (e.g. Enrichment/ORA).
#' @param db_name Database.
#' @param collection Collection (clust_method).
#' @param round Round (contrast / any_contrast / k / best).
#' @inheritParams write_cluster_ora_outputs
#' @return Invisibly the character vector of leaf directories written.
#' @noRd
write_ora_unit_tree <- function(ora_result, ora_root, db_name, collection, round,
                                type = "KEGG", maxCategory = 1000,
                                dotplot = TRUE, shared_genes = FALSE) {
    if (length(ora_result) == 0) return(invisible(character(0)))
    base <- ora_unit_dir(ora_root, db_name, collection, round)
    tbl  <- ora_result[[3]]
    present <- if (!is.null(tbl) && "Cluster" %in% names(tbl))
                   unique(as.character(tbl$Cluster)) else character(0)

    # (leaf subdir, labels, plot) specs; labels = NULL means the WHOLE table
    # (compare / all). `plot` selects the leaf's ORA plot:
    #   "dotplot"   = the per-group leaf; its canonical summary is the enrichment
    #                 bar pair (top20 + full) from write_cluster_ora_outputs (§18);
    #   "dotmatrix" = the multi-group comparison dot matrix (D10) — now ALSO used
    #                 for Compare Up & Down (§23 G; the diverging-bars figure is
    #                 retired as the canonical up/down comparison).
    # §23 H: disk directory names are `up/ down/ de/ compare_up_down/`. The INTERNAL
    # manifest/resolver subgroup ids stay `up/down/all/up_down`; only the on-disk
    # leaf names change here (id -> dir is an explicit local mapping, no global
    # rename of "all"). The subgroup id itself is not written to disk.
    specs <- list()
    add <- function(sub, labels, plot = "dotplot")
        specs[[length(specs) + 1]] <<- list(
            dir = if (nzchar(sub)) file.path(base, sub) else base,
            labels = labels, plot = plot)

    if (collection == "contrasts") {
        if ("up"   %in% present) add("up",   "up")
        if ("down" %in% present) add("down", "down")
        add("compare_up_down", NULL, "dotmatrix")     # §23 G/H: up-vs-down dot matrix
    } else if (collection == "contrasts_wo_direction") {
        add("de", NULL)                               # §23 H: direction-agnostic "DE" table
    } else if (collection %in% c("partition", "binary_patterns")) {
        pfx <- if (collection == "partition") "cluster_" else "pattern_"
        cmp <- if (collection == "partition") "compare_clusters" else "compare_patterns"
        for (lab in present)
            add(paste0(pfx, gsub("[^a-zA-Z0-9_-]", "_", lab)), lab)
        if (length(present) >= 2) add(cmp, NULL, "dotmatrix")  # whole multi-group table
    } else {
        add("", NULL)                                 # all_DE / fallback: whole table at base
    }

    written <- character(0)
    for (sp in specs) {
        sub_res <- if (is.null(sp$labels)) ora_result
                   else .filter_ora_result_by_cluster(ora_result, sp$labels)
        # Skip a leaf whose filtered table is empty (defensive; per-label leaves
        # are only added for present labels, so this is a no-op in practice).
        st <- sub_res[[3]]
        if (!is.null(st) && "Cluster" %in% names(st) && nrow(st) == 0) next

        # Compare leaves get the comparison DOT MATRIX instead of the generic
        # per-group enrichment bar; every leaf still gets results/simplify/shared_genes.
        # §23 G: Compare Up & Down now uses the same dot matrix as Compare
        # Clusters/Patterns (diverging bars retired as the canonical up/down figure).
        is_compare <- identical(sp$plot, "dotmatrix")
        write_cluster_ora_outputs(sub_res, unit_dir = sp$dir, type = type,
                                  maxCategory = maxCategory,
                                  dotplot = isTRUE(dotplot) && !is_compare,
                                  shared_genes = shared_genes)
        if (isTRUE(dotplot) && is_compare)
            plot_ora_compare_dotmatrix(st, file.path(sp$dir, "compare_dotmatrix.pdf"))
        written <- c(written, sp$dir)
    }
    invisible(written)
}

#' Build a pure-compute GSEA worker with a minimal captured environment
#'
#' Returns a `function(job)` that runs GSEA for one job. Defining it here (not
#' nested inside run_gsea_all) bounds the closure's environment to the scalar
#' arguments below — so future.apply serializes NOTHING large from the
#' closure. Everything the job needs travels IN the job: the per-job ranked
#' vector (`job$ranked`) AND this job's single-database annotation (built in
#' run_gsea_all). The worker never captures the whole multi-database
#' `local_tables`, so future exports at most one database per job. Pure
#' computation only (no file I/O, no messages), fgsea forced serial via
#' SerialParam. Analogous to .make_ora_worker().
#'
#' Two engines. "fgsea" (default) runs run_fgsea_core(), the call the online
#' path also uses, on `job$gene_sets` and returns every tested set.
#' "clusterProfiler" is the earlier clusterProfiler::GSEA() call on
#' `job$term2gene` / `job$term2name` (minGSSize 4, maxGSSize = all annotated
#' genes, sets above `pvalueCutoff` dropped, seeded only through the per-job
#' RNG stream), kept so earlier offline runs can be reproduced.
#'
#' @param pvalueCutoff GSEA adjusted-p cutoff (clusterProfiler engine only).
#' @param pAdjustMethod P-value adjustment method (clusterProfiler engine only).
#' @param engine "fgsea" or "clusterProfiler".
#' @param min_size Minimum gene-set size (fgsea engine only).
#' @param max_size Maximum gene-set size (fgsea engine only), used when the job
#'   carries no `max_size` of its own.
#' @param seed Integer seed passed to run_fgsea_core() (fgsea engine only).
#' @return A function(job) -> list(ranking_method, contrast, db_name, gsea_result).
#' @noRd
.make_gsea_worker <- function(pvalueCutoff, pAdjustMethod, engine = "fgsea",
                              min_size = 4, max_size = 500, seed = 1L) {
    force(pvalueCutoff); force(pAdjustMethod); force(engine)
    force(min_size); force(max_size); force(seed)
    function(job) {
        res <- tryCatch({
            if (identical(engine, "fgsea")) {
                run_fgsea_core(
                    ranks     = job$ranked,
                    gene_sets = job$gene_sets,
                    min_size  = min_size,
                    max_size  = job$max_size %||% max_size,
                    seed      = seed,
                    # Serial inside each job; see the clusterProfiler branch.
                    bpparam   = BiocParallel::SerialParam()
                )
            } else {
                term2gene <- job$term2gene
                clusterProfiler::GSEA(
                    geneList      = job$ranked,
                    TERM2GENE     = term2gene,
                    TERM2NAME     = job$term2name,
                    minGSSize     = 4,
                    maxGSSize     = length(unique(term2gene[, 2])),
                    pAdjustMethod = pAdjustMethod,
                    pvalueCutoff  = pvalueCutoff,
                    # Serial fgsea inside each job. Outer parallelism is future.apply
                    # over jobs (see run_enrichment_jobs); fgsea's default (Windows)
                    # SnowParam spawns a 14-worker SOCK cluster PER job, which is
                    # nested parallelism — the source of "error writing to
                    # connection" failures under RStudio — and redundant here.
                    BPPARAM       = BiocParallel::SerialParam()
                )
            }
        }, error = function(e) {
            structure(list(message = e$message), class = "gsea_error")
        })
        list(
            ranking_method = job$ranking_method,
            contrast       = job$contrast,
            db_name        = job$db_name,
            gsea_result    = res
        )
    }
}

#' Shape one offline fgsea table for storage
#'
#' Gives the table the identifying columns the earlier clusterProfiler tables
#' had, so their readers (the Shiny enrichment payload, the per-pathway writer,
#' the pathway-membership builder, the multiomics collector) see the same
#' contract: `ID` is the term ID, `pathway` and `Description` the term name
#' (the ID where the term has no name), `setSize`, `enrichmentScore`, `pvalue`,
#' `p.adjust`/`padj` and `core_enrichment` ("/"-separated). fgsea's own `pval`,
#' `ES`, `size` and `leadingEdge` stay alongside. No `method` column is added,
#' as none was before. No statistic is recomputed.
#'
#' @param df Output of run_fgsea_core() (at least one row).
#' @param gene_sets The gene-set list the job was scored on (carries the
#'   `descriptions` attribute used for pathway names).
#' @param db_name Database name.
#' @param contrast Contrast (or `any_contrast`).
#' @param ranking_method Ranking method the job used.
#' @return data.frame, ordered by p-value.
#' @noRd
.format_offline_fgsea <- function(df, gene_sets, db_name, contrast, ranking_method) {
    df <- df[order(df$pval, df$pathway), , drop = FALSE]
    rownames(df) <- NULL
    df$contrast       <- contrast
    df$database       <- db_name
    df$ranking_method <- ranking_method
    df <- add_pathway_names(df, db_name, gene_sets)

    named <- !is.na(df$pathway_name) & nzchar(df$pathway_name)
    df$ID              <- df$pathway
    df$Description     <- ifelse(named, df$pathway_name, df$pathway)
    df$pathway         <- df$Description
    df$pathway_name    <- NULL
    df$setSize         <- df$size
    df$enrichmentScore <- df$ES
    df$pvalue          <- df$pval
    df$p.adjust        <- df$padj
    df$core_enrichment <- gsub(",", "/", df$leadingEdge, fixed = TRUE)
    df
}

#' Wrap significant offline fgsea rows in a gseaResult for the plot helpers
#'
#' enrichplot's dotplot/gseaplot2 and plot_gsea_ridgeplot() take a gseaResult.
#' This builds one from rows that were already computed and filtered for
#' display; nothing is re-scored. Returns NULL (plots are then skipped or fall
#' back) when DOSE, which defines the class, is not available.
#'
#' @param sig_df Significant rows from .format_offline_fgsea().
#' @param ranked The ranked vector the job was scored on.
#' @param gene_sets The gene-set list the job was scored on.
#' @param pvalue_cutoff Display cutoff, recorded in the params slot.
#' @return A gseaResult object, or NULL.
#' @noRd
.fgsea_as_gsea_result <- function(sig_df, ranked, gene_sets, pvalue_cutoff = 0.05) {
    if (is.null(sig_df) || nrow(sig_df) == 0) return(NULL)
    if (!requireNamespace("DOSE", quietly = TRUE)) return(NULL)
    cls <- tryCatch(methods::getClassDef("gseaResult", where = asNamespace("DOSE")),
                    error = function(e) NULL)
    if (is.null(cls)) return(NULL)

    sig_df <- sig_df[order(sig_df$p.adjust, sig_df$pvalue, sig_df$ID), , drop = FALSE]
    result <- data.frame(
        ID              = sig_df$ID,
        Description     = sig_df$Description,
        setSize         = sig_df$setSize,
        enrichmentScore = sig_df$enrichmentScore,
        NES             = sig_df$NES,
        pvalue          = sig_df$pvalue,
        p.adjust        = sig_df$p.adjust,
        core_enrichment = sig_df$core_enrichment,
        row.names       = sig_df$ID,
        stringsAsFactors = FALSE
    )
    slots <- list(
        result   = result,
        geneSets = unclass(gene_sets)[result$ID],
        geneList = ranked,
        organism = "UNKNOWN",
        setType  = "UNKNOWN",
        keytype  = "UNKNOWN",
        readable = FALSE,
        # gseaplot2 reads `exponent` (fgsea's gseaParam, 1 by default).
        params   = list(pvalueCutoff = pvalue_cutoff, pAdjustMethod = "BH",
                        exponent = 1)
    )
    slots <- slots[names(slots) %in% methods::slotNames(cls)]
    tryCatch(do.call(methods::new, c(list(Class = cls), slots)),
             error = function(e) {
                 message("    could not build a gseaResult for plotting: ",
                         conditionMessage(e))
                 NULL
             })
}

#' Format a duration in seconds for the GSEA progress lines
#'
#' @param sec Duration in seconds (NA allowed).
#' @return Character scalar: "42s", "12m 05s" or "2h 03m"; "NA" when unknown.
#' @noRd
.format_gsea_duration <- function(sec) {
    if (length(sec) != 1 || is.na(sec)) return("NA")
    sec <- round(sec)
    if (sec < 100) return(sprintf("%ds", sec))
    if (sec < 3600) return(sprintf("%dm %02ds", sec %/% 60, sec %% 60))
    sprintf("%dh %02dm", sec %/% 3600, (sec %% 3600) %/% 60)
}

#' Time a GSEA worker and announce each finished job to the main process
#'
#' Wraps a `function(job)` worker without touching what it computes: the
#' wrapped worker's result is returned as is, plus `duration_sec` and `status`
#' ("ok", or "failed" for a caught `gsea_error` / a missing result — the same
#' two cases run_gsea_all() reports as technical failures).
#'
#' After each job it signals a `gsea_job_done` condition. The condition also
#' has class `immediateCondition`, which `future` relays from a multisession
#' worker to the main process straight away, while the rest of that worker's
#' chunk is still running — a worker `message()` would only arrive when the
#' whole chunk is done. With no handler registered the signal does nothing.
#' Neither the timing nor the signal draws from the RNG, so the per-job
#' streams set by `future.seed` are unaffected.
#'
#' Built by a factory, like .make_gsea_worker(), so the closure captures only
#' `worker`.
#'
#' @param worker A function(job) -> list(ranking_method, contrast, db_name,
#'   gsea_result), e.g. the output of .make_gsea_worker().
#' @return A function(job) returning the worker's list plus `duration_sec`
#'   and `status`.
#' @noRd
.with_gsea_job_timing <- function(worker) {
    force(worker)
    function(job) {
        started <- proc.time()[["elapsed"]]
        out <- worker(job)
        out$duration_sec <- proc.time()[["elapsed"]] - started
        failed <- is.null(out$gsea_result) || inherits(out$gsea_result, "gsea_error")
        out$status <- if (failed) "failed" else "ok"
        signalCondition(structure(
            class = c("gsea_job_done", "immediateCondition", "condition"),
            list(message        = "GSEA job done",
                 call           = NULL,
                 contrast       = out$contrast,
                 db_name        = out$db_name,
                 ranking_method = out$ranking_method,
                 duration_sec   = out$duration_sec,
                 status         = out$status)
        ))
        out
    }
}

#' Build the main-process handler that prints GSEA progress
#'
#' Returns a handler for the `gsea_job_done` condition signalled by
#' .with_gsea_job_timing(). It runs in the main R process, so its `message()`
#' reaches the console directly (RStudio, Rscript and `tar_make()` alike)
#' instead of waiting for worker output to be collected. It prints one block
#' every `every` finished jobs and one for the last job, naming the job that
#' just finished:
#'
#' ```
#' [GSEA] 10/93 (10.8%) | elapsed: 12m 04s
#'   Completed: TP1_T_vs_C | GO_BP | fc | 42s
#' ```
#'
#' @param total Number of jobs dispatched.
#' @param every Report every this many finished jobs.
#' @param clock Function returning the current time in seconds; replaceable
#'   so tests do not depend on wall-clock time.
#' @return A function(cond), called for its side effect.
#' @noRd
.make_gsea_progress_handler <- function(total, every = 5L,
                                        clock = function() proc.time()[["elapsed"]]) {
    force(total); force(every); force(clock)
    started <- clock()
    seen <- character(0)
    function(cond) {
        # A backend may hand the same condition over again when it collects a
        # finished future; count each job once.
        key <- paste(cond$contrast, cond$db_name, cond$ranking_method, sep = "\r")
        if (key %in% seen) return(invisible(NULL))
        seen <<- c(seen, key)
        done <- length(seen)
        if (done %% every != 0 && done != total) return(invisible(NULL))
        message(sprintf("\n[GSEA] %d/%d (%.1f%%) | elapsed: %s\n  Completed: %s | %s | %s | %s%s",
                        done, total, 100 * done / total,
                        .format_gsea_duration(clock() - started),
                        cond$contrast, cond$db_name, cond$ranking_method,
                        .format_gsea_duration(cond$duration_sec),
                        if (identical(cond$status, "failed")) " | FAILED" else ""))
        invisible(NULL)
    }
}

#' Write the per-job GSEA timing table
#'
#' One row per dispatched job, in job order, for spotting unusually slow
#' jobs. Durations differ from run to run, so this file is a diagnostic and
#' is not part of any result.
#'
#' @param job_results List of results from the timed GSEA worker.
#' @param path File to write (tab-separated).
#' @return `path`, invisibly.
#' @noRd
.write_gsea_job_timings <- function(job_results, path) {
    field <- function(name) vapply(job_results, function(jr) as.character(jr[[name]]), character(1))
    timings <- data.frame(
        contrast       = field("contrast"),
        database       = field("db_name"),
        ranking_method = field("ranking_method"),
        duration_sec   = round(vapply(job_results, function(jr) jr$duration_sec, numeric(1)), 2),
        status         = field("status"),
        stringsAsFactors = FALSE
    )
    utils::write.table(timings, path, sep = "\t", quote = FALSE, row.names = FALSE)
    invisible(path)
}

#' Run GSEA across all ranking methods, contrasts, and databases
#'
#' Orchestrator that runs GSEA for every combination of ranking method x
#' contrast x database loaded from local tables. Jobs are independent and run
#' in parallel when future.apply is available.
#'
#' With engine "fgsea" (default) every job goes through run_fgsea_core(), the
#' fgsea call the online path uses. Every ranking is treated alike, with no
#' primary one: each unit's full table (every tested gene set) is written to
#' its results.csv, and the returned results hold only the sets at
#' padj <= pvalueCutoff, under `<db>_gsea_<ranking>`, in the column layout of
#' the clusterProfiler tables (see .format_offline_fgsea()). That is the
#' in-memory contract the clusterProfiler engine produces too, so downstream
#' readers see no change of shape. In particular the multiomics collector
#' still pools all rankings of the RNA layer (no `method` column, so
#' select_layer_method_rows() keeps every row); that is kept for compatibility
#' only, pending a scientific review of the multiomics integration, not
#' because pooling the minimum p-value across rankings has been approved.
#'
#' @param ranked_genes Output of build_ranked_gene_lists()
#' @param local_tables Output of load_local_pathway_tables()
#' @param pvalueCutoff Adjusted p-value cutoff (display and counts; with the
#'   clusterProfiler engine also the filter applied by GSEA itself)
#' @param pAdjustMethod P-value adjustment method (clusterProfiler engine; fgsea
#'   always reports Benjamini-Hochberg)
#' @param output_dir Directory for GSEA result CSVs
#' @param workers Number of parallel workers (default 1 = sequential).
#'   Parallelization uses future::plan(multisession) which is Windows-safe.
#' @param per_pathway_artifacts,max_terms_in_dotplot,dotplot,ridgeplot,ridgeplot_all_genes,pathway_heatmaps
#'   Output toggles (see .run_local_enrichment()).
#' @param gene_context,expr_mat,annotation_col Optional inputs for the rich
#'   per-pathway tables and heatmaps (serial stage only).
#' @param seed Integer seed: the per-job RNG streams, and fgsea's own seed.
#' @param engine "fgsea" or "clusterProfiler" (see resolve_rna_gsea_settings()).
#' @param min_size,max_size Gene-set size limits for the fgsea engine. The
#'   defaults are those of the earlier offline runs: 4, and NULL, which means
#'   the number of unique genes in each database's TERM2GENE table.
#' @return Nested list compatible with downstream consumers:
#'   contrast -> db_method_key -> data.frame with padj, NES, etc.
run_gsea_all <- function(ranked_genes,
                         local_tables,
                         pvalueCutoff = 0.05,
                         pAdjustMethod = "fdr",
                         output_dir = NULL,
                         workers = 1,
                         per_pathway_artifacts = FALSE,
                         max_terms_in_dotplot = 20,
                         dotplot = TRUE,
                         ridgeplot = FALSE,
                         ridgeplot_all_genes = FALSE,
                         pathway_heatmaps = FALSE,
                         gene_context = NULL,
                         expr_mat = NULL,
                         annotation_col = NULL,
                         seed = 1L,
                         engine = "fgsea",
                         min_size = 4,
                         max_size = NULL) {

    engine <- match.arg(engine, c("fgsea", "clusterProfiler"))
    use_fgsea <- identical(engine, "fgsea")

    if (!is.null(output_dir)) {
        dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    }

    # fgsea takes a named list of gene sets; convert each database's TERM2GENE
    # once here rather than once per job.
    gene_sets_by_db <- if (use_fgsea) {
        lapply(local_tables, function(t) term2gene_to_gene_sets(t$TERM2GENE, t$TERM2NAME))
    } else NULL

    # ------------------------------------------------------------------
    # 1. Build flat job list. Each job carries EVERYTHING it needs: its OWN
    #    ranked vector (`ranked`) AND its OWN single database's annotation
    #    (`gene_sets` for fgsea, `term2gene`/`term2name` for clusterProfiler).
    #    Neither the whole `ranked_genes`
    #    structure nor the whole multi-database `local_tables` is captured by the
    #    worker closure, so future never broadcasts them as globals. The per-job
    #    payloads ride in the `jobs` iteration list (sent one-at-a-time to
    #    workers). NB: `local_tables[[db]]$TERM2GENE` is assigned by REFERENCE
    #    (copy-on-write) — jobs sharing a database point at the same object in the
    #    master, so this does NOT duplicate the annotation tables in memory; only
    #    the single database in play is serialized when a job is dispatched.
    # ------------------------------------------------------------------
    jobs <- list()
    for (ranking_method in names(ranked_genes)) {
        for (contrast in names(ranked_genes[[ranking_method]])) {
            if (length(ranked_genes[[ranking_method]][[contrast]]) == 0) next

            for (db_name in names(local_tables)) {
                job <- list(
                    ranking_method = ranking_method,
                    contrast       = contrast,
                    db_name        = db_name,
                    ranked         = ranked_genes[[ranking_method]][[contrast]]
                )
                if (use_fgsea) {
                    job$gene_sets <- gene_sets_by_db[[db_name]]
                    # NULL keeps the earlier offline limit: every annotated
                    # gene of this database, as the clusterProfiler engine does.
                    job$max_size  <- max_size %||%
                        length(unique(local_tables[[db_name]]$TERM2GENE[, 2]))
                } else {
                    job$term2gene <- local_tables[[db_name]]$TERM2GENE
                    job$term2name <- local_tables[[db_name]]$TERM2NAME
                }
                jobs[[length(jobs) + 1]] <- job
            }
        }
    }

    if (length(jobs) == 0) {
        return(list(results = list(), plot_files = list(),
                    manifest = .empty_enrichment_manifest(),
                    index = .empty_enrichment_index()))
    }

    message("  ", length(jobs), " GSEA jobs to run",
            if (workers > 1) paste0(" (", workers, " workers)") else " (sequential)")

    # ------------------------------------------------------------------
    # 2. Run GSEA computation (parallel or sequential)
    # ------------------------------------------------------------------
    # Build the worker via a factory (NOT a nested closure). A closure defined
    # inside run_gsea_all() would carry this whole execution frame — including
    # the large `jobs` list and `ranked_genes` — as its environment, and future
    # would serialize all of it. The factory bounds the worker's environment to
    # scalar settings; the ranked vector AND the single-database annotation
    # ride in each `job` (the future_lapply iteration list,
    # sent per-job), so no multi-database `local_tables` is ever broadcast — the
    # fix for the >500 MiB future-globals failure exposed by the full Assaf run.
    run_one_gsea_job <- .make_gsea_worker(pvalueCutoff, pAdjustMethod,
                                          engine = engine, min_size = min_size,
                                          max_size = max_size, seed = seed)

    # Dispatch pure GSEA compute through the generic parallel orchestration
    # layer. Assembly + all file I/O happen serially below (deterministic).
    # `seed` (the project's params$seed) fixes the per-job RNG streams so GSEA
    # is reproducible across worker counts and independent rebuilds.
    # The timing wrapper adds each job's duration and announces it as it
    # finishes; the handler below prints those announcements from the main
    # process, so progress shows while the workers are still busy.
    compute_started <- proc.time()[["elapsed"]]
    job_results <- withCallingHandlers(
        run_enrichment_jobs(jobs, .with_gsea_job_timing(run_one_gsea_job),
                            workers, seed = seed),
        gsea_job_done = .make_gsea_progress_handler(length(jobs))
    )
    n_failed <- sum(vapply(job_results, function(jr) identical(jr$status, "failed"),
                           logical(1)))
    message("\n  GSEA computations complete: ", length(jobs), " jobs in ",
            .format_gsea_duration(proc.time()[["elapsed"]] - compute_started),
            if (n_failed > 0) paste0(" (", n_failed, " failed)"),
            ". Now writing results and generating plots...")
    if (!is.null(output_dir)) {
        # Written before the serial stage so the timings exist even if
        # writing or plotting is interrupted.
        .write_gsea_job_timings(job_results,
                                file.path(output_dir, "gsea_job_timings.tsv"))
    }

    # ------------------------------------------------------------------
    # 3. Assemble results and write files (serial, deterministic)
    # ------------------------------------------------------------------
    results <- list()
    plot_files <- list()
    # Availability manifest + storage index accumulators. One manifest row per
    # EVALUATED (db x ranking x contrast) job. `status` distinguishes a
    # SUCCESSFUL-EMPTY analysis ("empty", n_significant = 0) from a TECHNICAL
    # FAILURE ("failed", n_significant = NA, evaluated = FALSE) so Shiny never
    # renders a crashed unit as "no significant results". fgsea statistical
    # warnings (ties, unbalanced p-values) do NOT reach here — they occur inside
    # a successful GSEA call and never raise the caught `gsea_error` condition.
    # Index rows are recorded only for units that actually get a stored table.
    manifest_rows <- list()
    index_rows    <- list()
    # §17 R2: GSEA has no subgroup/compare-grouping — the new generic fields are
    # NA here (the GSEA UI uses ranking labels separately). Columns are present so
    # the ORA + GSEA manifests rbind cleanly.
    gsea_manifest_row <- function(status, n_sig) data.frame(
        analysis = "GSEA", database = db_name, group = ranking_method,
        item = contrast, subgroup = NA_character_,
        group_type = NA_character_, group_label = NA_character_,
        evaluated = !identical(status, "failed"),
        status = status,
        n_significant = if (identical(status, "failed")) NA_integer_ else as.integer(n_sig),
        has_simplify = FALSE, storage_key = result_key, stringsAsFactors = FALSE)

    for (jr in job_results) {
        db_name        <- jr$db_name
        ranking_method <- jr$ranking_method
        contrast       <- jr$contrast
        res            <- jr$gsea_result
        result_key     <- paste0(db_name, "_gsea_", ranking_method)

        # TECHNICAL FAILURE: the worker caught an error (class "gsea_error"), or —
        # defensively — returned no result object at all. This is NOT a successful
        # zero-result: mark status = "failed" (evaluated = FALSE, n_significant = NA)
        # so the three-state UX hides it rather than greying it as empty.
        if (inherits(res, "gsea_error")) {
            message("  GSEA FAILED (technical): ", db_name, " | ", ranking_method,
                    " | ", contrast, " — ", res$message)
            manifest_rows[[length(manifest_rows) + 1]] <- gsea_manifest_row("failed", NA_integer_)
            next
        }
        if (is.null(res)) {
            message("  GSEA FAILED (no result object): ", db_name, " | ",
                    ranking_method, " | ", contrast)
            manifest_rows[[length(manifest_rows) + 1]] <- gsea_manifest_row("failed", NA_integer_)
            next
        }

        # SUCCESSFUL but zero rows -> evaluated-but-empty (a real biological
        # outcome), distinct from the failures above.
        # (With fgsea, zero rows means no gene set was within the size limits.)
        if (nrow(as.data.frame(res)) == 0) {
            message("  ", db_name, " | ", ranking_method, " | ", contrast,
                    if (use_fgsea) ": no gene set within the size limits"
                    else ": evaluated, 0 significant")
            manifest_rows[[length(manifest_rows) + 1]] <- gsea_manifest_row("empty", 0L)
            next
        }

        if (use_fgsea) {
            res_df <- .format_offline_fgsea(
                res, gene_sets_by_db[[db_name]], db_name, contrast, ranking_method)
        } else {
            # Convert to data.frame for storage and downstream compatibility
            res_df <- as.data.frame(res)
            res_df$contrast <- contrast
            res_df$database <- db_name
            res_df$ranking_method <- ranking_method

            # Ensure downstream-required columns exist
            if ("p.adjust" %in% colnames(res_df) && !"padj" %in% colnames(res_df)) {
                res_df$padj <- res_df$p.adjust
            }
            if ("Description" %in% colnames(res_df) && !"pathway" %in% colnames(res_df)) {
                res_df$pathway <- res_df$Description
            }
        }

        sig_df <- .gsea_significant_rows(res_df, pvalueCutoff)
        n_sig  <- nrow(sig_df)
        message("  ", db_name, " | ", ranking_method, " | ", contrast,
                ": ", n_sig, " significant (padj <= ", pvalueCutoff, ")")

        # In memory, only the significant sets, as the clusterProfiler engine
        # (whose result is already cut at pvalueCutoff) has always stored; the
        # full fgsea table goes to results.csv below. A unit with nothing
        # significant is then stored nowhere in memory, as before.
        stored <- if (use_fgsea) sig_df else res_df
        if (nrow(stored) > 0) {
            if (is.null(results[[contrast]])) results[[contrast]] <- list()
            results[[contrast]][[result_key]] <- stored
            index_rows[[length(index_rows) + 1]] <- data.frame(
                analysis = "GSEA", database = db_name, group = ranking_method,
                item = contrast, container = contrast, storage_key = result_key,
                has_simplify = FALSE, simplify_key = NA_character_,
                stringsAsFactors = FALSE)
        }

        # Availability manifest: an evaluated unit; status tracks whether it
        # cleared the significance cutoff.
        manifest_rows[[length(manifest_rows) + 1]] <-
            gsea_manifest_row(if (n_sig > 0) "significant" else "empty", n_sig)

        # Write CSV
        if (!is.null(output_dir)) {
            # Unit dir: GSEA/<db>/ranking_by_<method>/<contrast>/. Filenames are
            # short and fixed (context is already in the path).
            gsea_sub_dir <- gsea_unit_dir(output_dir, db_name, ranking_method, contrast)
            dir.create(gsea_sub_dir, recursive = TRUE, showWarnings = FALSE)
            csv_file <- file.path(gsea_sub_dir, "results.csv")
            write.csv(res_df, file = csv_file, row.names = FALSE)

            # Object the plot helpers take: the clusterProfiler result itself,
            # or, for fgsea, the significant rows wrapped as a gseaResult.
            plot_obj <- if (!use_fgsea) res else if (n_sig > 0) {
                .fgsea_as_gsea_result(sig_df, ranked_genes[[ranking_method]][[contrast]],
                                      gene_sets_by_db[[db_name]], pvalueCutoff)
            } else NULL

            # Generate dotplot if significant results exist (config-gated).
            # Primary: enrichplot::dotplot() on the gseaResult object.
            # Fallback: basic ggplot2 scatterplot (visual approximation only).
            if (isTRUE(dotplot) && n_sig >= 3) {
                plot_file <- file.path(gsea_sub_dir, "dotplot.png")
                plot_key <- paste0(db_name, "_", ranking_method, "_", contrast)
                show_n <- min(max_terms_in_dotplot, n_sig)

                plotted <- FALSE

                # Primary: enrichplot::dotplot on gseaResult S4 object
                if (!is.null(plot_obj) && requireNamespace("enrichplot", quietly = TRUE)) {
                    tryCatch({
                        p <- enrichplot::dotplot(plot_obj, showCategory = show_n)
                        ggplot2::ggsave(plot_file, p, width = 10, height = 8)
                        plot_files[[plot_key]] <- plot_file
                        plotted <- TRUE
                    }, error = function(e) {
                        message("    enrichplot::dotplot() failed: ", e$message,
                                " — falling back to ggplot2")
                    })
                }

                # Fallback: basic ggplot2 scatterplot (not equivalent to dotplot)
                if (!plotted) {
                    tryCatch({
                        top <- head(sig_df[order(sig_df$padj), ], show_n)
                        top$pathway_label <- substr(top$Description, 1, 60)
                        p <- ggplot2::ggplot(
                            top,
                            ggplot2::aes(x = NES, y = reorder(pathway_label, NES))
                        ) +
                            ggplot2::geom_point(
                                ggplot2::aes(size = setSize, color = -log10(padj))
                            ) +
                            ggplot2::scale_color_gradient(
                                low = "blue", high = "red", name = "-log10(padj)"
                            ) +
                            ggplot2::labs(
                                title = paste("GSEA:", db_name, "|", ranking_method),
                                subtitle = contrast,
                                x = "Normalized Enrichment Score",
                                y = "",
                                size = "Gene Set Size"
                            ) +
                            ggplot2::theme_minimal() +
                            ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))
                        ggplot2::ggsave(plot_file, p, width = 10, height = 8)
                        plot_files[[plot_key]] <- plot_file
                    }, error = function(e) {
                        message("    Fallback plot also failed: ", e$message)
                    })
                }
            }

            # Enrichment summary bar plots (§18 D18.1) — the canonical GSEA
            # summary figure, matching the Shiny GSEA Enrichment Plot (X = signed
            # NES, fill = -log10(FDR), annotation "<set size> genes · LE <n>").
            # Two static versions: Top 20 (by adj p) and Full (all significant
            # pathways). Additive — the existing dotplot.png above is kept.
            if (isTRUE(dotplot) && n_sig > 0) {
                write_enrichment_bar_pair(
                    .gsea_significant_rows(res_df, pvalueCutoff),
                    gsea_sub_dir, plot_gsea_enrichment_bar)
            }

            # ----------------------------------------------------------
            # Per-pathway GSEA artifacts (gseaplot2 PNGs + rich core-gene CSVs +
            # optional expression heatmaps). The per-pathway loop runs when EITHER
            # gsea.per_pathway_artifacts (plots + core-gene tables) OR
            # plots.pathway_heatmaps is enabled; each artifact is gated inside.
            # `gene_context`/`expr_mat`/`annotation_col` are used only here in the
            # serial stage — never captured by the bounded GSEA worker.
            # ----------------------------------------------------------
            if (isTRUE(per_pathway_artifacts) || isTRUE(pathway_heatmaps)) {
                save_gsea_per_pathway_artifacts(
                    gsea_result    = plot_obj,
                    res_df         = res_df,
                    output_dir     = file.path(gsea_sub_dir, "per_pathway"),
                    gene_context   = gene_context,
                    expr_mat       = expr_mat,
                    annotation_col = annotation_col,
                    plots          = isTRUE(per_pathway_artifacts),
                    heatmaps       = isTRUE(pathway_heatmaps),
                    sig_cutoff     = pvalueCutoff,
                    # Passed directly so the tables and heatmaps do not need
                    # plot_obj, which is NULL for fgsea when DOSE is missing.
                    ranked         = ranked_genes[[ranking_method]][[contrast]],
                    gene_sets      = if (use_fgsea) gene_sets_by_db[[db_name]] else NULL
                )
            }

            # GSEA ridgeplots (legacy ridgeplot_edited / ridgeplot_edited1).
            # Additive, config-gated, fail-soft; serial stage only (never in a
            # worker). Leading-edge -> ridgeplot/plot.png + data.csv; all-genes ->
            # ridgeplot/plot_all_genes.png + data_all_genes.csv (same dir).
            #
            # §17 D1 (legacy FC hack): the ridge X-axis shows FOLD CHANGE, not the
            # GSEA ranking metric — the same `values_for_x_axis = ranked_genes_by_fc`
            # the legacy always passed (Neat_RNA-Seq_1.0.Rmd). This holds for ALL
            # specific-contrast rankings (fc / pval_with_direction / pval_wo_direction).
            # §17 D2: `any_contrast` is a cross-contrast min-p unit with NO single FC
            # vector — the legacy EXPLICITLY excluded it (`contrast != "any_contrast"`),
            # so NO ridge is drawn here (matches the Shiny "FC ridge unavailable" state).
            # The GSEA result itself is unchanged for any_contrast.
            fc_x_values <- if (identical(contrast, "any_contrast")) NULL
                           else ranked_genes[["fc"]][[contrast]]
            # plot_obj is NULL for an fgsea unit with no significant set.
            draw_ridge <- (isTRUE(ridgeplot) || isTRUE(ridgeplot_all_genes)) &&
                          !is.null(plot_obj) &&
                          !identical(contrast, "any_contrast") &&
                          !is.null(fc_x_values) && length(fc_x_values) > 0
            if (draw_ridge) {
                ridge_key <- paste0(db_name, "_", ranking_method, "_", contrast)
                ridge_dir <- file.path(gsea_sub_dir, "ridgeplot")
                if (isTRUE(ridgeplot)) {
                    rp <- plot_gsea_ridgeplot(
                        gsea_result      = plot_obj,
                        out_dir          = ridge_dir,
                        show_category    = max_terms_in_dotplot,
                        x_axis_title     = "log2 Fold Change",
                        core_enrichment  = TRUE,
                        values_for_x_axis = fc_x_values
                    )
                    if (!is.null(rp)) plot_files[[paste0("ridge_", ridge_key)]] <- rp
                }
                if (isTRUE(ridgeplot_all_genes)) {
                    rpa <- plot_gsea_ridgeplot(
                        gsea_result      = plot_obj,
                        out_dir          = ridge_dir,
                        show_category    = max_terms_in_dotplot,
                        x_axis_title     = "log2 Fold Change",
                        core_enrichment  = FALSE,
                        values_for_x_axis = fc_x_values
                    )
                    if (!is.null(rpa)) plot_files[[paste0("ridge_allG_", ridge_key)]] <- rpa
                }
            }
        }
    }

    manifest <- if (length(manifest_rows) > 0) do.call(rbind, manifest_rows) else .empty_enrichment_manifest()
    index    <- if (length(index_rows) > 0)    do.call(rbind, index_rows)    else .empty_enrichment_index()

    list(results = results, plot_files = plot_files, manifest = manifest, index = index)
}

# ==============================================================================
# PER-PATHWAY GSEA ARTIFACTS (Phase 3 — legacy outputs)
# ==============================================================================

#' Select the significant rows of a GSEA result at the effective cutoff
#'
#' With the clusterProfiler engine, GSEA() already filters its `@result` to
#' significant rows; with the fgsea engine every tested set is kept and this is
#' the only significance filter. This helper selects on the ADJUSTED p-value
#' (`padj`) using the SAME configured cutoff (`gsea_pvalue_cutoff` if set,
#' else `pvalue_cutoff`) so every downstream artifact decision (dotplot gate,
#' per-pathway plots/tables/heatmaps, counts) tracks the config instead of a hard-coded 0.05. Uses `<=` to match GSEA's
#' filtering contract. NA `padj` rows are excluded.
#'
#' @param res_df GSEA result data.frame (must have a `padj` column).
#' @param sig_cutoff Effective adjusted-p significance cutoff.
#' @return The subset of `res_df` that is significant (0-row frame if none/NA-only).
#' @noRd
.gsea_significant_rows <- function(res_df, sig_cutoff = 0.05) {
    if (is.null(res_df) || !is.data.frame(res_df) ||
        !"padj" %in% names(res_df) || nrow(res_df) == 0) {
        return(res_df[0, , drop = FALSE])
    }
    res_df[!is.na(res_df$padj) & res_df$padj <= sig_cutoff, , drop = FALSE]
}

#' Save per-pathway GSEA artifacts: enrichment plots, core-gene tables, heatmaps
#'
#' For each significant pathway in the GSEA result, produces (each gated):
#'   - plots/{pathway_id}.png            enrichplot::gseaplot2  (needs `plots`)
#'   - core_genes/{pathway_id}.csv       leading-edge genes with stats
#'   - heatmaps_all_genes/{pathway_id}.png   expression heatmap, all pathway
#'                                           genes (needs `heatmaps` + `expr_mat`)
#'   - heatmaps_core_genes/{pathway_id}.png  expression heatmap, leading-edge only
#'
#' The core-gene CSV is enriched by left-joining `gene_context` (a per-gene table
#' of expression / DE stats / z-scores, built omics-specifically upstream and
#' keyed by its first column). When `gene_context` is NULL it falls back to the
#' minimal `gene, rank_value` table. All artifacts are fail-soft; this runs only
#' in the serial output stage, never inside a parallel worker.
#'
#' File writing vs computation: gseaplot2 PNGs AND the core-gene CSVs are written
#' only when `plots` (i.e. gsea.per_pathway_artifacts) is TRUE. Heatmaps are an
#' independent output (`heatmaps` / plots.pathway_heatmaps): they may run with
#' `plots = FALSE`, deriving their gene sets in memory without writing any
#' core-gene CSV.
#'
#' Only the gseaplot2 PNGs need the gseaResult. The core-gene CSVs and the
#' heatmaps take the ranking and the gene sets from `ranked` / `gene_sets` when
#' given, so they are still written when no gseaResult can be built (DOSE
#' unavailable for the fgsea engine).
#'
#' @param gsea_result gseaResult S4 object (clusterProfiler::GSEA(), or
#'   .fgsea_as_gsea_result()), or NULL to skip the gseaplot2 PNGs only.
#' @param res_df Data.frame version of the result (with padj, pathway, etc.)
#' @param output_dir The per_pathway/ directory for this GSEA unit.
#' @param gene_context Optional per-gene data.frame (first column = gene ID)
#'   with annotation / expression / DE / z-score columns to enrich core-gene CSVs.
#' @param expr_mat Optional feature x sample expression matrix for heatmaps.
#' @param annotation_col Optional pheatmap column-annotation data.frame.
#' @param plots Logical: emit gseaplot2 PNGs + core-gene CSVs (default TRUE).
#' @param heatmaps Logical: emit per-pathway expression heatmaps (default FALSE).
#' @param sig_cutoff Effective adjusted-p cutoff selecting which pathways get
#'   artifacts (the configured GSEA cutoff; default 0.05).
#' @param max_heatmap_genes Cap on genes drawn per heatmap (guards huge sets).
#' @param ranked Optional named ranking vector the unit was scored on; defaults
#'   to `gsea_result@geneList`.
#' @param gene_sets Optional named list of gene sets the unit was scored on;
#'   defaults to `gsea_result@geneSets`.
#' @noRd
save_gsea_per_pathway_artifacts <- function(gsea_result, res_df, output_dir,
                                            gene_context = NULL, expr_mat = NULL,
                                            annotation_col = NULL,
                                            plots = TRUE, heatmaps = FALSE,
                                            sig_cutoff = 0.05,
                                            max_heatmap_genes = 500,
                                            ranked = NULL, gene_sets = NULL) {

    if (is.null(output_dir)) return(invisible(NULL))
    if (is.null(ranked) && !is.null(gsea_result)) ranked <- gsea_result@geneList
    if (is.null(gene_sets) && !is.null(gsea_result)) gene_sets <- gsea_result@geneSets
    if (is.null(ranked)) return(invisible(NULL))

    sig_rows <- .gsea_significant_rows(res_df, sig_cutoff)
    if (nrow(sig_rows) == 0) return(invisible(NULL))

    # Directories (create only those we will populate). The core_genes CSV
    # directory is created only when `plots` is on — heatmaps never write CSVs.
    plots_dir <- file.path(output_dir, "plots")
    excel_dir <- file.path(output_dir, "core_genes")
    hm_all_dir  <- file.path(output_dir, "heatmaps_all_genes")
    hm_core_dir <- file.path(output_dir, "heatmaps_core_genes")
    if (isTRUE(plots)) {
        dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
        dir.create(excel_dir, recursive = TRUE, showWarnings = FALSE)
    }
    do_heatmaps <- isTRUE(heatmaps) && !is.null(expr_mat)
    if (do_heatmaps) {
        expr_mat <- as.matrix(expr_mat)
        dir.create(hm_all_dir,  recursive = TRUE, showWarnings = FALSE)
        dir.create(hm_core_dir, recursive = TRUE, showWarnings = FALSE)
    }

    has_enrichplot <- requireNamespace("enrichplot", quietly = TRUE)
    ctx_key <- if (!is.null(gene_context) && ncol(gene_context) > 0) {
        names(gene_context)[1]
    } else NULL
    gene_list <- ranked  # full ranked vector (gene -> value)

    # Match the pathway's genes to expression rows on the `Gene:`-normalized key
    # (DE/pathway IDs may have the prefix stripped while expr rownames retain it —
    # see the ID-normalization note in mod_rnaseq_pathway). Select by POSITION so
    # the matrix keeps its original rownames for the plot. Ambiguity guard: keys
    # shared by >1 expr row (e.g. both "Gene:X" and "X") are EXCLUDED from heatmaps
    # so an ambiguous gene is never plotted from an arbitrary row.
    expr_keys <- sub("^Gene:", "", rownames(expr_mat))
    ambig_keys <- unique(expr_keys[duplicated(expr_keys)])
    if (length(ambig_keys) > 0) {
        warning("pathway heatmaps: ", length(ambig_keys), " ambiguous gene ID(s) ",
                "after Gene: normalization (e.g. ",
                paste(utils::head(ambig_keys, 5L), collapse = ", "),
                "); excluded from heatmaps.")
    }

    # Helper: write one expression heatmap for a gene set (fail-soft).
    write_pathway_heatmap <- function(genes, out_png, title) {
        want <- setdiff(sub("^Gene:", "", genes), ambig_keys)  # drop ambiguous
        sel  <- which(expr_keys %in% want)
        if (length(sel) < 2) return(invisible(NULL))  # need >=2 rows to cluster
        if (length(sel) > max_heatmap_genes) sel <- sel[seq_len(max_heatmap_genes)]
        tryCatch({
            hm <- plot_heatmap_core(
                expr_mat[sel, , drop = FALSE],
                annotation_col = annotation_col,
                title          = title,
                scale_rows     = TRUE,
                silent         = TRUE
            )
            save_heatmap_to_file(hm, out_png)
        }, error = function(e) {
            message("      pathway heatmap failed for ", title, ": ", e$message)
        })
    }

    for (i in seq_len(nrow(sig_rows))) {
        pathway_id <- sig_rows$ID[i]
        safe_id    <- gsub("[^a-zA-Z0-9_.-]", "_", pathway_id)  # safe file name
        pw_title   <- sig_rows$Description[i]

        # --- GSEA plot (enrichplot::gseaplot2) ---
        if (isTRUE(plots) && has_enrichplot && !is.null(gsea_result)) {
            tryCatch({
                plot_file <- file.path(plots_dir, paste0(safe_id, ".png"))
                png(plot_file, width = 800, height = 640, res = 120)
                # §23 L: enlarge the middle hit-tick band (default rel_heights
                # c(1.5, .5, 1)); NES / running-ES / ranking / hit positions /
                # ranked metric are unchanged — layout only.
                print(enrichplot::gseaplot2(gsea_result, geneSetID = pathway_id,
                                            title = pw_title,
                                            rel_heights = c(1.5, 1.1, 1)))
                dev.off()
            }, error = function(e) {
                tryCatch(dev.off(), error = function(e2) NULL)
                message("      gseaplot2 failed for ", pathway_id, ": ", e$message)
            })
        }

        # Leading-edge (core) genes for this pathway.
        core_genes_str <- sig_rows$core_enrichment[i]
        core_genes <- if (is.null(core_genes_str) || is.na(core_genes_str) ||
                          !nzchar(core_genes_str)) {
            character(0)
        } else {
            g <- trimws(strsplit(core_genes_str, "/", fixed = TRUE)[[1]])
            g[nzchar(g)]
        }

        # --- Core-gene CSV (rich when gene_context supplied) ---
        # Written only when per-pathway artifacts are enabled (`plots`); heatmaps
        # alone never write these tables.
        if (isTRUE(plots) && length(core_genes) > 0) {
            tryCatch({
                if (!is.null(ctx_key)) {
                    idx <- match(core_genes, gene_context[[ctx_key]])
                    core_df <- gene_context[idx, , drop = FALSE]
                    core_df$rank_value <- as.numeric(gene_list[core_genes])
                    # Keep genes with no context row but record their id/rank.
                    core_df[[ctx_key]] <- core_genes
                } else {
                    core_df <- data.frame(
                        gene       = core_genes,
                        rank_value = as.numeric(gene_list[core_genes]),
                        stringsAsFactors = FALSE
                    )
                }
                write.csv(core_df, file = file.path(excel_dir, paste0(safe_id, ".csv")),
                          row.names = FALSE)
            }, error = function(e) {
                message("      Core genes CSV failed for ", pathway_id, ": ", e$message)
            })
        }

        # --- Per-pathway expression heatmaps (all genes + core genes) ---
        if (do_heatmaps) {
            all_genes <- tryCatch(as.character(gene_sets[[pathway_id]]),
                                  error = function(e) character(0))
            write_pathway_heatmap(all_genes, file.path(hm_all_dir, paste0(safe_id, ".png")),
                                  paste0(pw_title, " (all genes)"))
            if (length(core_genes) > 0) {
                write_pathway_heatmap(core_genes, file.path(hm_core_dir, paste0(safe_id, ".png")),
                                      paste0(pw_title, " (leading edge)"))
            }
        }
    }

    invisible(NULL)
}

#' Plot a GSEA ridgeplot (per-pathway distribution of gene ranking values)
#'
#' Faithful, robust adaptation of the legacy `ridgeplot_edited()`. For the top
#' `show_category` pathways of a GSEA result, draws ridgeline densities of the
#' per-gene ranking values (the leading-edge / core genes' values from the
#' gseaResult's geneList), filled by `-log10(p.adjust)`, ordered by NES. Writes
#' a PNG and a CSV of the underlying data next to it.
#'
#' Pure plotting — no enrichment computation, no RNG (deterministic given the
#' result), and safe to call only in the serial output stage (never in a
#' worker). Fail-soft: on any missing dependency, empty/invalid result, or
#' plotting error it emits a warning and returns NULL without stopping the
#' pipeline.
#'
#' @param gsea_result A clusterProfiler `gseaResult` S4 object.
#' @param out_dir Output directory (the unit's `ridgeplot/` folder). Writes
#'   `plot.png` and `data.csv` here.
#' @param show_category Max pathways to show (reuses `max_terms_in_dotplot`).
#' @param fill Fill column: "p.adjust" (default), "pvalue", or "qvalue".
#' @param x_axis_title X-axis label. When `values_for_x_axis` is supplied this is
#'   the fold-change label ("log2 Fold Change"), NOT the GSEA ranking metric.
#' @param core_enrichment When TRUE (default, legacy `ridgeplot_edited`) the
#'   density uses only each pathway's leading-edge/core genes and writes
#'   `plot.png`/`data.csv`. When FALSE (legacy `ridgeplot_edited1(core=FALSE)`)
#'   it uses every ranked gene in the pathway and writes
#'   `plot_all_genes.png`/`data_all_genes.csv`.
#' @param values_for_x_axis Optional named numeric vector (gene -> value) used for
#'   the ridge X-axis INSTEAD of the gseaResult's `geneList` — the legacy FC hack
#'   (`ridgeplot_edited(values_for_x_axis = ranked_genes_by_fc)`), so a
#'   p-value-ranked GSEA still shows FOLD CHANGE on X (§17 D1). NULL (default)
#'   falls back to `x@geneList`. Does NOT change the GSEA result, the pathway gene
#'   sets, the ordering, or any biology — only which per-gene value is plotted.
#' @return Invisibly the PNG path if written, else NULL.
#' @noRd
plot_gsea_ridgeplot <- function(gsea_result, out_dir, show_category = 20,
                                fill = "p.adjust", x_axis_title = "ranking value",
                                core_enrichment = TRUE, values_for_x_axis = NULL) {
    if (!requireNamespace("ggridges", quietly = TRUE)) {
        warning("ggridges not installed; skipping GSEA ridgeplot: ", out_dir)
        return(invisible(NULL))
    }

    valid <- tryCatch(
        !is.null(gsea_result) && methods::is(gsea_result, "gseaResult") &&
            nrow(gsea_result@result) > 0,
        error = function(e) FALSE
    )
    if (!isTRUE(valid)) {
        warning("GSEA ridgeplot skipped (empty/invalid result): ", out_dir)
        return(invisible(NULL))
    }
    # Two legacy variants (ridgeplot_edited1 with core_enrichment T/F): the
    # leading-edge ridgeplot uses only each pathway's core genes; the "all genes"
    # variant uses every ranked gene in the pathway. Distinct short filenames so
    # both live side-by-side in the same ridgeplot/ dir.
    if (isTRUE(core_enrichment)) {
        out_file  <- file.path(out_dir, "plot.png")
        data_file <- file.path(out_dir, "data.csv")
    } else {
        out_file  <- file.path(out_dir, "plot_all_genes.png")
        data_file <- file.path(out_dir, "data_all_genes.csv")
    }

    out <- tryCatch({
        x <- gsea_result
        if (fill == "qvalue") fill <- "qvalues"
        if (!fill %in% colnames(x@result)) fill <- "p.adjust"

        n   <- min(show_category, nrow(x@result))
        rdf <- x@result[seq_len(n), , drop = FALSE]

        # Per-pathway gene sets: leading-edge (core_enrichment column) or, for the
        # all-genes variant, the pathway's full ranked membership (@geneSets).
        if (isTRUE(core_enrichment)) {
            gs2id <- strsplit(as.character(rdf$core_enrichment), "/", fixed = TRUE)
        } else {
            gs2id <- x@geneSets[as.character(rdf$ID)]
        }
        names(gs2id) <- rdf$ID

        # Ridge X-axis values: the FOLD-CHANGE vector when supplied (legacy hack,
        # §17 D1), else the gseaResult ranking vector. This changes ONLY which
        # per-gene value is plotted — the pathway gene sets (gs2id), the keep/NA
        # filter, ordering (by NES) and all biology are untouched.
        genes2values <- if (!is.null(values_for_x_axis)) values_for_x_axis else x@geneList
        gs2val <- lapply(gs2id, function(g) {
            v <- genes2values[g]; v[!is.na(v)]
        })
        keep   <- vapply(gs2val, length, integer(1)) > 0
        gs2val <- gs2val[keep]
        rdf    <- rdf[keep, , drop = FALSE]
        if (nrow(rdf) < 1) stop("no ranking values for any pathway's core genes")

        len <- vapply(gs2val, length, integer(1))
        ord <- order(rdf$NES, decreasing = FALSE)

        df <- data.frame(
            category = rep(rdf$Description, times = len),
            fillval  = rep(-log10(rdf[[fill]]), times = len),
            value    = unlist(gs2val, use.names = FALSE),
            stringsAsFactors = FALSE
        )
        df$category <- factor(df$category, levels = rdf$Description[ord])

        dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
        # Underlying-data CSV (legacy parity).
        utils::write.csv(df, file = data_file, row.names = FALSE)

        fill_lab <- paste0("-log10(", fill, ")")
        # §23 K: more vertical separation per term — reduce ridge overlap (scale)
        # and add y-axis expansion, then size the canvas dynamically so every term
        # gets a comfortable band. Genes / FC / selection / ranking are unchanged.
        n_cat <- max(1L, nlevels(df$category))
        p <- ggplot2::ggplot(df, ggplot2::aes(x = value, y = category, fill = fillval)) +
            ggridges::geom_density_ridges(scale = 0.9, rel_min_height = 0.01) +
            ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = c(0.4, 1.2))) +
            ggplot2::scale_fill_continuous(low = "blue", high = "red", name = fill_lab) +
            ggplot2::labs(x = x_axis_title, y = NULL) +
            ggplot2::theme_minimal(base_size = 12) +
            ggplot2::theme(axis.text.y = ggplot2::element_text(size = 11))

        ggplot2::ggsave(out_file, p, width = 8,
                        height = max(6, 0.6 * n_cat + 2), dpi = 150,
                        limitsize = FALSE)
        out_file
    }, error = function(e) {
        warning("GSEA ridgeplot failed for ", out_dir, ": ", conditionMessage(e))
        NULL
    })
    invisible(out)
}

# ==============================================================================
# CLUSTER-BASED ORA (Phase 2 — enrichment migration)
# ==============================================================================
# Reproduces the legacy Clusters_Enrichment_Test() behavior:
#   - per-cluster enricher() with minGSSize=0, maxGSSize=10000, qvalueCutoff=1
#   - merge_result() into compareClusterResult
#   - GO simplify (cutoff=0.7, by="p.adjust", select_fun=min)
#   - process_enrichment_table() with fold enrichment
#   - enrichplot::dotplot() on the merged result

#' Run cluster-based ORA for a single database
#'
#' Reproduces legacy Clusters_Enrichment_Test() behavior exactly.
#'
#' @param clusters Named vector: gene IDs as names, cluster labels as values.
#' @param TERM2GENE Two-column data.frame (term ID, gene ID).
#' @param TERM2NAME Two-column data.frame (term ID, term name).
#' @param type "KEGG" or "GO". Controls simplify and @fun slot.
#' @param pvalueCutoff Adjusted p-value cutoff for filtering (default 0.05).
#' @param pAdjustMethod P-value adjustment method (default "fdr").
#' @param outDir ORA unit directory to write into (results.csv / dotplot.pdf /
#'   simplify.csv). NULL skips file writing.
#' @param maxCategory Max categories to show in dotplot (default 1000).
#' @return List of 4 elements (matching legacy):
#'   [[1]] allRes (compareClusterResult or NULL),
#'   [[2]] allRes_simplify (compareClusterResult or NULL, GO only),
#'   [[3]] enrichment_table (data.frame or NULL),
#'   [[4]] enrichment_table_simplify (data.frame or NULL, GO only).
#'   Returns list() if no clusters have significant enrichment.
#' @export
run_cluster_ora <- function(clusters,
                            TERM2GENE,
                            TERM2NAME,
                            type = "KEGG",
                            pvalueCutoff = 0.05,
                            pAdjustMethod = "fdr",
                            outDir = NULL,
                            maxCategory = 1000,
                            orgdb = NULL,
                            ont = NULL) {

    # Thin wrapper: pure compute (parallel-safe) + serial file I/O. Kept for
    # backward compatibility and direct callers/tests. The module orchestration
    # calls run_cluster_ora_compute() and write_cluster_ora_outputs() separately
    # so compute can run inside parallel workers while I/O stays serial. GO simplify
    # is always applied for GO results (see run_cluster_ora_compute()).
    res <- run_cluster_ora_compute(
        clusters      = clusters,
        TERM2GENE     = TERM2GENE,
        TERM2NAME     = TERM2NAME,
        type          = type,
        pvalueCutoff  = pvalueCutoff,
        pAdjustMethod = pAdjustMethod,
        orgdb         = orgdb,
        ont           = ont
    )
    if (length(res) == 0) return(list())
    if (!is.null(outDir)) {
        write_cluster_ora_outputs(res, unit_dir = outDir,
                                  type = type, maxCategory = maxCategory)
    }
    res
}

# Per-process cache of GO semantic-similarity data, keyed by ontology. The Wang
# measure (legacy simplify default) derives term similarity from the GO DAG in
# GO.db and needs NO organism OrgDb, so one semData per ontology (BP/MF/CC) is
# reused across all ORA jobs in a process instead of being rebuilt each call
# (godata() is slow). In multisession workers each process keeps its own cache.
.enrich_semdata_cache <- new.env(parent = emptyenv())

#' Build (and cache) GO Wang semantic-similarity data for an ontology — offline
#'
#' Reproduces the legacy `simplify()` dependency: `GOSemSim::godata(ont=...)`
#' over `GO.db` only, with no OrgDb and no network. Returns NULL (never errors)
#' when GO.db / GOSemSim are unavailable so callers can skip-and-warn.
#'
#' @param ont GO ontology: "BP", "MF", or "CC" (NULL -> "BP").
#' @return A `GOSemSimDATA` object, or NULL if it could not be built.
#' @noRd
.go_semdata <- function(ont) {
    key <- as.character(ont %||% "BP")
    cached <- .enrich_semdata_cache[[key]]
    if (!is.null(cached)) return(cached)
    if (!requireNamespace("GOSemSim", quietly = TRUE) ||
        !requireNamespace("GO.db", quietly = TRUE)) {
        return(NULL)
    }
    sem <- tryCatch(
        # computeIC = FALSE: Wang similarity uses only the GO DAG (GO.db) and needs
        # NO information content, whereas IC requires an organism OrgDb. GOSemSim
        # (>= 2.x, incl. the locked 2.36.0) defaults computeIC = TRUE, so godata(ont=)
        # alone errors offline — silently disabling the "mandatory" GO simplify via
        # this tryCatch. Passing computeIC = FALSE makes offline Wang simplify work.
        GOSemSim::godata(ont = key, computeIC = FALSE),   # Wang: GO DAG from GO.db, no OrgDb
        error = function(e) {
            message("    GOSemSim::godata(ont=", key, ") failed: ", e$message)
            NULL
        }
    )
    if (!is.null(sem)) .enrich_semdata_cache[[key]] <- sem
    sem
}

#' Cluster ORA — pure computation (no file I/O), parallel-worker-safe
#'
#' The compute half of run_cluster_ora(): per-cluster `enricher()`, merge into a
#' compareClusterResult, fold-enrichment processing, and the optional (gated) GO
#' simplify. Writes no files, draws no plots — safe to run inside future workers.
#' `enricher()` is deterministic (hypergeometric, no RNG), so results are
#' identical regardless of worker count.
#'
#' @param clusters Named vector: gene IDs as names, cluster labels as values.
#' @param TERM2GENE Two-column data.frame (term ID, gene ID).
#' @param TERM2NAME Two-column data.frame (term ID, term name).
#' @param type "KEGG" or "GO". For "GO", redundant terms are ALWAYS simplified
#'   (mandatory; not configurable). For "KEGG" no simplification is applied.
#' @param pvalueCutoff Adjusted p-value cutoff for filtering (default 0.05).
#' @param pAdjustMethod P-value adjustment method (default "fdr").
#' @param orgdb Reserved for future IC-based similarity measures (which require an
#'   organism OrgDb). Not used by the default Wang simplify. (or NULL).
#' @param ont GO ontology ("BP"/"MF"/"CC") for simplify semData (or NULL).
#' @return List of 4 elements (matching legacy):
#'   [[1]] allRes (compareClusterResult or NULL),
#'   [[2]] allRes_simplify (compareClusterResult or NULL, GO only),
#'   [[3]] enrichment_table (data.frame or NULL),
#'   [[4]] enrichment_table_simplify (data.frame or NULL, GO only).
#'   Returns list() if no clusters have significant enrichment.
#' @noRd
run_cluster_ora_compute <- function(clusters,
                                    TERM2GENE,
                                    TERM2NAME,
                                    type = "KEGG",
                                    pvalueCutoff = 0.05,
                                    pAdjustMethod = "fdr",
                                    orgdb = NULL,
                                    ont = NULL) {

    if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
        warning("clusterProfiler required for cluster ORA. ",
                "Install with: BiocManager::install('clusterProfiler')")
        return(list())
    }

    # ------------------------------------------------------------------
    # Input validation: clusters must be a named atomic vector
    # ------------------------------------------------------------------
    if (!is.atomic(clusters) || is.null(names(clusters))) {
        warning("run_cluster_ora(): clusters must be a named atomic vector ",
                "(gene IDs as names, cluster labels as values). Got: ",
                class(clusters)[1])
        return(list())
    }
    # Remove entries with NA names or NA labels
    valid <- !is.na(names(clusters)) & nzchar(names(clusters)) & !is.na(clusters)
    if (sum(valid) == 0) {
        warning("run_cluster_ora(): no valid gene-cluster assignments after cleaning")
        return(list())
    }
    clusters <- clusters[valid]

    # Per-cluster enrichment
    # Legacy: sort(unique(clusters)). Preserve numeric sort for integer labels,
    # alphabetic sort for character labels.
    allRes0 <- list()
    genes_having_pathway <- unique(TERM2GENE[, 2])
    cluster_labels <- sort(unique(clusters))

    for (cluster_name in cluster_labels) {
        genes_in_cluster <- names(clusters[clusters == cluster_name])
        Genes <- intersect(genes_in_cluster, genes_having_pathway)

        if (length(Genes) == 0) next

        res <- tryCatch({
            clusterProfiler::enricher(
                Genes,
                TERM2GENE     = TERM2GENE,
                TERM2NAME     = TERM2NAME,
                minGSSize     = 0,
                maxGSSize     = 10000,
                pAdjustMethod = pAdjustMethod,
                pvalueCutoff  = pvalueCutoff,
                qvalueCutoff  = 1
            )
        }, error = function(e) {
            message("    enricher() failed for cluster ", cluster_name, ": ", e$message)
            NULL
        })

        if (!is.null(res) &&
            nrow(res@result) > 0 &&
            nrow(res@result[res@result$p.adjust < pvalueCutoff, , drop = FALSE]) > 0) {
            allRes0[[as.character(cluster_name)]] <- res
        }
    }

    if (length(allRes0) == 0) {
        return(list())
    }

    # Merge per-cluster results into a compareClusterResult
    allRes <- clusterProfiler::merge_result(enrichResultList = allRes0)

    # Process the enrichment table (fold enrichment, expanded ratios)
    enrichment_table <- process_enrichment_table(allRes@compareClusterResult)

    # Set @fun slot for enrichplot/simplify dispatch (legacy does this before CSV write)
    # enricher() sets @fun = "enricher" but simplify() and dotplot() dispatch
    # differently for enrichGO/enrichKEGG
    if (type == "GO") {
        allRes@fun <- "enrichGO"
    } else {
        allRes@fun <- "enrichKEGG"
    }

    # GO simplify — legacy-equivalent, fully offline.
    # GO simplify is MANDATORY for GO results (not configurable). The ORA above
    # (enricher over local TERM2GENE/TERM2NAME) always produces the UNSIMPLIFIED GO
    # result; simplify() then collapses redundant GO terms with the DEFAULT Wang
    # measure, whose semantic similarity is derived from the GO DAG in GO.db —
    # organism-agnostic, needing NO OrgDb (exactly what the legacy
    # Clusters_Enrichment_Test() did: a bare simplify(allRes, cutoff=0.7, ...)).
    # KEGG (type != "GO") is never simplified. The `orgdb` argument is retained
    # ONLY for future IC-based measures (Resnik/Lin/Jiang/Rel), which additionally
    # need an organism OrgDb; it is not used for the Wang default. Fail-soft: on
    # any missing package / failure, warn and keep the unsimplified result — the
    # pipeline never fails.
    allRes_simplify <- NULL
    enrichment_table_simplify <- NULL

    if (type == "GO") {
        sem_data <- .go_semdata(ont)
        if (is.null(sem_data)) {
            warning("GO simplify could not run: GO.db/GOSemSim are not installed. ",
                    "Retaining the unsimplified GO ORA result.")
        } else {
            allRes_simplify <- tryCatch({
                clusterProfiler::simplify(
                    allRes,
                    cutoff     = 0.7,
                    by         = "p.adjust",
                    select_fun = min,
                    measure    = "Wang",
                    semData    = sem_data
                )
            }, error = function(e) {
                message("    simplify() failed: ", e$message)
                NULL
            })
            if (!is.null(allRes_simplify)) {
                enrichment_table_simplify <- process_enrichment_table(
                    allRes_simplify@compareClusterResult
                )
            }
        }
    }

    list(allRes, allRes_simplify, enrichment_table, enrichment_table_simplify)
}

# ==============================================================================
# ENRICHMENT SUMMARY BAR PLOTS (§18 D18.1) — the canonical static summary figure,
# replacing the old ORA enrichplot dotplot. These pipeline builders MIRROR the
# bdika Shiny builders (functions_shiny.R plot_ora_enrichment_bar /
# plot_gsea_enrichment_bar) exactly: same plot type, metric, axes, colour and
# annotation, so the static figure and the interactive figure are the SAME
# biological visualization. The pipeline writes two static versions per unit —
# Top 20 (by adjusted p) and Full (all significant terms) — while Shiny offers a
# Top 20/50/All viewing control over the identical design. Kept self-contained
# (no cross-repo sourcing); nothing here recomputes biology — every value is read
# from the enrichment table verbatim.
# ==============================================================================

ENRICH_BAR_TOP_N        <- 20L    # top-N by adjusted p for the Top-20 static file
ENRICH_BAR_ANNOT_SIZE   <- 4.4    # bar-end annotation text size (matches Shiny)
ENRICH_BAR_EXPAND       <- 0.42   # axis headroom so annotations never clip
ENRICH_BAR_TERM_CHARS   <- 60L    # y-axis term-label truncation (matches Shiny)
ENRICH_BAR_AXIS_TEXT    <- 13L    # enlarged y-axis term labels (matches Shiny)

#' DISPLAY-ONLY -log10(FDR) for the bar fill (§18 D18.1). The biological
#' `p.adjust` is never modified — this only produces a colour value. Zero /
#' underflowed FDRs are floored at the smallest POSITIVE adjusted p actually
#' present (so the scale stays on the data's own range instead of exploding);
#' non-finite input is treated as p = 1. Mirrors Shiny `.enrich_nlp`.
#' @noRd
.enrich_bar_nlp <- function(padj) {
    p <- suppressWarnings(as.numeric(padj))
    p[!is.finite(p)] <- 1
    pos <- p[p > 0]
    eps <- if (length(pos)) max(min(pos), 1e-300) else 1e-300
    -log10(pmax(p, eps))
}

#' Upper colour limit for a -log10(FDR) fill: the 98th percentile, so one
#' hyper-significant term cannot flatten the whole scale (used with
#' `oob = scales::squish`). Mirrors Shiny `.enrich_nlp_limits`.
#' @noRd
.enrich_bar_nlp_limits <- function(nlp, q = 0.98) {
    nlp <- nlp[is.finite(nlp)]
    if (!length(nlp)) return(c(0, 1))
    hi <- suppressWarnings(stats::quantile(nlp, q, na.rm = TRUE, names = FALSE))
    if (!is.finite(hi) || hi <= 0) hi <- max(c(nlp, 1))
    c(0, hi)
}

#' Truncated, unique y-axis term labels. Mirrors Shiny `.enrich_term_labels`.
#' @noRd
.enrich_bar_term_labels <- function(x, chars = ENRICH_BAR_TERM_CHARS) {
    make.unique(substr(as.character(x), 1, chars))
}

#' Shared theme for the enrichment bar plots — minimal base + enlarged y-axis
#' term labels. Mirrors Shiny `.enrich_plot_theme`.
#' @noRd
.enrich_bar_theme <- function(base_size = 12) {
    ggplot2::theme_minimal(base_size = base_size) +
        ggplot2::theme(axis.text.y = ggplot2::element_text(size = ENRICH_BAR_AXIS_TEXT),
                       panel.grid.major.y = ggplot2::element_blank())
}

#' Pixel-free dynamic height (inches) for a bar plot of `n` terms — so the Full
#' figure grows tall enough that every term label stays readable rather than
#' being crushed into a fixed canvas (the pipeline analogue of Shiny's dynamic
#' resize). ~0.22 in/term, clamped to a sane range.
#' @noRd
.enrich_bar_height_in <- function(n) {
    max(4, min(80, 0.22 * max(as.integer(n), 1L) + 1.6))
}

#' ORA enrichment bar plot (§23 B) — horizontal bars, the canonical summary.
#' X = gene Count, fill = display-only -log10(FDR), bar annotation
#' "<count>/<term size> · FE <fold>". SELECTION is the top-N terms by adjusted
#' p-value (most significant); the SELECTED terms are then DISPLAYED ordered by
#' Count DESCENDING (highest Count at the top) — selection and display order are
#' intentionally different. Operates on a `process_enrichment_table()` output
#' (columns Description, Count, p.adjust, BgRatio/in_term, Fold_enrichment).
#' Mirrors Shiny `plot_ora_enrichment_bar`.
#' @noRd
plot_ora_enrichment_bar <- function(df, max_terms = ENRICH_BAR_TOP_N) {
    # (1) SELECT top-N by FDR ascending
    d <- df[order(suppressWarnings(as.numeric(df$p.adjust))), , drop = FALSE]
    d <- utils::head(d, max_terms)
    d$.count <- suppressWarnings(as.numeric(d$Count))
    # (2) DISPLAY order = Count descending (tie-break FDR asc, then Description)
    d <- d[order(-d$.count, suppressWarnings(as.numeric(d$p.adjust)),
                 as.character(d$Description)), , drop = FALSE]
    d$.nlp   <- .enrich_bar_nlp(d$p.adjust)
    # term size = BgRatio numerator ("29/9087" -> 29), fallback to in_term
    tsz <- if (!is.null(d$BgRatio)) {
        n <- suppressWarnings(as.integer(sub("/.*$", "", as.character(d$BgRatio))))
        if (any(!is.na(n))) n else suppressWarnings(as.integer(d$in_term))
    } else suppressWarnings(as.integer(d$in_term))
    fe <- suppressWarnings(as.numeric(
        if (!is.null(d$FoldEnrichment)) d$FoldEnrichment else d$Fold_enrichment))
    d$.ann <- ifelse(
        is.na(tsz),
        ifelse(is.na(fe), format(d$.count),
               sprintf("%s · FE %.1f", format(d$.count), fe)),
        ifelse(is.na(fe), sprintf("%s/%s", format(d$.count), tsz),
               sprintf("%s/%s · FE %.1f", format(d$.count), tsz, fe)))
    d$.lab <- .enrich_bar_term_labels(d$Description)
    d$.lab <- factor(d$.lab, levels = rev(d$.lab))   # most significant on top
    lim <- .enrich_bar_nlp_limits(d$.nlp)
    ggplot2::ggplot(d, ggplot2::aes(x = .data$.count, y = .data$.lab,
                                    fill = .data$.nlp)) +
        ggplot2::geom_col(width = 0.72) +
        ggplot2::geom_text(ggplot2::aes(label = .data$.ann), hjust = -0.06,
                           size = ENRICH_BAR_ANNOT_SIZE, colour = "grey25") +
        ggplot2::scale_fill_viridis_c(name = "-log10(adj p)", option = "D",
                                      limits = lim, oob = scales::squish) +
        ggplot2::scale_x_continuous(
            expand = ggplot2::expansion(mult = c(0, ENRICH_BAR_EXPAND))) +
        ggplot2::labs(x = "Gene count", y = NULL) +
        .enrich_bar_theme()
}

#' GSEA enrichment bar plot (§18 D18.1) — same bar-plot language as ORA. X =
#' SIGNED NES (positive/negative enrichment stay distinguishable) with a zero
#' reference line; fill = display-only -log10(FDR) on its OWN limits; annotation
#' "<set size> genes · LE <n>". Operates on a GSEA result data.frame (columns
#' Description/pathway, NES, setSize, p.adjust/padj, core_enrichment). Mirrors
#' Shiny `plot_gsea_enrichment_bar`; leading-edge count read from the stored
#' `core_enrichment` string (never recomputed).
#' @noRd
plot_gsea_enrichment_bar <- function(df, max_terms = ENRICH_BAR_TOP_N) {
    padj <- if (!is.null(df$p.adjust)) df$p.adjust else df$padj
    nes  <- suppressWarnings(as.numeric(df$NES))
    # (1) SELECT top-N by FDR ascending (tie-break |NES| desc) — selection unchanged.
    o <- order(suppressWarnings(as.numeric(padj)), -abs(nes))
    d <- df[o, , drop = FALSE]
    d <- utils::head(d, max_terms)
    # (2) DISPLAY order = SIGNED NES descending (§D25.1) — the bar X axis is signed
    # NES, so ordering the SELECTED pathways by signed NES gives the most natural,
    # interpretable arrangement (highest +NES at top → lowest −NES at bottom).
    # Selection and display order are intentionally different; selection stays FDR.
    # NOT setSize/gene count. Tie-break: FDR asc, then Description.
    .nesd <- suppressWarnings(as.numeric(d$NES))
    d <- d[order(-.nesd, suppressWarnings(as.numeric(
        if (!is.null(d$p.adjust)) d$p.adjust else d$padj)),
        as.character(if (!is.null(d$Description)) d$Description else d$pathway)),
        , drop = FALSE]
    d$.nes <- suppressWarnings(as.numeric(d$NES))
    d$.nlp <- .enrich_bar_nlp(if (!is.null(d$p.adjust)) d$p.adjust else d$padj)
    le <- if (!is.null(d$core_enrichment)) {
        vapply(strsplit(as.character(d$core_enrichment), "/", fixed = TRUE),
               function(x) sum(!is.na(x) & nzchar(x)), integer(1))
    } else rep(NA_integer_, nrow(d))
    d$.ann <- ifelse(is.na(le) | le == 0L, sprintf("%s genes", d$setSize),
                     sprintf("%s genes · LE %d", d$setSize, le))
    lab_src <- if (!is.null(d$Description)) d$Description else d$pathway
    d$.lab <- .enrich_bar_term_labels(lab_src)
    d$.lab <- factor(d$.lab, levels = rev(d$.lab))   # highest signed NES on top
    lim <- .enrich_bar_nlp_limits(d$.nlp)
    ggplot2::ggplot(d, ggplot2::aes(x = .data$.nes, y = .data$.lab,
                                    fill = .data$.nlp)) +
        ggplot2::geom_col(width = 0.72) +
        ggplot2::geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.4) +
        ggplot2::geom_text(ggplot2::aes(label = .data$.ann,
                                        hjust = ifelse(.data$.nes >= 0, -0.06, 1.06)),
                           size = ENRICH_BAR_ANNOT_SIZE, colour = "grey25") +
        ggplot2::scale_fill_viridis_c(name = "-log10(adj p)", option = "D",
                                      limits = lim, oob = scales::squish) +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(
            mult = c(ENRICH_BAR_EXPAND, ENRICH_BAR_EXPAND))) +
        ggplot2::labs(x = "NES", y = NULL) +
        .enrich_bar_theme()
}

#' Write the Top-20 + Full pair of enrichment bar plots for a unit (§18 D18.1).
#' `builder` is plot_ora_enrichment_bar or plot_gsea_enrichment_bar; `df` is the
#' already-significant table for the unit. Fail-soft: a plotting error for one
#' file never aborts the pipeline. Writes `enrichment_bar_top20.pdf` (top 20 by
#' adj p) and `enrichment_bar_full.pdf` (all rows in `df`). No-op on empty df.
#' @noRd
write_enrichment_bar_pair <- function(df, unit_dir, builder, prefix = "enrichment_bar") {
    if (is.null(df) || nrow(df) == 0 || is.null(unit_dir)) return(invisible(NULL))
    dir.create(unit_dir, recursive = TRUE, showWarnings = FALSE)
    n_full <- nrow(df)
    specs <- list(
        list(file = paste0(prefix, "_top20.pdf"),
             n = min(ENRICH_BAR_TOP_N, n_full)),
        list(file = paste0(prefix, "_full.pdf"), n = n_full))
    for (s in specs) {
        tryCatch({
            p <- builder(df, max_terms = s$n)
            ggplot2::ggsave(
                filename = file.path(unit_dir, s$file), plot = p,
                device = "pdf", width = 11,
                height = .enrich_bar_height_in(s$n), limitsize = FALSE)
        }, error = function(e) {
            message("    Enrichment bar (", s$file, ") failed: ", e$message)
        })
    }
    invisible(NULL)
}

#' Write cluster ORA outputs to disk (serial, deterministic — never in a worker)
#'
#' The I/O half of run_cluster_ora(): writes the enrichment table, the optional
#' simplify table, and the enrichment summary bar plots into the ORA unit
#' directory, plus (optionally) the shared-gene heatmaps under
#' `unit_dir/shared_genes/`. Split out so it can run in the serial assembly step
#' while compute is parallelized. Filenames are short and fixed — the analysis
#' context (db / collection / round) is in the unit directory path (see
#' ora_unit_dir()).
#'
#' @param ora_result The 4-element list returned by run_cluster_ora_compute().
#' @param unit_dir The ORA unit directory (from ora_unit_dir()).
#' @param type "KEGG" or "GO".
#' @param maxCategory Legacy dotplot category cap; retained for signature
#'   compatibility (the canonical summary is now the bar plot; §18 D18.1).
#' @param dotplot Logical; when TRUE write the ORA enrichment bar plots
#'   (`enrichment_bar_top20.pdf` + `enrichment_bar_full.pdf`) — the config
#'   `plots.dotplot` toggle (controls the static enrichment summary figures for
#'   ORA and GSEA alike). Default TRUE.
#' @param shared_genes Logical; when TRUE also emit the legacy ORA shared-gene
#'   heatmaps (gene<->term / term<->term) via plot_ora_shared_genes(). Additive
#'   and fail-soft; default FALSE (callers pass the config toggle).
#' @return Invisibly NULL (called for its file-writing side effects).
#' @noRd
write_cluster_ora_outputs <- function(ora_result, unit_dir,
                                      type = "KEGG", maxCategory = 1000,
                                      dotplot = TRUE,
                                      shared_genes = FALSE) {
    if (length(ora_result) == 0 || is.null(unit_dir)) return(invisible(NULL))

    allRes                    <- ora_result[[1]]
    enrichment_table          <- ora_result[[3]]
    enrichment_table_simplify <- ora_result[[4]]

    dir.create(unit_dir, recursive = TRUE, showWarnings = FALSE)

    # Enrichment result table
    if (!is.null(enrichment_table)) {
        write.csv(x = enrichment_table, file = file.path(unit_dir, "results.csv"),
                  quote = TRUE, row.names = TRUE)
    }

    # Simplify table (only when GO simplify ran and produced a table)
    if (!is.null(enrichment_table_simplify)) {
        write.csv(x = enrichment_table_simplify, file = file.path(unit_dir, "simplify.csv"),
                  quote = FALSE, row.names = TRUE)
    }

    # Enrichment summary bar plots (config-gated: plots.dotplot toggle). §23 B:
    # canonical ORA summary = horizontal bar (X = Count, fill = -log10(FDR)); Top-N
    # SELECTION by FDR, DISPLAY order by Count desc. Two static versions: Top 20 and
    # Full. §23 A: when GO simplification produced a table, the SIMPLIFIED view gets
    # its OWN bar pair too, computed from the simplified term set.
    if (isTRUE(dotplot)) {
        write_enrichment_bar_pair(enrichment_table, unit_dir,
                                  plot_ora_enrichment_bar)
        if (!is.null(enrichment_table_simplify) && nrow(enrichment_table_simplify) > 0)
            write_enrichment_bar_pair(enrichment_table_simplify, unit_dir,
                                      plot_ora_enrichment_bar,
                                      prefix = "enrichment_bar_simplified")
    }

    # ORA Shared Genes (Term × Gene matrix) + Shared Terms (Dice) — §23 C/E. The
    # FULL result set writes to `shared_genes/`; §23 A: the SIMPLIFIED term set (GO
    # only) writes a parallel `shared_genes_simplified/` from the simplified result,
    # so each result view has its own Shared Genes / Shared Terms.
    if (isTRUE(shared_genes) && !is.null(allRes)) {
        plot_ora_shared_genes(allRes@compareClusterResult,
                              file.path(unit_dir, "shared_genes"))
        allRes_simplify <- if (length(ora_result) >= 2) ora_result[[2]] else NULL
        if (!is.null(allRes_simplify) &&
            !is.null(allRes_simplify@compareClusterResult) &&
            nrow(allRes_simplify@compareClusterResult) > 0)
            plot_ora_shared_genes(allRes_simplify@compareClusterResult,
                                  file.path(unit_dir, "shared_genes_simplified"))
    }

    invisible(NULL)
}

#' Plot ORA shared-gene heatmaps (gene<->term and term<->term overlap)
#'
#' Faithful, robust port of the legacy `plot_shared_genes()` (file outputs only).
#' For each cluster in a compareClusterResult table, produces two views:
#'   - gene<->term: a binary term x gene membership matrix (which genes drive
#'     which enriched terms);
#'   - term<->term: a term x term Sørensen–Dice overlap matrix (percent shared
#'     genes, `100 * 2|A∩B| / (|A|+|B|)` — Dice, NOT Jaccard; §18 D18.3).
#' Each is rendered with `pheatmap` (PDF) and written as a CSV, reordered by the
#' heatmap's row/column clustering. The term<->term view ALWAYS renders a PDF,
#' dynamically sized to the term count so large sets stay legible (§18 D18.3 — no
#' silent skip). The gene<->term binary view keeps the legacy gate (>20 terms or
#' >200 genes → CSV only), since a wide binary membership matrix has no readable
#' static form (§18 D18.2 keeps it as a data artifact).
#'
#' Pure plotting — no enrichment computation, no RNG (deterministic). Call only
#' in the serial output stage (never in a worker). Fail-soft: missing deps, too
#' few terms/genes, or any plotting error → warn and skip, never stop the
#' pipeline. The legacy `plotly`/`htmltools` interactive return is intentionally
#' NOT ported (that is deferred report/UI work).
#'
#' Note (corrected legacy quirk): the term<->term matrix holds overlap *percent*
#' (0–100); legacy hard-coded `breaks = seq(0, 1, 0.01)` (a 0–1 range) which does
#' not cover the data. Here the RdYlBu gradient is mapped across the actual 0–100
#' range so the heatmap renders correctly — a display-only correction.
#'
#' @param ora_df Data.frame with `Cluster`, `ID`, `Description`, `geneID`
#'   (slash-separated genes) — i.e. `allRes@compareClusterResult`.
#' @param out_dir Output directory (the unit's `shared_genes/` folder). Files are
#'   `cluster_<label>_genes_to_terms.{csv,pdf}` and `..._terms_to_terms.{csv,pdf}`
#'   — the analysis context is already in the parent path, so it is not repeated.
#' @return Invisibly a character vector of files written (may be empty).
#' @noRd
#' §3: gene–gene JACCARD distance over a binary Term × Gene matrix `m` (rows =
#' Terms, columns = Genes). Jaccard = |Terms(A) ∩ Terms(B)| / |Terms(A) ∪ Terms(B)|
#' (shared absences ignored), distance = 1 − Jaccard. The pipeline twin of the
#' Shiny `.enrich_gene_jaccard_dist`, identical semantics.
#' @noRd
.enrich_gene_jaccard_dist <- function(m) {
    x <- (m > 0) * 1L
    inter <- crossprod(x)
    cs <- colSums(x)
    uni <- outer(cs, cs, "+") - inter
    jac <- ifelse(uni == 0, 1, inter / uni)
    stats::as.dist(1 - jac)
}
#' §3/§7: DISPLAY column order of the genes in a binary Term × Gene matrix by
#' Term-membership similarity — the pipeline twin of the Shiny
#' `.enrich_membership_gene_order`, with IDENTICAL semantics: Jaccard distance (§3)
#' + hierarchical clustering with COMPLETE linkage (§4). Deterministic (§10):
#' identical-membership genes form one exact-distance-0 group, clustered as ONE
#' representative and expanded back IN INPUT (selection) ORDER, so ties never
#' reorder between runs. Uses ONLY the Terms present in `m`. Changes column order
#' only — never the membership values; never drops a gene. Degenerate cases
#' (< 3 genes, or a single membership pattern) keep the input order.
#' @noRd
.enrich_membership_gene_order <- function(m) {
    genes <- colnames(m)
    if (is.null(genes) || length(genes) < 3L) return(genes)
    keys <- apply(m, 2, function(col) paste0(as.integer(col > 0), collapse = ""))
    uniq <- unique(keys)
    if (length(uniq) < 2L) return(genes)
    rep_ix <- vapply(uniq, function(k) which(keys == k)[1], integer(1))
    M <- m[, rep_ix, drop = FALSE]
    D <- .enrich_gene_jaccard_dist(M)
    ord <- tryCatch(stats::hclust(D, method = "complete")$order,
                    error = function(e) seq_along(uniq))
    unlist(lapply(uniq[ord], function(k) genes[keys == k]), use.names = FALSE)
}

plot_ora_shared_genes <- function(ora_df, out_dir) {
    if (is.null(ora_df) || !is.data.frame(ora_df) || nrow(ora_df) == 0 ||
        is.null(out_dir)) {
        return(invisible(character(0)))
    }
    if (!all(c("Cluster", "ID", "Description", "geneID") %in% colnames(ora_df))) {
        warning("plot_ora_shared_genes(): missing required columns; skipping ",
                out_dir)
        return(invisible(character(0)))
    }
    if (!requireNamespace("pheatmap", quietly = TRUE)) {
        warning("pheatmap not installed; skipping ORA shared-gene plots: ", out_dir)
        return(invisible(character(0)))
    }

    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    # Render one matrix view: heatmap PDF + a CSV reordered by the heatmap's
    # clustering. Always writes the CSV (falls back to the matrix's original order
    # if the heatmap can't be drawn, e.g. a constant/degenerate matrix), so the
    # data is preserved even when the plot is skipped. Three modes:
    #   dynamic = TRUE  → ALWAYS render a PDF, sized to the term count so large
    #                     matrices stay legible (§18 D18.3, term<->term view);
    #   big     = TRUE  → suppress the PDF, CSV only (legacy large-cluster gate,
    #                     used for the wide gene<->term binary view);
    #   otherwise       → fixed 5x5 in PDF (small clusters).
    # Returns the paths written. Fail-soft.
    render_view <- function(mat, view, cl, big, small_args, dynamic = FALSE) {
        base  <- paste0("cluster_", cl, "_", view)
        pdf_f <- file.path(out_dir, paste0(base, ".pdf"))
        csv_f <- file.path(out_dir, paste0(base, ".csv"))
        constant <- length(unique(as.vector(mat))) <= 1  # clustering meaningless

        hm <- NULL
        if (!constant) {
            hm <- tryCatch({
                if (dynamic) {
                    # §18 D18.3: scale the canvas + cells + fonts to n terms so a
                    # 50-term matrix is as readable as a 10-term one (no silent
                    # skip). Geometry overrides any fixed sizing passed in
                    # small_args; colour/breaks/legend are kept.
                    n    <- nrow(mat)
                    cell <- max(6, min(20, round(1000 / n)))          # pt per cell
                    fs   <- max(3, min(8, round(cell * 0.55)))         # axis font
                    din  <- max(5, min(60, (cell * n) / 72 + 2.5))     # inches (sq)
                    keep <- small_args[setdiff(names(small_args),
                        c("fontsize_row", "fontsize_col", "cellwidth", "cellheight"))]
                    do.call(pheatmap::pheatmap, c(list(
                        mat = mat, cluster_rows = TRUE, cluster_cols = TRUE,
                        treeheight_col = 0, treeheight_row = 0,
                        cellwidth = cell, cellheight = cell,
                        fontsize_row = fs, fontsize_col = fs,
                        width = din, height = din, border_color = NA,
                        main = paste("Cluster", cl), filename = pdf_f, silent = TRUE
                    ), keep))
                } else if (big) {
                    pheatmap::pheatmap(mat, cluster_rows = TRUE, cluster_cols = TRUE,
                                       silent = TRUE, legend = isTRUE(small_args$legend))
                } else {
                    do.call(pheatmap::pheatmap, c(list(
                        mat = mat, cluster_rows = TRUE, cluster_cols = TRUE,
                        treeheight_col = 0, treeheight_row = 0,
                        width = 5, height = 5, border_color = "white",
                        main = paste("Cluster", cl), filename = pdf_f, silent = TRUE
                    ), small_args))
                }
            }, error = function(e) {
                message("      ", view, " heatmap failed (cluster ", cl, "): ", e$message)
                NULL
            })
        }

        ord_r <- if (!is.null(hm)) hm$tree_row$order else seq_len(nrow(mat))
        ord_c <- if (!is.null(hm)) hm$tree_col$order else seq_len(ncol(mat))
        utils::write.csv(mat[ord_r, ord_c, drop = FALSE], quote = TRUE,
                         row.names = TRUE, file = csv_f)

        if ((dynamic || !big) && !is.null(hm) && file.exists(pdf_f)) c(pdf_f, csv_f) else csv_f
    }

    # §23 C4: readable Term × Gene binary heatmap over a Top-N GENE subset. ALWAYS
    # renders (no n_terms>20 / n_genes>200 suppression) with dynamic dimensions; the
    # COMPLETE matrix is written separately to CSV. Fail-soft; returns the pdf path.
    render_g2t_topn <- function(mat, out_pdf, cl, cluster_cols = FALSE) {
        if (is.null(mat) || nrow(mat) < 1 || ncol(mat) < 1) return(NULL)
        constant <- length(unique(as.vector(mat))) <= 1
        nr <- nrow(mat); nc <- ncol(mat)
        cellw <- max(5, min(20, round(900 / nc)))
        cellh <- max(6, min(18, round(700 / nr)))
        col   <- grDevices::colorRampPalette(c("white", "steelblue"))(2)
        # §3/§7: gene COLUMNS are pre-ordered by Term-membership similarity (Jaccard)
        # by the caller, so pheatmap must NOT re-cluster them here (cluster_cols =
        # FALSE). Term ROWS keep their existing clustering (§12 — unchanged).
        tryCatch(pheatmap::pheatmap(
            mat, cluster_rows = (nr > 2 && !constant),
            cluster_cols = isTRUE(cluster_cols) && (nc > 2 && !constant),
            treeheight_row = 0, treeheight_col = 0, color = col, legend = FALSE,
            border_color = NA, cellwidth = cellw, cellheight = cellh,
            fontsize_row = max(3, min(8, round(cellh * 0.6))),
            fontsize_col = max(3, min(7, round(cellw * 0.55))),
            width = max(5, min(60, (cellw * nc) / 72 + 3)),
            height = max(4, min(60, (cellh * nr) / 72 + 2.5)),
            main = paste("Cluster", cl, "— Shared genes (top", nc, "genes)"),
            filename = out_pdf, silent = TRUE),
            error = function(e) message("      shared-genes top-N heatmap failed (cluster ",
                                        cl, "): ", e$message))
        if (file.exists(out_pdf)) out_pdf else NULL
    }

    written <- character(0)
    for (cl in unique(ora_df$Cluster)) {
        cl_res <- tryCatch({
            # Keep rows valid for the shared-gene matrices: drop only rows whose
            # REQUIRED fields (Description label + geneID membership) are missing.
            # Unrelated optional columns (e.g. qvalue) may be NA and must NOT cause
            # an otherwise-enriched term to be discarded (a whole-row na.omit did).
            cl_sub <- ora_df[ora_df$Cluster == cl, , drop = FALSE]
            keep   <- !is.na(cl_sub$Description) & !is.na(cl_sub$geneID) &
                      nzchar(as.character(cl_sub$geneID))
            TEMP   <- cl_sub[keep, , drop = FALSE]
            term_genes <- strsplit(as.character(TEMP$geneID), "/", fixed = TRUE)
            all_genes  <- unique(unlist(term_genes))
            n_terms <- nrow(TEMP)

            # Legacy guard: need >1 term and >1 gene to build meaningful matrices.
            # (if/else, not return() — a bare return() inside tryCatch would exit
            # the whole function, skipping the remaining clusters.)
            if (n_terms <= 1 || length(all_genes) <= 1) {
                character(0)
            } else {
                # ---- Shared Genes: binary Term × Gene membership (§23 C) ----
                # rows = terms, cols = genes. The COMPLETE matrix is always written
                # to CSV (never truncated); readable Top-20 / Top-50 GENE heatmaps
                # are rendered with dynamic sizing (no suppression rule).
                g2t <- matrix(0L, nrow = n_terms, ncol = length(all_genes),
                              dimnames = list(make.unique(as.character(TEMP$Description)),
                                              all_genes))
                for (i in seq_len(n_terms)) g2t[i, term_genes[[i]]] <- 1L
                # Complete matrix CSV — the source of truth, all genes, all terms.
                g2t_csv <- file.path(out_dir, paste0("cluster_", cl, "_genes_to_terms.csv"))
                utils::write.csv(g2t, file = g2t_csv, quote = TRUE, row.names = TRUE)
                # §23 C2 gene ranking: recurrence (#terms containing the gene) desc,
                # tie-break best (min) FDR among those terms asc, then Gene ID.
                padj_vec  <- if (is.null(TEMP$p.adjust)) rep(NA_real_, n_terms)
                             else suppressWarnings(as.numeric(TEMP$p.adjust))
                recurrence <- colSums(g2t)
                best_padj  <- vapply(seq_len(ncol(g2t)), function(j) {
                    rows <- which(g2t[, j] == 1L)
                    vals <- padj_vec[rows]; vals <- vals[!is.na(vals)]
                    if (!length(vals)) NA_real_ else min(vals)
                }, numeric(1))
                gord <- order(-recurrence, best_padj, colnames(g2t))
                genes_ranked <- colnames(g2t)[gord]
                f_g2t <- g2t_csv
                for (topn in c(20L, 50L)) {
                    # SELECTION (which genes) = recurrence/best-FDR/Gene-ID — unchanged.
                    sel <- genes_ranked[seq_len(min(topn, length(genes_ranked)))]
                    # §3/§7 DISPLAY order = Term-membership similarity (Jaccard) over
                    # the SHOWN Term × Gene submatrix. Columns are pre-ordered, so
                    # render_g2t_topn keeps cluster_cols = FALSE (no membership
                    # re-clustering by pheatmap). Matrix VALUES are unchanged.
                    sub_mat <- g2t[, sel, drop = FALSE]
                    sub_mat <- sub_mat[, .enrich_membership_gene_order(sub_mat), drop = FALSE]
                    pdf_topn <- file.path(out_dir,
                        paste0("cluster_", cl, "_shared_genes_top", topn, ".pdf"))
                    fp <- render_g2t_topn(sub_mat, pdf_topn, cl)
                    if (!is.null(fp)) f_g2t <- c(f_g2t, fp)
                }

                # ---- term <-> term: Sørensen–Dice overlap percent (0-100) ----
                # Dice = 100 * 2|A∩B| / (|A|+|B|) (NOT Jaccard). Standardized as
                # the single shared-terms metric everywhere (§18 D18.3).
                t2t <- matrix(0, nrow = n_terms, ncol = n_terms,
                              dimnames = list(TEMP$Description, TEMP$Description))
                for (i in seq_len(n_terms)) for (j in seq_len(n_terms)) {
                    gi <- term_genes[[i]]; gj <- term_genes[[j]]
                    t2t[i, j] <- 100 * 2 * length(intersect(gi, gj)) / (length(gi) + length(gj))
                }
                t2t_color <- grDevices::colorRampPalette(
                    rev(RColorBrewer::brewer.pal(n = 7, name = "RdYlBu")))(100)
                # §18 D18.3: term<->term always renders a PDF, dynamically sized to
                # n_terms (no silent skip for large clusters like the 54-term unit).
                f_t2t <- render_view(
                    t2t, "terms_to_terms", cl,
                    big = FALSE, dynamic = TRUE,
                    small_args = list(color = t2t_color,
                                      breaks = seq(0, 100, length.out = 101),  # corrected range (see @note)
                                      legend = TRUE)
                )

                c(f_g2t, f_t2t)
            }
        }, error = function(e) {
            warning("plot_ora_shared_genes(): cluster ", cl, " failed in ",
                    out_dir, ": ", conditionMessage(e))
            character(0)
        })
        written <- c(written, cl_res)
    }

    invisible(written)
}


#' Process clusterProfiler results table with fold enrichment
#'
#' Port of legacy process_clusterprofiler_results_table().
#' Expands GeneRatio and BgRatio into numeric components and computes
#' Fold_enrichment = (in_cluster_in_term / in_cluster) / (in_term / in_genome).
#'
#' @param clusterprofiler_results_table Data.frame from
#'   compareClusterResult@@compareClusterResult or enrichResult@@result
#' @return Data.frame with expanded ratio columns and Fold_enrichment
#' @export
process_enrichment_table <- function(clusterprofiler_results_table) {
    MAX_NR_GENES_TO_SHOW <- 1000
    text_to_show <- paste0("Too many to show (>", MAX_NR_GENES_TO_SHOW, ")")

    et <- clusterprofiler_results_table

    if (nrow(et) == 0) return(et)

    # Split GeneRatio "k/n" into two numeric columns
    if (!"GeneRatio" %in% colnames(et) || !"BgRatio" %in% colnames(et)) {
        warning("process_enrichment_table: missing GeneRatio or BgRatio columns")
        return(et)
    }

    gr_parts <- strsplit(as.character(et$GeneRatio), "/")
    et$in_cluster_in_term <- as.numeric(vapply(gr_parts, `[`, character(1), 1))
    et$in_cluster         <- as.numeric(vapply(gr_parts, `[`, character(1), 2))

    # Split BgRatio "M/N" into two numeric columns
    bg_parts <- strsplit(as.character(et$BgRatio), "/")
    et$in_term    <- as.numeric(vapply(bg_parts, `[`, character(1), 1))
    et$in_genome  <- as.numeric(vapply(bg_parts, `[`, character(1), 2))

    # Fold enrichment: (k/n) / (M/N)
    # Guard against division by zero (produces NaN/Inf)
    denom <- (et$in_term / et$in_genome)
    denom[denom == 0] <- NA
    et$Fold_enrichment <- signif(
        (et$in_cluster_in_term / et$in_cluster) / denom,
        digits = 2
    )

    # Truncate geneID for very large gene lists
    if ("geneID" %in% colnames(et) && "Count" %in% colnames(et)) {
        et$geneID <- ifelse(et$Count <= MAX_NR_GENES_TO_SHOW,
                            et$geneID, text_to_show)
    }

    et
}

# ==============================================================================
# GENE LIST BUILDER FOR ORA (legacy orchestration layer)
# ==============================================================================
# The legacy enrichment workflow iterates over gene_lists[[clust_method]][[clust_round]],
# where each entry is a named vector mapping gene IDs to cluster labels.
# This includes contrast-derived "clusters" (up/down per contrast, all DE per contrast)
# and actual clustering-derived assignments (partition, hierarchical, binary patterns).

#' Build gene_lists structure for cluster-based ORA
#'
#' Constructs a nested list gene_lists[[method]][[round]] where each leaf is
#' a named character/integer vector (gene IDs as names, cluster labels as values).
#' This matches the legacy enrichment orchestration structure.
#'
#' @param de_tables Named list of per-contrast DE tables
#'   (each with FeatureID, log2FoldChange, padj columns)
#' @param clustering_res Result from mod_rnaseq_clustering(), or NULL
#' @param p_cutoff Adjusted p-value cutoff for DE significance (default 0.05)
#' @param lfc_cutoff log2 fold change cutoff for DE significance (default log2(1.5))
#' @return Named list: method -> round -> named vector (gene ID -> cluster label).
#'   Returns empty list if no gene lists can be built.
#' @export
build_gene_lists <- function(de_tables,
                             clustering_res = NULL,
                             p_cutoff = 0.05,
                             lfc_cutoff = log2(1.5)) {

    gene_lists <- list()

    # Match the pipeline's canonical DE significance rule (the <contrast>_pass
    # gate in build_rnaseq_summary_df(), R/domain/rnaseq/04_de_summary.R)
    # exactly, so ORA operates on the same gene set the summary reports as DE:
    # padj <= p_cutoff AND |log2FC| >= lfc_cutoff, on the unrounded estimate.
    # The caller passes lfc_cutoff as log2(linear_fc_cutoff), the same threshold
    # the summary compares against. Gating on signif(linearFC, 3) instead would
    # admit genes in [1.495, 1.5)-fold, which round up to 1.50.
    # Direction uses the sign of the rounded linear FC; rounding never changes
    # that sign, so it agrees with the summary's linearFC column.
    .sig_rows <- function(dt) {
        lin_fc     <- ifelse(dt$log2FoldChange >= 0, 2 ^ dt$log2FoldChange,
                             -1 * (2 ^ -dt$log2FoldChange))
        rounded_fc <- signif(lin_fc, 3)
        keep <- !is.na(dt$padj) & dt$padj <= p_cutoff &
                !is.na(dt$log2FoldChange) & abs(dt$log2FoldChange) >= lfc_cutoff
        out <- dt[keep, , drop = FALSE]
        out$.rounded_fc <- rounded_fc[keep]
        out
    }

    # ------------------------------------------------------------------
    # 1. Contrast-based gene lists (always available when DE tables exist)
    # ------------------------------------------------------------------
    if (length(de_tables) > 0) {

        # "contrasts": per contrast, genes assigned to "up" or "down"
        for (cn in names(de_tables)) {
            dt <- de_tables[[cn]]
            sig <- .sig_rows(dt)
            if (nrow(sig) == 0) next
            # Deduplicate by FeatureID (keep first occurrence)
            sig <- sig[!duplicated(sig$FeatureID), , drop = FALSE]

            labels <- ifelse(sig$.rounded_fc > 0, "up", "down")
            names(labels) <- sig$FeatureID
            gene_lists[["contrasts"]][[cn]] <- labels
        }

        # "contrasts_wo_direction": per contrast, all DE genes in one cluster "all"
        for (cn in names(de_tables)) {
            dt <- de_tables[[cn]]
            sig <- .sig_rows(dt)
            if (nrow(sig) == 0) next
            sig <- sig[!duplicated(sig$FeatureID), , drop = FALSE]

            labels <- rep("all", nrow(sig))
            names(labels) <- sig$FeatureID
            gene_lists[["contrasts_wo_direction"]][[cn]] <- labels
        }

        # "all_DE": union of DE genes across ALL contrasts, single cluster "all"
        # (legacy gene_lists[["all_DE"]][["any_contrast"]]). One ORA run over the
        # combined DE set, independent of contrast or direction.
        all_de_ids <- character(0)
        for (cn in names(de_tables)) {
            dt <- de_tables[[cn]]
            sig <- .sig_rows(dt)
            all_de_ids <- c(all_de_ids, sig$FeatureID)
        }
        all_de_ids <- unique(all_de_ids[!is.na(all_de_ids)])
        if (length(all_de_ids) > 0) {
            gene_lists[["all_DE"]][["any_contrast"]] <-
                setNames(rep("all", length(all_de_ids)), all_de_ids)
        }
    }

    # ------------------------------------------------------------------
    # 2. Clustering-derived gene lists (when clustering results available)
    #
    # ID-space alignment (M1): the DE-derived lists above use de_tables$FeatureID,
    # which the pathway module may have stripped of a leading "Gene:" prefix.
    # Clustering IDs come from clustering_res (unstripped), so we strip the same
    # prefix here to keep partition/binary genes in the SAME ID space as the DE
    # lists and the local TERM2GENE tables. sub() is a no-op when no prefix exists.
    # ------------------------------------------------------------------
    if (!is.null(clustering_res) && is.list(clustering_res$objects)) {
        objs <- clustering_res$objects
        eo   <- clustering_res$excel_order

        # Partition clusters — sourced UNAMBIGUOUSLY (M2).
        # objects$clusters is overwritten (hierarchical -> partition), so it is not
        # a reliable "partition" signal by itself. excel_order$partition_clusters is
        # set ONLY when partition ran (alongside hierarchical) -> prefer it. With no
        # excel_order at all, hierarchical did not run and objects$clusters then holds
        # partition clusters (partition-only run). If excel_order exists but
        # partition_clusters is NULL, partition did NOT run and objects$clusters holds
        # HIERARCHICAL cuts -> do NOT treat them as "partition" (legacy never ran ORA
        # on hierarchical cuts).
        partition_clusters <- NULL
        if (!is.null(eo) && !is.null(eo$partition_clusters)) {
            partition_clusters <- eo$partition_clusters
        } else if (is.null(eo) && !is.null(objs$clusters)) {
            partition_clusters <- objs$clusters
        }
        if (!is.null(partition_clusters) && length(partition_clusters) > 0) {
            names(partition_clusters) <- sub("^Gene:", "", names(partition_clusters))
            gene_lists[["partition"]][["k"]] <- partition_clusters
        }

        # Binary patterns: objects$patterns is a DATA.FRAME with feature_id +
        # best_pattern columns (run_binary_patterns()$best). (M3: guard on nrow(),
        # not length(), since length() of a data.frame counts columns, not rows.)
        if (!is.null(objs$patterns) && is.data.frame(objs$patterns) &&
            nrow(objs$patterns) > 0) {
            bin_pattern <- objs$patterns[!is.na(objs$patterns$best_pattern), , drop = FALSE]
            if (nrow(bin_pattern) > 0) {
                clusters <- setNames(
                    as.character(bin_pattern$best_pattern),
                    sub("^Gene:", "", bin_pattern$feature_id)
                )
                gene_lists[["binary_patterns"]][["best"]] <- clusters
            }
        }
    }

    gene_lists
}
