# R/domain/metabolomics/06b_mummichog.R
#
# Mummichog pathway enrichment for metabolomics via reticulate.
# Builds organism-specific metabolic models from KEGG (Azimuth JSON format),
# then calls the mummichog Python CLI for pathway/module analysis.
#
# Supports: honey bee (ame), E. coli (eco), combined (ame+eco).
#
# Dependencies: KEGGREST, reticulate, jsonlite, ggplot2


# ==== PYTHON ENVIRONMENT =====================================================

#' Ensure mummichog Python virtualenv exists
#'
#' Creates a project-local virtualenv and installs mummichog on first run.
#'
#' @param project_dir Project root directory.
#' @return Path to the virtualenv's Python executable.
ensure_mummichog_env <- function(project_dir = ".") {
    venv_path <- file.path(normalizePath(project_dir), ".mummichog_venv")
    python_bin <- if (.Platform$OS.type == "windows") {
        file.path(venv_path, "Scripts", "python.exe")
    } else {
        file.path(venv_path, "bin", "python")
    }

    if (!file.exists(python_bin)) {
        message("Creating mummichog virtualenv at: ", venv_path)
        if (!requireNamespace("reticulate", quietly = TRUE))
            stop("reticulate package required for mummichog")
        reticulate::virtualenv_create(venv_path)
        reticulate::virtualenv_install(venv_path, "mummichog")
    }

    python_bin
}


# ==== KEGG MODEL BUILDER =====================================================

#' Build a mummichog-native JSON metabolic model from KEGG
#'
#' Fetches pathway and compound data from KEGG for a given organism
#' and writes a JSON file in mummichog's native model format.
#' This format includes: Compounds (with mw), metabolic_pathways,
#' cpd_edges, cpd2pathways, dict_cpds_def, metabolic_rxns.
#'
#' @param organism  KEGG organism code (e.g., "ame", "eco").
#' @param output_dir Directory to save the JSON model file.
#' @param verbose    Print progress messages.
#' @return Path to the generated JSON model file.
build_kegg_organism_model <- function(organism, output_dir, verbose = TRUE) {
    if (!requireNamespace("KEGGREST", quietly = TRUE))
        stop("KEGGREST package required")
    if (!requireNamespace("jsonlite", quietly = TRUE))
        stop("jsonlite package required")

    out_file <- file.path(output_dir, paste0(organism, "_metabolic_model.json"))
    if (file.exists(out_file)) {
        if (verbose) message("Using cached model: ", out_file)
        return(out_file)
    }

    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    if (verbose) message("Building KEGG metabolic model for organism: ", organism)

    # Step 1: Get all metabolic pathways
    if (verbose) message("  Fetching pathway list...")
    pathway_list <- tryCatch(
        KEGGREST::keggList("pathway", organism),
        error = function(e) {
            warning("Failed to fetch KEGG pathways for ", organism, ": ", e$message)
            return(character(0))
        }
    )
    if (length(pathway_list) == 0) {
        warning("No pathways found for organism: ", organism)
        return(NULL)
    }

    pathway_ids <- names(pathway_list)
    pathway_names <- unname(pathway_list)
    # Strip species suffix: "Fatty acid metabolism - Apis mellifera (honey bee)" -> "Fatty acid metabolism"
    pathway_names <- sub(" - [A-Z].*$", "", pathway_names)
    if (verbose) message("  Found ", length(pathway_ids), " pathways")

    # Step 2: Fetch pathway details — get compounds per pathway
    if (verbose) message("  Fetching pathway details...")
    batch_size <- 10
    pathway_compounds <- list()  # pathway_id -> vector of compound IDs
    pathway_rxn_ids <- list()    # pathway_id -> vector of reaction IDs
    all_compound_ids <- character(0)

    for (i in seq(1, length(pathway_ids), by = batch_size)) {
        batch <- pathway_ids[i:min(i + batch_size - 1, length(pathway_ids))]
        tryCatch({
            pw_data <- KEGGREST::keggGet(batch)
            for (pw in pw_data) {
                pw_id <- pw$ENTRY
                cpd_ids <- names(pw$COMPOUND)
                if (!is.null(cpd_ids)) {
                    pathway_compounds[[pw_id]] <- cpd_ids
                    all_compound_ids <- c(all_compound_ids, cpd_ids)
                }
                rxn_ids <- names(pw$REACTION)
                if (!is.null(rxn_ids)) pathway_rxn_ids[[pw_id]] <- rxn_ids
            }
            Sys.sleep(0.5)
        }, error = function(e) {
            if (verbose) message("  Warning: batch fetch failed: ", e$message)
        })
        if (verbose && i %% 50 == 1)
            message("    Processed ", min(i + batch_size - 1, length(pathway_ids)),
                    "/", length(pathway_ids), " pathways")
    }

    all_compound_ids <- unique(all_compound_ids)
    if (verbose) message("  Found ", length(all_compound_ids), " unique compounds across pathways")

    # Step 3: Fetch reaction details for compound edges
    all_rxn_ids <- unique(unlist(pathway_rxn_ids))
    all_reactions <- list()
    cpd_edges <- list()

    if (length(all_rxn_ids) > 0) {
        if (verbose) message("  Fetching ", length(all_rxn_ids), " reaction details...")
        for (i in seq(1, length(all_rxn_ids), by = batch_size)) {
            batch <- all_rxn_ids[i:min(i + batch_size - 1, length(all_rxn_ids))]
            tryCatch({
                rxn_data <- KEGGREST::keggGet(paste0("rn:", batch))
                for (rxn in rxn_data) {
                    rxn_id <- rxn$ENTRY
                    eq <- rxn$EQUATION
                    if (!is.null(eq)) {
                        parts <- strsplit(eq, "<=>")[[1]]
                        if (length(parts) == 2) {
                            subs <- regmatches(parts[1], gregexpr("C[0-9]{5}", parts[1]))[[1]]
                            prods <- regmatches(parts[2], gregexpr("C[0-9]{5}", parts[2]))[[1]]
                            all_reactions[[rxn_id]] <- list(
                                id = rxn_id, reactants = subs, products = prods,
                                cpds = unique(c(subs, prods)), source = paste0("kegg_", organism)
                            )
                            for (s in subs) for (p in prods) cpd_edges <- c(cpd_edges, list(c(s, p)))
                            all_compound_ids <- c(all_compound_ids, subs, prods)
                        }
                    }
                }
                Sys.sleep(0.5)
            }, error = function(e) {
                if (verbose) message("  Warning: reaction fetch failed: ", e$message)
            })
            if (verbose && i %% 50 == 1)
                message("    Processed ", min(i + batch_size - 1, length(all_rxn_ids)),
                        "/", length(all_rxn_ids), " reactions")
        }
    }

    # If no reactions found, build edges from pathway co-membership
    if (length(cpd_edges) == 0) {
        if (verbose) message("  No reactions — building edges from pathway co-membership")
        for (pw_cpds in pathway_compounds) {
            if (length(pw_cpds) >= 2) {
                pairs <- utils::combn(pw_cpds, 2, simplify = FALSE)
                cpd_edges <- c(cpd_edges, pairs)
            }
        }
    }

    # Deduplicate edges
    if (length(cpd_edges) > 0) {
        edge_strs <- vapply(cpd_edges, function(e) paste(sort(e), collapse = ","), character(1))
        cpd_edges <- cpd_edges[!duplicated(edge_strs)]
    }
    if (verbose) message("  Built ", length(cpd_edges), " compound edges")

    all_compound_ids <- unique(all_compound_ids)

    # Step 4: Fetch compound details (mass, formula, name)
    if (verbose) message("  Fetching ", length(all_compound_ids), " compound details...")
    compounds <- list()      # mummichog format: id -> {formula, mw, name}
    dict_cpds_def <- list()  # id -> name

    for (i in seq(1, length(all_compound_ids), by = batch_size)) {
        batch <- all_compound_ids[i:min(i + batch_size - 1, length(all_compound_ids))]
        tryCatch({
            cpd_data <- KEGGREST::keggGet(batch)
            for (cpd in cpd_data) {
                cpd_id <- cpd$ENTRY
                mass <- if (!is.null(cpd$EXACT_MASS)) as.numeric(cpd$EXACT_MASS) else 0
                formula <- if (!is.null(cpd$FORMULA)) cpd$FORMULA else ""
                name <- if (!is.null(cpd$NAME)) cpd$NAME[1] else cpd_id
                name <- sub(";$", "", name)
                compounds[[cpd_id]] <- list(formula = formula, mw = mass, name = name, adducts = list())
                dict_cpds_def[[cpd_id]] <- name
            }
            Sys.sleep(0.5)
        }, error = function(e) {
            if (verbose) message("  Warning: compound fetch failed: ", e$message)
        })
        if (verbose && i %% 100 == 1)
            message("    Processed ", min(i + batch_size - 1, length(all_compound_ids)),
                    "/", length(all_compound_ids), " compounds")
    }

    # Step 5: If no reactions, create synthetic reactions from pathway compounds
    # Each pathway's compounds become a chain of reactions for the Azimuth format
    if (length(all_reactions) == 0 && length(pathway_compounds) > 0) {
        if (verbose) message("  Creating synthetic reactions from pathway co-membership...")
        rxn_counter <- 0
        for (pw_id in names(pathway_compounds)) {
            cpds <- pathway_compounds[[pw_id]]
            if (length(cpds) >= 2) {
                # Create pairwise reactions between consecutive compounds
                for (k in seq(1, length(cpds) - 1)) {
                    rxn_counter <- rxn_counter + 1
                    rxn_id <- sprintf("SYN_%s_%04d", pw_id, rxn_counter)
                    all_reactions[[rxn_id]] <- list(
                        id = rxn_id,
                        reactants = list(cpds[k]),
                        products = list(cpds[k + 1]),
                        cpds = c(cpds[k], cpds[k + 1]),
                        source = paste0("kegg_", organism)
                    )
                    cpd_edges <- c(cpd_edges, list(c(cpds[k], cpds[k + 1])))
                }
                # Update pathway_rxn_ids
                pw_rxns <- sprintf("SYN_%s_%04d", pw_id, seq_len(length(cpds) - 1) +
                                   rxn_counter - length(cpds) + 1)
                pathway_rxn_ids[[pw_id]] <- pw_rxns
            }
        }
        # Deduplicate edges
        if (length(cpd_edges) > 0) {
            edge_strs <- vapply(cpd_edges, function(e) paste(sort(e), collapse = ","), character(1))
            cpd_edges <- cpd_edges[!duplicated(edge_strs)]
        }
        if (verbose) message("  Created ", length(all_reactions), " synthetic reactions, ",
                             length(cpd_edges), " edges")
    }

    # Step 6: Build Azimuth JSON format (required by mummichog's read_user_json_model)
    list_of_compounds <- lapply(names(compounds), function(cpd_id) {
        cpd <- compounds[[cpd_id]]
        list(
            id = cpd_id,
            name = cpd$name,
            identifiers = list(`kegg.compound` = cpd_id),
            neutral_formula = cpd$formula,
            charge = 0,
            charged_formula = cpd$formula,
            neutral_mono_mass = cpd$mw,
            SMILES = "",
            inchi = ""
        )
    })

    list_of_reactions <- lapply(unname(all_reactions), function(rxn) {
        list(id = rxn$id, reactants = rxn$reactants, products = rxn$products)
    })

    list_of_pathways <- lapply(seq_along(pathway_ids), function(j) {
        pw_id <- pathway_ids[j]
        rxns <- pathway_rxn_ids[[pw_id]]
        if (is.null(rxns)) rxns <- character(0)
        list(id = pw_id, name = pathway_names[j], list_of_reactions = as.list(rxns))
    })

    model <- list(
        id = paste0(organism, "_kegg_model"),
        meta_data = list(
            species = organism,
            version = "1.0",
            source = "KEGG via KEGGREST",
            date = as.character(Sys.Date())
        ),
        list_of_compounds = list_of_compounds,
        list_of_reactions = list_of_reactions,
        list_of_pathways = list_of_pathways
    )

    jsonlite::write_json(model, out_file, auto_unbox = TRUE, pretty = FALSE)
    if (verbose) message("  Model saved: ", out_file)
    if (verbose) message("  Summary: ", length(compounds), " compounds, ",
                         length(all_reactions), " reactions, ",
                         length(list_of_pathways), " pathways")
    out_file
}


#' Build a combined model by merging two organism models (Azimuth format)
#'
#' @param model_files Character vector of model JSON file paths.
#' @param output_dir  Directory for the combined model.
#' @param combined_id Identifier for the combined model.
#' @return Path to combined model JSON.
build_combined_model <- function(model_files, output_dir, combined_id = "ame_eco") {
    out_file <- file.path(output_dir, paste0(combined_id, "_metabolic_model.json"))
    if (file.exists(out_file)) {
        message("Using cached combined model: ", out_file)
        return(out_file)
    }

    models <- lapply(model_files, function(f) jsonlite::read_json(f))

    # Merge compounds (deduplicate by id)
    all_cpds <- do.call(c, lapply(models, `[[`, "list_of_compounds"))
    cpd_ids_seen <- character(0)
    unique_cpds <- list()
    for (cpd in all_cpds) {
        if (!(cpd$id %in% cpd_ids_seen)) {
            cpd_ids_seen <- c(cpd_ids_seen, cpd$id)
            unique_cpds <- c(unique_cpds, list(cpd))
        }
    }

    # Merge reactions (deduplicate by id)
    all_rxns <- do.call(c, lapply(models, `[[`, "list_of_reactions"))
    rxn_ids_seen <- character(0)
    unique_rxns <- list()
    for (rxn in all_rxns) {
        if (!(rxn$id %in% rxn_ids_seen)) {
            rxn_ids_seen <- c(rxn_ids_seen, rxn$id)
            unique_rxns <- c(unique_rxns, list(rxn))
        }
    }

    # Merge pathways (prefix names with organism to avoid confusion)
    all_pws <- list()
    for (m in models) {
        org <- m$meta_data$species
        for (pw in m$list_of_pathways) {
            pw$name <- paste0("[", toupper(org), "] ", pw$name)
            pw$id <- paste0(org, "_", pw$id)
            all_pws <- c(all_pws, list(pw))
        }
    }

    combined <- list(
        id = combined_id,
        meta_data = list(
            species = combined_id,
            version = "1.0",
            source = "Merged KEGG models",
            date = as.character(Sys.Date())
        ),
        list_of_compounds = unique_cpds,
        list_of_reactions = unique_rxns,
        list_of_pathways = all_pws
    )

    jsonlite::write_json(combined, out_file, auto_unbox = TRUE, pretty = FALSE)
    message("Combined model saved: ", out_file, " (",
            length(unique_cpds), " compounds, ", length(unique_rxns),
            " reactions, ", length(all_pws), " pathways)")
    out_file
}


# ==== GMT → MUMMICHOG MODEL ==================================================

#' Build a mummichog JSON model from a GMT file
#'
#' Parses a GMT file whose compound IDs are KEGG C-numbers, fetches exact masses
#' from KEGG via KEGGREST, and writes a mummichog-compatible Azimuth JSON model.
#' Faster than build_kegg_organism_model() and stays consistent with the GMT
#' used for ORA/GSEA enrichment.
#'
#' @param gmt_file   Path to GMT file (pathway TAB desc TAB C00001 TAB C00002 ...)
#' @param output_dir Directory to save the JSON model.
#' @param organism   Label for the model (e.g. "oni").
#' @param verbose    Print progress messages.
#' @return Path to the JSON model file, or NULL on failure.
build_model_from_gmt <- function(gmt_file, output_dir, organism = "custom",
                                  verbose = TRUE) {
    if (!requireNamespace("KEGGREST", quietly = TRUE))
        stop("KEGGREST package required to build model from GMT")
    if (!requireNamespace("jsonlite", quietly = TRUE))
        stop("jsonlite package required")

    out_file <- file.path(output_dir, paste0(organism, "_gmt_model.json"))
    if (file.exists(out_file) &&
        file.info(out_file)$mtime >= file.info(gmt_file)$mtime) {
        if (verbose) message("Using cached GMT model: ", out_file)
        return(out_file)
    }
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    if (verbose) message("Building mummichog model from GMT: ", gmt_file)
    lines    <- readLines(gmt_file, warn = FALSE)
    lines    <- lines[nzchar(trimws(lines))]
    pathways <- lapply(lines, function(line) {
        parts <- strsplit(line, "\t")[[1]]
        if (length(parts) < 3) return(NULL)
        list(name = trimws(parts[1]), desc = trimws(parts[2]),
             compounds = trimws(parts[-(1:2)]))
    })
    pathways <- Filter(Negate(is.null), pathways)
    if (length(pathways) == 0) {
        warning("GMT file contains no valid pathways: ", gmt_file); return(NULL)
    }

    all_cpd_ids <- unique(unlist(lapply(pathways, `[[`, "compounds")))
    kegg_cpds   <- all_cpd_ids[grepl("^C[0-9]{5}$", all_cpd_ids)]
    if (length(kegg_cpds) == 0) {
        warning("GMT file contains no KEGG C-numbers: ", gmt_file); return(NULL)
    }
    if (verbose) message("  ", length(pathways), " pathways, ",
                         length(kegg_cpds), " KEGG compounds")

    # Fetch compound masses from KEGG
    compounds  <- list()
    batch_size <- 10
    for (i in seq(1, length(kegg_cpds), by = batch_size)) {
        batch <- kegg_cpds[i:min(i + batch_size - 1L, length(kegg_cpds))]
        tryCatch({
            cpd_data <- KEGGREST::keggGet(batch)
            for (cpd in cpd_data) {
                cid  <- cpd$ENTRY
                mass <- if (!is.null(cpd$EXACT_MASS)) as.numeric(cpd$EXACT_MASS) else 0
                frm  <- if (!is.null(cpd$FORMULA)) cpd$FORMULA else ""
                nm   <- if (!is.null(cpd$NAME)) sub(";$", "", cpd$NAME[1]) else cid
                compounds[[cid]] <- list(id = cid, name = nm, formula = frm, mw = mass)
            }
            Sys.sleep(0.3)
        }, error = function(e) {
            if (verbose) message("  KEGG fetch warning: ", e$message)
        })
        if (verbose && i %% 50 == 1)
            message("    ", min(i + batch_size - 1L, length(kegg_cpds)),
                    "/", length(kegg_cpds), " compounds fetched")
    }
    if (length(compounds) == 0) {
        warning("Could not fetch any compound masses from KEGG"); return(NULL)
    }
    if (verbose) message("  Masses fetched for ", length(compounds), " compounds")

    # Build synthetic pairwise reactions within each pathway
    all_reactions   <- list()
    pathway_rxn_ids <- list()
    rxn_counter     <- 0L
    for (pw in pathways) {
        pw_cpds <- intersect(pw$compounds, names(compounds))
        if (length(pw_cpds) < 2) next
        pw_rxns <- character(0)
        for (k in seq_len(length(pw_cpds) - 1L)) {
            rxn_counter <- rxn_counter + 1L
            rid <- sprintf("GMT_%s_%04d",
                           substr(gsub("[^A-Za-z0-9]", "", pw$name), 1, 20),
                           rxn_counter)
            all_reactions[[rid]] <- list(
                id = rid,
                reactants = list(pw_cpds[k]),
                products  = list(pw_cpds[k + 1L])
            )
            pw_rxns <- c(pw_rxns, rid)
        }
        pathway_rxn_ids[[pw$name]] <- pw_rxns
    }

    list_of_compounds <- lapply(unname(compounds), function(cpd) list(
        id = cpd$id, name = cpd$name,
        identifiers = list(`kegg.compound` = cpd$id),
        neutral_formula = cpd$formula, charge = 0L,
        charged_formula = cpd$formula, neutral_mono_mass = cpd$mw,
        SMILES = "", inchi = ""
    ))
    list_of_reactions <- lapply(unname(all_reactions), identity)
    list_of_pathways  <- lapply(seq_along(pathways), function(j) {
        pw   <- pathways[[j]]
        rxns <- pathway_rxn_ids[[pw$name]] %||% character(0)
        # pw$name = GMT col-1 (pathway ID, e.g. hsa00500)
        # pw$desc = GMT col-2 (human-readable name)
        list(id = pw$name, name = pw$desc,
             list_of_reactions = as.list(rxns))
    })

    model <- list(
        id        = paste0(organism, "_gmt_model"),
        meta_data = list(species = organism, version = "1.0",
                         source  = paste0("GMT: ", basename(gmt_file)),
                         date    = as.character(Sys.Date())),
        list_of_compounds = list_of_compounds,
        list_of_reactions = list_of_reactions,
        list_of_pathways  = list_of_pathways
    )
    jsonlite::write_json(model, out_file, auto_unbox = TRUE, pretty = FALSE)
    if (verbose) message("  GMT model saved: ", out_file)
    out_file
}


# ==== METABOANALYST WRAPPER ==================================================

# Organisms with pre-built .qs libraries in MetaboAnalystR (KEGG organism codes)
# hsa excluded: MetaboAnalystR InitDataObjects fails in RStudio due to default.dpi conflict;
# hsa runs via the Python CLI path with a GMT-derived model instead.
.MAR_SUPPORTED_ORGS <- c(
    "mmu", "rno", "bta", "dre", "dme", "sce", "eco",
    "cel", "ath", "pfa", "spn", "tbr", "han", "cre",
    "zma", "sbi", "osa", "smm", "tae", "pae"
)

#' Run MetaboAnalystR mummichog (original + GSEA + integrated) for one organism
#'
#' Calls PerformPSEA() three times — once per algorithm — and returns a named
#' list of result data frames.  Falls back gracefully if MetaboAnalystR is not
#' installed or if a particular algorithm fails.
#'
#' @param input_file  4-column TSV produced by prepare_mummichog_input()
#'                    columns: m.z, p.value, t.score, mode
#' @param organism    KEGG organism code, must be in .MAR_SUPPORTED_ORGS
#' @param config      Full pipeline config list
#' @param output_dir  Directory for intermediate files
#' @return list(mummichog = df|NULL, gsea = df|NULL, integrated = df|NULL)
run_mummichog_mar <- function(input_file, organism, config, output_dir) {
    if (!requireNamespace("MetaboAnalystR", quietly = TRUE)) {
        warning("MetaboAnalystR not installed — cannot run MAR mummichog for ",
                organism, ". Install with: remotes::install_github('xia-lab/MetaboAnalystR')")
        return(NULL)
    }

    mummi_cfg <- config$modes$metabolomics$enrichment$mummichog %||% list()
    p_cutoff  <- mummi_cfg$p_cutoff %||% 0.05
    n_perm    <- mummi_cfg$n_permutations %||% 100
    lib_code  <- paste0(organism, "_mfn")

    # Detect ionization mode from file
    hdr <- tryCatch(names(read.delim(input_file, nrows = 0, check.names = FALSE)),
                    error = function(e) character(0))
    has_mode_col <- "mode" %in% hdr
    ms_mode <- "positive"
    if (has_mode_col) {
        first_rows <- tryCatch(read.delim(input_file, nrows = 10, check.names = FALSE),
                               error = function(e) NULL)
        if (!is.null(first_rows) && "mode" %in% names(first_rows)) {
            modes <- unique(trimws(as.character(first_rows$mode)))
            if (all(c("positive", "negative") %in% modes)) {
                ms_mode <- "mixed"
            } else {
                ms_mode <- modes[1]
            }
        }
    }

    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    results <- list(mummichog = NULL, gsea = NULL, integrated = NULL)

    for (alg in c("mummichog", "gsea_peaks", "integ_peaks")) {
        result_key <- switch(alg,
                             mummichog  = "mummichog",
                             gsea_peaks = "gsea",
                             integ_peaks = "integrated")
        res <- tryCatch({
            old_wd <- setwd(output_dir)
            on.exit(setwd(old_wd), add = TRUE)

            mSet <- MetaboAnalystR::InitDataObjects("mass_all", "mummichog", FALSE)
            mSet <- MetaboAnalystR::Read.PeakListData(mSet, input_file)
            # instrument accuracy 5 ppm; ms_mode = "positive"/"negative"/"mixed"
            mSet <- MetaboAnalystR::UpdateInstrumentParameters(mSet, 5, ms_mode, "yes")
            # "mpt" = m/z + p-value + t-score; mode column handled via ms_mode
            mSet <- MetaboAnalystR::SetPeakFormat(mSet, "mpt")
            mSet <- MetaboAnalystR::SetMummichogPval(mSet, p_cutoff)
            mSet <- MetaboAnalystR::SanityCheckMummichogData(mSet)
            mSet <- MetaboAnalystR::SetPeakEnrichMethod(mSet, alg, "v2")
            mSet <- MetaboAnalystR::PerformPSEA(mSet, lib_code, "current",
                                                 minLib = 3, permNum = n_perm)

            # Extract result table — slot name differs by algorithm
            tbl <- switch(alg,
                mummichog  = mSet$mummi.resmat,
                gsea_peaks = mSet$gsea.resmat,
                integ_peaks = mSet$integ.resmat
            )
            if (is.null(tbl)) tbl <- mSet$mummi.resmat  # fallback

            if (!is.null(tbl)) {
                tbl <- as.data.frame(tbl, stringsAsFactors = FALSE)
                tbl$organism <- organism
                tbl$method   <- result_key
                # Standardize p-value column name
                pv_col <- intersect(c("Gamma.Adjusted.Pval", "pval", "p.value",
                                      "Adjusted.Pval"), names(tbl))
                if (length(pv_col)) {
                    tbl$p_value <- as.numeric(tbl[[pv_col[1]]])
                    tbl <- tbl[order(tbl$p_value, na.last = TRUE), ]
                }
            }
            tbl
        }, error = function(e) {
            warning("MetaboAnalystR (", alg, ", ", organism, ") failed: ", e$message)
            NULL
        })
        results[[result_key]] <- res
    }
    results
}


# ==== MUMMICHOG INPUT PREPARATION ============================================

# MetaboAnalystR canonical adduct names (from peaks_to_function.R new_adduct_mzlist())
# These are the exact Ion_Name strings used in pos_adduct.qs / neg_adduct.qs.
.MAR_NEG_ADDUCTS <- c(
    "M-H [1-]", "M-2H [2-]", "M-3H [3-]",
    "M-H2O-H [1-]", "M-H+O [1-]",
    "M+K-2H [1-]", "M+Na-2H [1-]",
    "M+Cl [1-]", "M+Cl37 [1-]",
    "M+FA-H [1-]", "M+Hac-H [1-]",
    "M+Br [1-]", "M+Br81 [1-]",
    "M+TFA-H [1-]", "M+ACN-H [1-]",
    "M+HCOO [1-]", "M+CH3COO [1-]",
    "2M-H [1-]", "2M+FA-H [1-]", "2M+Hac-H [1-]", "3M-H [1-]",
    "M(C13)-H [1-]", "M(S34)-H [1-]", "M(Cl37)-H [1-]",
    "M-CO2-H [1-]"
)

.MAR_POS_ADDUCTS <- c(
    "M+H [1+]", "M+2H [2+]", "M+3H [3+]",
    "M+Na [1+]", "M+K [1+]",
    "M+H+Na [2+]", "M+2Na [2+]",
    "M-H2O+H [1+]", "M-2H2O+H [1+]",
    "M+NH4 [1+]", "M+CH3OH+H [1+]",
    "M+ACN+H [1+]", "M+ACN+Na [1+]",
    "M+2ACN+H [1+]", "M+IPA+H [1+]",
    "M+DMSO+H [1+]", "M+FA+H [1+]",
    "2M+H [1+]", "2M+Na [1+]", "2M+ACN+H [1+]",
    "M(C13)+H [1+]", "M(C13)+Na [1+]",
    "M(S34)+H [1+]", "M(Cl37)+H [1+]",
    "2M+NH4 [1+]"
)

#' Canonicalize an adduct core string for order-insensitive comparison
#'
#' Compound Discoverer and MetaboAnalystR don't always write multi-modifier
#' adducts in the same token order — e.g. CD's "M-H-H2O" vs MAR's canonical
#' "M-H2O-H", or CD's "M-2H+K" vs MAR's "M+K-2H". Both name the same physical
#' adduct, so naive string equality misses the match and silently falls back
#' to the generic primary ion. This splits off the leading "M"/"2M"/"3M" and
#' sorts the remaining signed modifier tokens (radix order, locale-independent)
#' so equivalent adducts compare equal regardless of how they were written.
#' Also folds a couple of common alternate spellings (MeOH/CH3OH) to one form.
.canon_adduct_core <- function(core_nb) {
    s <- gsub("MeOH", "CH3OH", core_nb, fixed = TRUE)
    m_prefix <- regmatches(s, regexpr("^[0-9]*M", s))
    if (length(m_prefix) == 0 || !nzchar(m_prefix)) return(s)
    rest <- substring(s, nchar(m_prefix) + 1)
    if (!nzchar(rest)) return(m_prefix)
    toks <- regmatches(rest, gregexpr("[+-][^+-]+", rest))[[1]]
    if (length(toks) == 0) return(s)
    paste0(m_prefix, paste(sort(toks, method = "radix"), collapse = ""))
}

#' Map a Compound Discoverer "Reference Ion" string to a MetaboAnalystR adduct name
#'
#' CD exports adducts like "[M+H]+1", "[M-H]-1", "[M+Na]+1", "[M+2H]2+", etc.
#' This function:
#'   1. Parses the CD string to extract the core adduct ([M+X]) and charge
#'   2. Infers polarity from the charge sign
#'   3. Returns the closest MetaboAnalystR canonical adduct name
#'   4. Falls back to the generic M+H [1+] / M-H [1-] primary ion when no match
#'
#' @param x Character vector of Reference Ion strings.
#' @return Named list with elements:
#'   - adduct   : MetaboAnalystR canonical adduct string
#'   - polarity : "positive" or "negative"
map_reference_ion <- function(x) {
    x <- trimws(as.character(x))

    # ---- Step 1: normalise the CD string to a canonical key ----------------
    # Handle various CD formats:
    #   [M+H]+1   -> core=[M+H]  charge=+1
    #   [M-H]-1   -> core=[M-H]  charge=-1
    #   [M+2H]2+  -> core=[M+2H] charge=+2
    #   [M+Na]+   -> core=[M+Na] charge=+1

    # Extract sign and magnitude: look for trailing +N or -N (in any order)
    sign_char <- ifelse(grepl("\\+", gsub("\\[.*?\\]", "", x)), "+", "-")
    charge_n  <- as.integer(
        sub(".*([0-9]+).*", "\\1",
            regmatches(x, regexpr("[0-9]+$|[0-9]+[+-]$|[+-][0-9]+$", x)))
    )
    charge_n[is.na(charge_n)] <- 1L

    # Polarity from sign
    polarity <- ifelse(sign_char == "+", "positive", "negative")

    # Extract the bracketed core, e.g. "[M+H]", "[M+Na]", "[M+2H]"
    core_match <- regmatches(x, regexpr("\\[.*?\\]", x))
    core <- ifelse(length(core_match) > 0, core_match, NA_character_)
    # Vectorise
    core <- vapply(x, function(xi) {
        m <- regmatches(xi, regexpr("\\[.*?\\]", xi))
        if (length(m)) m else NA_character_
    }, character(1))

    # Strip outer brackets: [M+H] -> M+H
    core_nb <- sub("^\\[", "", sub("\\]$", "", core))

    # ---- Step 2: build the MAR-style key, e.g. "M+H [1+]" -----------------
    charge_label <- ifelse(
        sign_char == "+",
        paste0("[", charge_n, "+]"),
        paste0("[", charge_n, "-]")
    )
    mar_candidate <- paste0(core_nb, " ", charge_label)

    # ---- Step 3: look up in the canonical lists ----------------------------
    all_adducts  <- c(.MAR_POS_ADDUCTS, .MAR_NEG_ADDUCTS)

    adduct_out <- vapply(seq_along(x), function(i) {
        if (is.na(core[i])) {
            return(ifelse(polarity[i] == "positive", "M+H [1+]", "M-H [1-]"))
        }

        # Exact match first
        if (mar_candidate[i] %in% all_adducts) return(mar_candidate[i])

        # Fuzzy match: compare core_nb (ignore charge label spacing differences)
        pool <- if (polarity[i] == "positive") .MAR_POS_ADDUCTS else .MAR_NEG_ADDUCTS
        pool_core <- sub(" \\[.*\\]$", "", pool)  # strip " [1+]" etc.
        hit <- which(pool_core == core_nb[i])
        if (length(hit)) return(pool[hit[1]])

        # Order-insensitive match — same modifiers, different token order
        # (e.g. CD "M-H-H2O" vs MAR "M-H2O-H")
        pool_canon <- vapply(pool_core, .canon_adduct_core, character(1))
        hit_canon  <- which(pool_canon == .canon_adduct_core(core_nb[i]))
        if (length(hit_canon)) return(pool[hit_canon[1]])

        # Partial core match — strip isotope labels, try again
        # e.g. "(C13)" in core_nb -> remove for matching
        core_plain <- gsub("\\(C13\\)|\\(S34\\)|\\(Cl37\\)", "", core_nb[i])
        hit2 <- which(pool_core == core_plain)
        if (length(hit2)) return(pool[hit2[1]])

        # Fall back to primary ion
        if (polarity[i] == "positive") "M+H [1+]" else "M-H [1-]"
    }, character(1))

    list(adduct = adduct_out, polarity = polarity)
}


#' Extract polarity from a Reference Ion string (fast, no full mapping needed)
#'
#' Returns "positive" if the string contains a + charge, "negative" if -.
#' Used when only polarity filtering is needed, not full adduct mapping.
adduct_polarity <- function(x) {
    x <- trimws(as.character(x))
    # Charge sign appears outside brackets: [M+H]+1, [M-H]-1, [M+2H]2+, etc.
    outside <- gsub("\\[.*?\\]", "", x)
    ifelse(grepl("\\+", outside), "positive",
           ifelse(grepl("-", outside), "negative", NA_character_))
}


#' Prepare mummichog input file from DE results + annotations
#'
#' @param de_res     data.frame with columns: feature_id, logFC, P.Value.
#' @param row_data   data.frame with feature annotations (must have m/z and RT).
#' @param config     Pipeline config list.
#' @param output_dir Directory for input file.
#' @param polarity   Optional filter: "positive", "negative", or NULL for all.
#' @return Path to the mummichog input TSV file, or NULL if no features remain.
prepare_mummichog_input <- function(de_res, row_data, config, output_dir,
                                    polarity = NULL) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    # Find m/z column
    mz_col <- NULL
    for (candidate in c("m/z", "mz", "m.z", "MZ", "Mass", "m.z.")) {
        if (candidate %in% colnames(row_data)) { mz_col <- candidate; break }
    }
    if (is.null(mz_col)) {
        mz_idx <- grep("^m[./]z", colnames(row_data), ignore.case = TRUE)
        if (length(mz_idx) > 0) mz_col <- colnames(row_data)[mz_idx[1]]
    }
    if (is.null(mz_col)) stop("No m/z column found in row_data. Columns: ",
                               paste(colnames(row_data), collapse = ", "))

    # Find RT column
    rt_col <- NULL
    for (candidate in c("RT [min]", "rt", "RT", "retention_time", "RetentionTime",
                         "RT..min.", "RT.min.")) {
        if (candidate %in% colnames(row_data)) { rt_col <- candidate; break }
    }
    if (is.null(rt_col)) {
        rt_idx <- grep("^RT|retention", colnames(row_data), ignore.case = TRUE)
        if (length(rt_idx) > 0) rt_col <- colnames(row_data)[rt_idx[1]]
    }
    if (is.null(rt_col)) stop("No retention time column found in row_data. Columns: ",
                               paste(colnames(row_data), collapse = ", "))

    # Find Reference Ion column for adduct information
    ref_ion_col <- NULL
    for (candidate in c("Reference Ion", "Reference.Ion", "ReferenceIon", "ref_ion",
                         "adduct", "Adduct", "Ion")) {
        if (candidate %in% colnames(row_data)) { ref_ion_col <- candidate; break }
    }

    # Ensure feature_id column
    if (!"feature_id" %in% colnames(row_data)) {
        row_data$feature_id <- if ("Metabolite" %in% colnames(row_data))
            row_data$Metabolite else rownames(row_data)
    }

    # Select annotation columns to merge
    ann_cols <- c("feature_id", mz_col, rt_col)
    if (!is.null(ref_ion_col)) ann_cols <- c(ann_cols, ref_ion_col)
    if ("Name" %in% colnames(row_data)) ann_cols <- c(ann_cols, "Name")
    # Identification level (2026-11-18): carried through to the compound-
    # matching table so each mummichog signal shows its Level (1-5).
    lvl_col <- intersect(c("identification_level", "Level"), colnames(row_data))[1]
    if (!is.na(lvl_col)) ann_cols <- c(ann_cols, lvl_col)
    merged <- merge(de_res, row_data[, unique(ann_cols), drop = FALSE], by = "feature_id")

    # Map Reference Ion strings to MetaboAnalystR canonical adduct names + polarity
    if (!is.null(ref_ion_col)) {
        mapped          <- map_reference_ion(merged[[ref_ion_col]])
        merged$adduct   <- mapped$adduct
        merged$polarity <- mapped$polarity
    } else {
        merged$adduct   <- NA_character_
        merged$polarity <- NA_character_
    }

    # Filter by polarity when requested (mixed-mode split)
    if (!is.null(polarity)) {
        keep <- !is.na(merged$polarity) & merged$polarity == polarity
        merged <- merged[keep, , drop = FALSE]
        if (nrow(merged) == 0) {
            message("Mummichog: no features with ", polarity, " adducts — skipping")
            return(NULL)
        }
        message("Mummichog (", polarity, "): ", nrow(merged), " features")
    }

    # Build mummichog CLI input: mz, retention_time, p_value, t-score are the
    # 4 columns the CLI itself reads (positional — must stay columns 1-4).
    # feature_id/adduct/Name are extra columns carried through for the native
    # engine (map_mz_to_neutral() restricting to the known adduct) and for the
    # compound-matching table output; the CLI path ignores them.
    rt_values <- if (!is.null(rt_col) && rt_col %in% colnames(merged)) {
        as.numeric(merged[[rt_col]])
    } else {
        rep(0, nrow(merged))
    }
    input_df <- data.frame(
        `m.z`            = as.numeric(merged[[mz_col]]),
        `retention_time` = rt_values,
        `p.value`        = merged$P.Value,
        `t.score`        = merged$logFC,
        `feature_id`     = merged$feature_id,
        `adduct`         = merged$adduct,
        `Name`           = if ("Name" %in% colnames(merged)) merged$Name else NA_character_,
        `Level`          = {
            lc <- if (is.na(lvl_col)) NA_character_ else
                intersect(c(paste0(lvl_col, ".y"), lvl_col), colnames(merged))[1]
            if (!is.na(lc)) suppressWarnings(as.integer(merged[[lc]])) else NA_integer_
        },
        check.names = FALSE
    )

    input_df <- input_df[complete.cases(input_df[, 1:3]), ]
    # Names with embedded line breaks/tabs (CD exports some long lipid names
    # that way) break the quote-free TSV below -> flatten them (2026-11-18).
    for (.cc in c("Name", "feature_id", "adduct"))
        input_df[[.cc]] <- gsub("[\r\n\t]+", " ", input_df[[.cc]])

    # Log adduct mapping summary
    if (!is.null(ref_ion_col) && nrow(input_df) > 0) {
        adduct_counts <- sort(table(merged$adduct[complete.cases(merged[, c(mz_col, "P.Value")])]),
                              decreasing = TRUE)
        top_adducts <- utils::head(adduct_counts, 8)
        message("Mummichog adduct mapping (top): ",
                paste(names(top_adducts), top_adducts, sep = "=", collapse = ", "))
        n_fallback <- sum(merged$adduct %in% c("M+H [1+]", "M-H [1-]") &
                          !grepl("M[+-]H", merged[[ref_ion_col]]), na.rm = TRUE)
        if (n_fallback > 0)
            message("  ", n_fallback, " feature(s) used fallback primary ion")
    }

    suffix <- if (!is.null(polarity)) paste0("_", polarity) else ""
    out_file <- file.path(output_dir, paste0("mummichog_input", suffix, ".tsv"))
    write.table(input_df, out_file, sep = "\t", row.names = FALSE, quote = FALSE)
    message("Mummichog input file: ", out_file, " (", nrow(input_df), " features)")
    out_file
}


# ==== MUMMICHOG EXECUTION ====================================================

#' Run mummichog for one organism model
#'
#' @param input_file   Path to mummichog input TSV.
#' @param model_file   Path to organism JSON model.
#' @param output_dir   Directory for mummichog outputs.
#' @param organism     Organism label for output naming.
#' @param config       Pipeline config (for p_cutoff, permutations, etc.).
#' @param python_bin   Path to Python binary in mummichog virtualenv.
#' @param mode_override If non-NULL, overrides the ionization_mode from config.
#'                      Used when the orchestrator has already split mixed data
#'                      into separate positive/negative input files.
#' @return list(table = data.frame, method = "mummichog", organism = organism)
run_mummichog_organism <- function(input_file, model_file, output_dir,
                                   organism, config, python_bin,
                                   mode_override = NULL) {
    org_label <- gsub("_+", "_", gsub("[^a-zA-Z0-9_-]", "_", gsub("[+]", "_", organism)))
    org_label <- gsub("_$", "", org_label)
    work_dir  <- file.path(output_dir, paste0("run_", org_label))
    dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)

    mummi_cfg <- config$modes$metabolomics$enrichment$mummichog %||% list()
    p_cutoff     <- mummi_cfg$p_cutoff %||% 0.05
    n_perm       <- mummi_cfg$n_permutations %||% 100
    ppm          <- mummi_cfg$tolerance_ppm %||% 10
    ion_mode     <- mode_override %||% mummi_cfg$ionization_mode %||% "pos_default"

    # Map ionization mode to a valid mummichog --mode flag.
    # "mixed" is handled at the orchestrator level (split into pos/neg runs)
    # so it should never reach here — default to pos_default if it does.
    mode_flag <- switch(
        tolower(as.character(ion_mode)),
        "positive"    = "positive",
        "pos_default" = "pos_default",
        "negative"    = "negative",
        "neg_default" = "neg_default",
        "pos_waters"  = "pos_waters",
        "neg_waters"  = "neg_waters",
        "pos_default"   # safe default (covers "mixed" reaching here accidentally)
    )

    out_id <- paste0("mcg_", org_label)

    # Build command using the mummichog CLI entry point
    scripts_dir <- dirname(python_bin)
    mummi_bin <- if (file.exists(file.path(scripts_dir, "mummichog.exe"))) {
        file.path(scripts_dir, "mummichog.exe")
    } else if (file.exists(file.path(scripts_dir, "mummichog"))) {
        file.path(scripts_dir, "mummichog")
    } else {
        file.path(scripts_dir, "mummichog")
    }
    cmd <- sprintf(
        "%s -f %s -n %s -o %s -k %s --mode %s -u %d -p %d -c %s",
        shQuote(mummi_bin),
        shQuote(normalizePath(input_file)),
        shQuote(normalizePath(model_file)),
        shQuote(out_id),
        shQuote(normalizePath(work_dir)),
        mode_flag,
        ppm,
        n_perm,
        as.character(p_cutoff)
    )

    message("Running mummichog for ", organism, "...")
    message("  Command: ", cmd)

    result <- system(cmd, intern = TRUE, ignore.stderr = FALSE)
    message("  mummichog completed")

    # Parse output — mummichog creates a timestamped directory: {timestamp}.{out_id}
    # Find the most recent output directory matching the out_id pattern
    result_dirs <- list.dirs(work_dir, recursive = FALSE)
    result_dirs <- result_dirs[grepl(paste0("\\.", out_id, "$"), result_dirs)]
    if (length(result_dirs) == 0) {
        # Fallback: look for any directory with tables/
        result_dirs <- list.dirs(work_dir, recursive = FALSE)
        result_dirs <- result_dirs[file.exists(file.path(result_dirs, "tables"))]
    }
    if (length(result_dirs) == 0) {
        warning("No mummichog output directory found for ", organism, " in ", work_dir)
        return(NULL)
    }
    # Use the most recent one
    results_dir <- result_dirs[order(file.info(result_dirs)$mtime, decreasing = TRUE)][1]

    pathway_tsv <- list.files(file.path(results_dir, "tables"),
                              pattern = "mcg_pathwayanalysis.*\\.tsv$",
                              full.names = TRUE)

    if (length(pathway_tsv) == 0) {
        warning("No mummichog pathway results found for ", organism)
        return(NULL)
    }

    pathway_table <- read.delim(pathway_tsv[1], stringsAsFactors = FALSE,
                                check.names = FALSE)

    # Replace pathway IDs with human-readable names from the GMT model file
    if ("pathway" %in% colnames(pathway_table) && file.exists(model_file)) {
        tryCatch({
            model_json <- jsonlite::read_json(model_file)
            pw_names <- setNames(
                vapply(model_json$list_of_pathways, function(p) p$name %||% p$id, character(1)),
                vapply(model_json$list_of_pathways, function(p) p$id, character(1))
            )
            matched <- pw_names[pathway_table$pathway]
            use_name <- !is.na(matched) & matched != ""
            pathway_table$pathway[use_name] <- matched[use_name]
        }, error = function(e) {
            message("  Note: could not map pathway IDs to names: ", e$message)
        })
    }

    # Standardize column names
    colnames(pathway_table) <- gsub("^p-value$", "p_value",
                                    gsub(" ", "_", colnames(pathway_table)))
    if (!"p_value" %in% colnames(pathway_table) && "p.value" %in% colnames(pathway_table))
        colnames(pathway_table)[colnames(pathway_table) == "p.value"] <- "p_value"

    # Add FDR
    if ("p_value" %in% colnames(pathway_table)) {
        pathway_table$FDR <- p.adjust(as.numeric(pathway_table$p_value), method = "BH")
    }

    # Add organism column
    pathway_table$organism <- organism

    # Sort by p-value
    if ("p_value" %in% colnames(pathway_table)) {
        pathway_table <- pathway_table[order(as.numeric(pathway_table$p_value)), ]
    }

    list(
        table    = pathway_table,
        method   = "mummichog",
        organism = organism,
        out_dir  = results_dir
    )
}


# ==== ORCHESTRATOR ============================================================

#' Run mummichog enrichment for all configured organisms
#'
#' Routes each organism to MetaboAnalystR (if supported + installed) or to the
#' Python CLI with a model built from a GMT file (if provided) or from KEGG.
#'
#' Result structure per organism:
#'   list(mummichog = df, gsea = df, integrated = df)
#' For CLI-only organisms, gsea and integrated are NULL.
#'
#' @param pre     Preprocessing results (expr_work, meta, row_data).
#' @param de_res  DE results list (from mod_metabolomics_de).
#' @param config  Full pipeline config.
#' @param out_dir Output directory for the metabolomics mode.
#' @return list(results = named list per organism, organisms = character vector)
run_mummichog_all <- function(pre, de_res, config, out_dir) {
    mummi_cfg <- config$modes$metabolomics$enrichment$mummichog %||% list()

    if (!isTRUE(mummi_cfg$enabled)) {
        message("mummichog: disabled — skipping")
        return(NULL)
    }

    # Resolve organism list
    organisms <- mummi_cfg$organisms
    if (is.null(organisms) || length(organisms) == 0) {
        metab_org <- config$modes$metabolomics$organism %||% NULL
        kegg_map  <- c("Homo sapiens" = "hsa", "Mus musculus" = "mmu",
                       "Rattus norvegicus" = "rno", "Danio rerio" = "dre",
                       "Caenorhabditis elegans" = "cel",
                       "Drosophila melanogaster" = "dme",
                       "Saccharomyces cerevisiae" = "sce",
                       "Apis mellifera" = "ame", "Escherichia coli" = "eco",
                       "Oreochromis niloticus" = "oni")
        if (!is.null(metab_org) && metab_org %in% names(kegg_map)) {
            organisms <- kegg_map[[metab_org]]
            message("mummichog: derived organism '", organisms, "' from config")
        } else {
            organisms <- "hsa"
            message("mummichog: defaulting to hsa (human)")
        }
    }
    if (is.list(organisms)) organisms <- unlist(organisms)

    mummi_dir  <- file.path(out_dir, "mummichog_enrichment")
    model_dir  <- file.path(mummi_dir, "models")
    dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

    ion_mode <- mummi_cfg$ionization_mode %||% "pos_default"
    is_mixed <- tolower(as.character(ion_mode)) == "mixed"

    # Extract DE table
    de_table <- NULL
    if (!is.null(de_res$de_tables) && length(de_res$de_tables) > 0) {
        de_table <- de_res$de_tables[[1]]
    } else if (!is.null(de_res$summary_df)) {
        de_table <- de_res$summary_df
    } else if (is.data.frame(de_res)) {
        de_table <- de_res
    }
    if (is.null(de_table)) {
        warning("mummichog: could not extract DE results table"); return(NULL)
    }

    # Prepare input file(s)
    if (is_mixed) {
        message("mummichog: mixed mode — splitting by polarity")
        input_pos <- prepare_mummichog_input(
            de_res = de_table, row_data = pre$row_data,
            config = config, output_dir = mummi_dir, polarity = "positive")
        input_neg <- prepare_mummichog_input(
            de_res = de_table, row_data = pre$row_data,
            config = config, output_dir = mummi_dir, polarity = "negative")
        input_files <- Filter(Negate(is.null),
                              list(positive = input_pos, negative = input_neg))
    } else {
        input_file <- prepare_mummichog_input(
            de_res = de_table, row_data = pre$row_data,
            config = config, output_dir = mummi_dir)
        input_files <- if (!is.null(input_file)) list(all = input_file) else list()
    }
    if (length(input_files) == 0) {
        warning("mummichog: no input features — skipping"); return(NULL)
    }

    # Resolve GMT file (for CLI fallback model). Pre-existing bug fixed here:
    # file.exists(NULL) errors in this R version, so gmt_file must be checked
    # for NULL/empty before ever reaching file.exists() — the common case
    # (no gmt_file configured, e.g. "gmt_file: null" in YAML) was crashing
    # run_mummichog_all() outright instead of falling back to a KEGG-built model.
    gmt_file <- config$modes$metabolomics$enrichment$gmt_file %||%
                config$modes$metabolomics$enrichment$pathway_db %||% NULL
    if (is.list(gmt_file)) gmt_file <- unlist(gmt_file)
    if (!is.null(gmt_file) && length(gmt_file) > 0) {
        gmt_file <- gmt_file[file.exists(gmt_file)]
    }
    gmt_file <- if (length(gmt_file)) gmt_file[1] else NULL

    # Python env — only needed for the legacy CLI engine; the default
    # "native" engine is pure R and never touches the mummichog venv.
    project_dir <- config$project$dir %||% "."
    python_bin  <- if (identical(tolower(as.character(mummi_cfg$engine %||% "native")), "cli")) {
        tryCatch(ensure_mummichog_env(project_dir), error = function(e) NULL)
    } else {
        NULL
    }

    # Run per organism
    results <- list()

    for (org in organisms) {
        org_label <- gsub("\\+", "_", org)
        # 2026-11-19: MetaboAnalystR only when explicitly requested
        # (engine: "mar"). Before, every MAR-listed organism (mmu, rno, ...)
        # was forced onto MAR, which ignores mixed mode (separate pos/neg runs),
        # has no compound-match / Level table, and failed silently here
        # (empty pathway tables). Default engine "native" now covers all
        # organisms via the KEGG model.
        use_mar <- identical(tolower(as.character(mummi_cfg$engine %||% "native")), "mar")
        mar_supported <- use_mar && org %in% .MAR_SUPPORTED_ORGS
        mar_installed <- requireNamespace("MetaboAnalystR", quietly = TRUE)
        mar_available <- mar_supported && mar_installed

        if (mar_supported && !mar_installed) {
            warning("mummichog: organism '", org, "' requires MetaboAnalystR but it is not installed. ",
                    "Install with: remotes::install_github('xia-lab/MetaboAnalystR', build = FALSE)")
            next
        }

        if (mar_available) {
            # ---- MetaboAnalystR path ----------------------------------------
            message("mummichog: using MetaboAnalystR for ", org)
            # For mixed mode, run once per polarity then merge
            if (is_mixed && length(input_files) > 1) {
                for (pol_name in names(input_files)) {
                    run_label <- paste0(org_label, "_", pol_name)
                    res <- tryCatch(
                        run_mummichog_mar(input_files[[pol_name]], org,
                                          config, file.path(mummi_dir, run_label)),
                        error = function(e) {
                            warning("MAR (", run_label, ") failed: ", e$message)
                            NULL
                        }
                    )
                    results[[run_label]] <- res
                }
            } else {
                res <- tryCatch(
                    run_mummichog_mar(input_files[[1]], org, config,
                                      file.path(mummi_dir, org_label)),
                    error = function(e) {
                        warning("MAR (", org, ") failed: ", e$message)
                        NULL
                    }
                )
                results[[org_label]] <- res
            }

        } else {
            # Build or locate model — needed by both the native and CLI engines
            is_combined <- grepl("\\+", org)
            if (is_combined) {
                parts      <- trimws(strsplit(org, "\\+")[[1]])
                part_files <- lapply(parts, function(p) {
                    if (!is.null(gmt_file) && !p %in% .MAR_SUPPORTED_ORGS) {
                        build_model_from_gmt(gmt_file, model_dir, p)
                    } else {
                        build_kegg_organism_model(p, model_dir)
                    }
                })
                mf <- tryCatch(
                    build_combined_model(Filter(Negate(is.null), part_files),
                                         model_dir, org_label),
                    error = function(e) NULL
                )
            } else if (!is.null(gmt_file)) {
                mf <- tryCatch(
                    build_model_from_gmt(gmt_file, model_dir, org),
                    error = function(e) NULL
                )
            } else {
                mf <- tryCatch(
                    build_kegg_organism_model(org, model_dir),
                    error = function(e) NULL
                )
            }

            if (is.null(mf) || !file.exists(mf)) {
                warning("mummichog: model not available for ", org, " — skipping")
                next
            }

            # engine = "native" (default): R reimplementation that restricts
            # each feature to its known Reference Ion adduct and emits the
            # compound-matching table. engine = "cli": legacy path, calls the
            # real mummichog Python CLI (adduct pool is mode-wide, cannot be
            # restricted per feature; no compound-matching table produced).
            engine <- tolower(as.character(mummi_cfg$engine %||% "native"))

            if (engine == "native") {
                if (is_mixed && !is.null(input_files$positive) && !is.null(input_files$negative)) {
                    message("mummichog: running native mixed-mode for ", org)
                    mixed_res <- tryCatch(
                        run_mummichog_native_mixed(
                            pos_input  = input_files$positive,
                            neg_input  = input_files$negative,
                            model_file = mf,
                            config     = config,
                            output_dir = mummi_dir,
                            organism   = org_label
                        ),
                        error = function(e) {
                            warning("native mixed-mode (", org_label, ") failed: ", e$message)
                            NULL
                        }
                    )
                    results[[paste0(org_label, "_mixed")]] <- mixed_res
                } else {
                    message("mummichog: running native engine (", ion_mode, ") for ", org)
                    native_res <- tryCatch(
                        run_mummichog_native(
                            input_file = input_files[[1]],
                            ion_mode   = ion_mode,
                            model_file = mf,
                            config     = config,
                            output_dir = mummi_dir,
                            organism   = org_label
                        ),
                        error = function(e) {
                            warning("native engine (", org_label, ") failed: ", e$message)
                            NULL
                        }
                    )
                    results[[org_label]] <- native_res
                }
            } else {
                # ---- Legacy Python CLI path (engine = "cli") -----------------
                if (is.null(python_bin)) {
                    warning("mummichog CLI: Python env not available for ", org,
                            " — skipping")
                    next
                }
                for (pol_name in names(input_files)) {
                    run_label <- if (length(input_files) > 1)
                        paste0(org_label, "_", pol_name) else org_label
                    pol_override <- if (pol_name %in% c("positive", "negative"))
                        pol_name else NULL

                    safe_org <- if (length(input_files) > 1)
                        paste0(org_label, "_", pol_name) else org_label

                    res_tbl <- tryCatch(
                        run_mummichog_organism(
                            input_file    = input_files[[pol_name]],
                            model_file    = mf,
                            output_dir    = mummi_dir,
                            organism      = safe_org,
                            config        = config,
                            python_bin    = python_bin,
                            mode_override = pol_override
                        ),
                        error = function(e) {
                            warning("CLI (", run_label, ") failed: ", e$message)
                            NULL
                        }
                    )
                    results[[run_label]] <- list(
                        mummichog   = if (!is.null(res_tbl)) res_tbl$table else NULL,
                        gsea        = NULL,
                        integrated  = NULL
                    )
                }
            }
        }
    }

    list(results = results, organisms = organisms)
}


# ==== NATIVE MIXED-MODE MUMMICHOG =============================================
#
# Full R implementation of mummichog + GSEA for mixed-mode LC-MS data.
# Handles positive and negative features together via adduct-to-neutral-mass
# mapping, compound matching against a KEGG JSON model, permutation-based
# pathway enrichment (mummichog), and rank-based enrichment (GSEA/KS test).
# Replaces the MetaboAnalystR and CLI paths for organisms in the model.

# Adduct definitions: neutral_mass = (mz * charge + delta) / multiplier
.ADDUCT_TABLE <- data.frame(
    name       = c("M+H [1+]","M+Na [1+]","M+K [1+]","M+NH4 [1+]",
                   "M-H2O+H [1+]","M+2H [2+]","M+H+Na [2+]","M+2Na [2+]",
                   "2M+H [1+]","M+ACN+H [1+]","M+CH3OH+H [1+]",
                   "M+3H [3+]","2M+ACN+H [1+]","2M+NH4 [1+]",
                   "M-H [1-]","M+Cl [1-]","M+FA-H [1-]","M+Hac-H [1-]",
                   "2M-H [1-]","M-H2O-H [1-]","M+Na-2H [1-]","M+K-2H [1-]",
                   "M+Br [1-]","M+TFA-H [1-]",
                   "M-2H [2-]","M-CO2-H [1-]"),
    polarity   = c(rep("positive", 14), rep("negative", 10), rep("negative", 2)),
    delta      = c(-1.007276, -22.989218, -38.963158, -18.034164,
                   17.003289, -2.014552, -23.996494, -45.978860,
                   -1.007276, -42.033826, -33.033489,
                   -3.021828, -42.033826, -18.034164,
                   1.007276, -34.969402, -44.998201, -59.013305,
                   1.007276, 19.01839, -21.981942, -37.955882,
                   -78.918885, -113.992864,
                   2.014552, 44.997106),
    charge     = c(1,1,1,1,1,2,2,2,1,1,1, 3,1,1, 1,1,1,1,1,1,1,1,1,1, 2,1),
    multiplier = c(1,1,1,1,1,1,1,1,2,1,1, 1,2,2, 1,1,1,1,2,1,1,1,1,1, 1,1),
    stringsAsFactors = FALSE
)

#' Map m/z features to neutral masses using adduct table
#'
#' @param mz       Numeric vector of m/z values
#' @param polarity Character vector ("positive" or "negative") per feature
#' @param adduct   Character vector of adduct names (or NA to try all)
#' @param ppm      Mass tolerance in ppm
#' @return data.frame: mz, polarity, adduct, neutral_mass (one row per mz×adduct combo)
map_mz_to_neutral <- function(mz, polarity, adduct = NA_character_, ppm = 10) {
    results <- vector("list", length(mz))
    for (i in seq_along(mz)) {
        pol <- tolower(polarity[i])
        if (is.na(pol) || !pol %in% c("positive", "negative")) pol <- "positive"
        pool <- .ADDUCT_TABLE[.ADDUCT_TABLE$polarity == pol, ]
        if (!is.na(adduct[i]) && adduct[i] %in% pool$name) {
            pool <- pool[pool$name == adduct[i], ]
        }
        rows <- lapply(seq_len(nrow(pool)), function(j) {
            neutral <- (mz[i] * pool$charge[j] + pool$delta[j]) / pool$multiplier[j]
            if (neutral > 0) {
                data.frame(feature_idx = i, mz = mz[i], polarity = pol,
                           adduct = pool$name[j], neutral_mass = neutral,
                           stringsAsFactors = FALSE)
            } else NULL
        })
        results[[i]] <- do.call(rbind, Filter(Negate(is.null), rows))
    }
    do.call(rbind, Filter(Negate(is.null), results))
}

#' Match neutral masses to KEGG compounds within ppm tolerance
#'
#' @param neutral_df  Output of map_mz_to_neutral()
#' @param compounds   Named list: id -> list(mw, name, formula)
#' @param ppm         Tolerance
#' @return data.frame with feature_idx, compound_id, compound_name, mw_delta_ppm
match_to_compounds <- function(neutral_df, compounds, ppm = 10) {
    cpd_ids  <- names(compounds)
    cpd_mws  <- vapply(compounds, function(c) c$mw %||% 0, numeric(1))
    cpd_nms  <- vapply(compounds, function(c) c$name %||% c$id, character(1))

    keep <- cpd_mws > 0
    cpd_ids <- cpd_ids[keep]; cpd_mws <- cpd_mws[keep]; cpd_nms <- cpd_nms[keep]

    out <- vector("list", nrow(neutral_df))
    for (i in seq_len(nrow(neutral_df))) {
        nm   <- neutral_df$neutral_mass[i]
        tol  <- nm * ppm / 1e6
        hits <- which(abs(cpd_mws - nm) <= tol)
        if (length(hits) > 0) {
            out[[i]] <- data.frame(
                feature_idx   = neutral_df$feature_idx[i],
                mz            = neutral_df$mz[i],
                polarity      = neutral_df$polarity[i],
                adduct        = neutral_df$adduct[i],
                neutral_mass  = nm,
                compound_id   = cpd_ids[hits],
                compound_name = cpd_nms[hits],
                mw_delta_ppm  = abs(cpd_mws[hits] - nm) / nm * 1e6,
                stringsAsFactors = FALSE
            )
        }
    }
    do.call(rbind, Filter(Negate(is.null), out))
}

#' Run native mixed-mode mummichog + GSEA enrichment
#'
#' @param pos_input  Path to positive-mode input TSV (mz, retention_time, p.value, t.score)
#' @param neg_input  Path to negative-mode input TSV
#' @param model_file Path to KEGG JSON model (from build_model_from_gmt or build_kegg_organism_model)
#' @param config     Pipeline config list
#' @param output_dir Output directory
#' @param organism   Label (e.g. "hsa")
#' @return list(mummichog = df, gsea = df, integrated = NULL)
run_mummichog_native_mixed <- function(pos_input, neg_input, model_file,
                                        config, output_dir, organism = "hsa") {
    if (!requireNamespace("jsonlite", quietly = TRUE))
        stop("jsonlite required")

    mummi_cfg  <- config$modes$metabolomics$enrichment$mummichog %||% list()
    ppm        <- mummi_cfg$tolerance_ppm    %||% 10
    p_cutoff   <- mummi_cfg$p_cutoff         %||% 0.05
    n_perm     <- mummi_cfg$n_permutations   %||% 1000
    min_size   <- 2L

    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    # ---- 1. Load features ----------------------------------------------------
    read_input <- function(path, pol) {
        if (is.null(path) || !file.exists(path)) return(NULL)
        df <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
        nms <- colnames(df)
        # Expect: mz, retention_time (optional), p.value, t.score, and
        # (when written by prepare_mummichog_input()) feature_id/adduct/Name —
        # adduct restricts map_mz_to_neutral() to the single reference-ion
        # adduct Compound Discoverer already assigned, instead of searching
        # every adduct in the polarity's pool for every feature.
        mz_col <- nms[grepl("^m\\.?z$", nms, ignore.case = TRUE)][1]
        rt_col <- nms[grepl("retention.?time", nms, ignore.case = TRUE)][1]
        pv_col <- nms[grepl("p.val", nms, ignore.case = TRUE)][1]
        ts_col <- nms[grepl("t.sc|t_sc|logfc|statistic", nms, ignore.case = TRUE)][1]
        fid_col <- nms[grepl("^feature_id$", nms, ignore.case = TRUE)][1]
        ad_col  <- nms[grepl("^adduct$", nms, ignore.case = TRUE)][1]
        nm_col  <- nms[grepl("^Name$", nms, ignore.case = TRUE)][1]
        lv_col  <- nms[grepl("^Level$", nms, ignore.case = TRUE)][1]
        if (is.na(mz_col) || is.na(pv_col)) return(NULL)
        out <- data.frame(
            mz             = as.numeric(df[[mz_col]]),
            retention_time = if (!is.na(rt_col)) as.numeric(df[[rt_col]]) else NA_real_,
            p_value        = as.numeric(df[[pv_col]]),
            t_score        = if (!is.na(ts_col)) as.numeric(df[[ts_col]]) else 0,
            feature_id     = if (!is.na(fid_col)) as.character(df[[fid_col]]) else NA_character_,
            adduct         = if (!is.na(ad_col)) as.character(df[[ad_col]]) else NA_character_,
            Name           = if (!is.na(nm_col)) as.character(df[[nm_col]]) else NA_character_,
            Level          = if (!is.na(lv_col)) suppressWarnings(as.integer(df[[lv_col]])) else NA_integer_,
            polarity       = pol,
            stringsAsFactors = FALSE
        )
        out[complete.cases(out[, c("mz", "p_value")]), ]
    }

    pos_df <- read_input(pos_input, "positive")
    neg_df <- read_input(neg_input, "negative")
    all_features <- do.call(rbind, Filter(Negate(is.null), list(pos_df, neg_df)))

    if (is.null(all_features) || nrow(all_features) == 0) {
        warning("native mummichog: no features to analyse"); return(NULL)
    }
    message("native mummichog: ", nrow(all_features), " features total (",
            sum(all_features$polarity == "positive"), " pos, ",
            sum(all_features$polarity == "negative"), " neg)")

    # ---- 2. Load KEGG model --------------------------------------------------
    message("native mummichog: loading model from ", basename(model_file))
    model <- jsonlite::read_json(model_file)

    compounds <- setNames(
        lapply(model$list_of_compounds, function(c)
            list(id = c$id, name = c$name %||% c$id,
                 mw  = c$neutral_mono_mass %||% 0,
                 formula = c$neutral_formula %||% "")),
        vapply(model$list_of_compounds, function(c) c$id, character(1))
    )
    compounds <- Filter(function(c) c$mw > 0, compounds)

    pathways <- lapply(model$list_of_pathways, function(pw) {
        rxn_ids <- unlist(pw$list_of_reactions)
        cpd_ids <- unique(unlist(lapply(rxn_ids, function(rid) {
            rxn <- Filter(function(r) r$id == rid, model$list_of_reactions)
            if (length(rxn)) c(unlist(rxn[[1]]$reactants), unlist(rxn[[1]]$products))
        })))
        list(id = pw$id, name = pw$name %||% pw$id, compounds = cpd_ids)
    })
    names(pathways) <- vapply(pathways, function(p) p$id, character(1))

    message("  Model: ", length(compounds), " compounds, ", length(pathways), " pathways")

    # ---- 3. Adduct mapping → neutral masses ----------------------------------
    # Restrict each feature to its known Reference Ion adduct (Compound
    # Discoverer already resolved isotopes/adducts to one representative ion
    # per compound) instead of searching every adduct in the polarity's pool —
    # cuts spurious compound matches. Falls back to searching the full pool
    # for any feature with no/unmapped adduct (e.g. no Reference Ion column).
    n_with_adduct <- sum(!is.na(all_features$adduct))
    message("native mummichog: mapping m/z to neutral masses (ppm=", ppm, "); ",
            n_with_adduct, "/", nrow(all_features),
            " features restricted to their known adduct ...")
    neutral_df <- map_mz_to_neutral(
        mz       = all_features$mz,
        polarity = all_features$polarity,
        adduct   = all_features$adduct,
        ppm      = ppm
    )
    message("  ", nrow(neutral_df), " (feature × adduct) candidates")

    # ---- 4. Match to KEGG compounds ------------------------------------------
    message("native mummichog: matching to KEGG compounds ...")
    matched_df <- match_to_compounds(neutral_df, compounds, ppm = ppm)

    if (is.null(matched_df) || nrow(matched_df) == 0) {
        warning("native mummichog: no features matched any KEGG compound"); return(NULL)
    }

    # Group into empirical compounds: one "EC" per unique (feature, best-adduct)
    matched_df <- matched_df[order(matched_df$feature_idx, matched_df$mw_delta_ppm), ]
    ec_df <- matched_df[!duplicated(matched_df[, c("feature_idx", "compound_id")]), ]

    # Attach p_value and t_score from original features
    ec_df$p_value <- all_features$p_value[ec_df$feature_idx]
    ec_df$t_score <- all_features$t_score[ec_df$feature_idx]

    # Attach feature identity for the compound-matching table output —
    # links each mummichog compound assignment back to the input feature
    # (m/z, RT, feature_id, Name) it came from.
    ec_df$feature_id     <- all_features$feature_id[ec_df$feature_idx]
    ec_df$retention_time <- all_features$retention_time[ec_df$feature_idx]
    ec_df$Name           <- all_features$Name[ec_df$feature_idx]
    ec_df$Level          <- all_features$Level[ec_df$feature_idx]

    sig_cpds  <- unique(ec_df$compound_id[ec_df$p_value < p_cutoff])
    ref_cpds  <- unique(ec_df$compound_id)
    n_sig     <- length(sig_cpds)
    n_ref     <- length(ref_cpds)

    message("  Matched: ", n_ref, " unique compounds in reference, ",
            n_sig, " significant (p<", p_cutoff, ")")

    # ---- 5. Pathway overlap --------------------------------------------------
    pw_cpd_map <- lapply(pathways, function(pw) {
        intersect(pw$compounds, ref_cpds)
    })
    pw_cpd_map <- Filter(function(x) length(x) >= min_size, pw_cpd_map)
    message("  Pathways with >= ", min_size, " matched compounds: ", length(pw_cpd_map))

    if (length(pw_cpd_map) == 0) {
        warning("native mummichog: no pathways with enough matched compounds"); return(NULL)
    }

    # ---- 6. Mummichog permutation test ---------------------------------------
    message("native mummichog: permutation test (", n_perm, " permutations) ...")

    observed_overlap <- vapply(pw_cpd_map, function(pw_cpds)
        length(intersect(pw_cpds, sig_cpds)), integer(1))

    # Permutation: randomly draw n_sig compounds from ref_cpds
    set.seed(42)
    perm_counts <- matrix(0L, nrow = n_perm, ncol = length(pw_cpd_map))
    for (k in seq_len(n_perm)) {
        rand_sig <- sample(ref_cpds, min(n_sig, n_ref))
        perm_counts[k, ] <- vapply(pw_cpd_map, function(pw_cpds)
            length(intersect(pw_cpds, rand_sig)), integer(1))
    }

    p_values <- vapply(seq_along(pw_cpd_map), function(j)
        (sum(perm_counts[, j] >= observed_overlap[j]) + 1) / (n_perm + 1),
        numeric(1))

    mummi_res <- data.frame(
        pathway        = vapply(names(pw_cpd_map), function(id)
                             pathways[[id]]$name %||% id, character(1)),
        pathway_id     = names(pw_cpd_map),
        overlap_size   = observed_overlap,
        pathway_size   = vapply(pw_cpd_map, length, integer(1)),
        p_value        = p_values,
        FDR            = p.adjust(p_values, method = "BH"),
        overlap_compounds = vapply(names(pw_cpd_map), function(id) {
            paste(intersect(pw_cpd_map[[id]], sig_cpds), collapse = ";")
        }, character(1)),
        organism       = organism,
        method         = "mummichog_mixed",
        stringsAsFactors = FALSE
    )
    mummi_res <- mummi_res[order(mummi_res$p_value), ]

    # ---- 7. GSEA (KS-test on t-score ranks) ----------------------------------
    message("native mummichog: GSEA enrichment ...")

    # Map each compound to best t_score across all features
    cpd_tscore <- tapply(ec_df$t_score, ec_df$compound_id, function(x)
        x[which.max(abs(x))])

    ranked_cpds <- names(sort(cpd_tscore, decreasing = TRUE))
    n_ranked    <- length(ranked_cpds)

    gsea_res_list <- lapply(names(pw_cpd_map), function(pw_id) {
        pw_cpds <- intersect(pw_cpd_map[[pw_id]], ranked_cpds)
        if (length(pw_cpds) < min_size) return(NULL)

        hits <- ranked_cpds %in% pw_cpds
        n_hit  <- sum(hits)
        n_miss <- n_ranked - n_hit

        # Running enrichment score (Kolmogorov-Smirnov style)
        scores <- abs(cpd_tscore[ranked_cpds])
        scores[is.na(scores)] <- 0
        hit_score  <- cumsum(ifelse(hits, scores, 0))
        hit_score  <- hit_score / (sum(scores[hits]) + 1e-10)
        miss_score <- cumsum(ifelse(!hits, 1, 0)) / (n_miss + 1e-10)
        es_vec     <- hit_score - miss_score
        es         <- es_vec[which.max(abs(es_vec))]

        # Permutation p-value for GSEA
        n_perm_gsea <- min(n_perm, 500L)
        null_es <- vapply(seq_len(n_perm_gsea), function(k) {
            rand_idx <- sample(n_ranked, n_hit)
            h <- seq_len(n_ranked) %in% rand_idx
            hs <- cumsum(ifelse(h, scores, 0)) /
                  (sum(scores[rand_idx]) + 1e-10)
            ms <- cumsum(ifelse(!h, 1, 0)) / ((n_ranked - n_hit) + 1e-10)
            ev <- hs - ms; ev[which.max(abs(ev))]
        }, numeric(1))

        pv <- (sum(if (es >= 0) null_es >= es else null_es <= es) + 1) /
              (n_perm_gsea + 1)

        data.frame(
            pathway       = pathways[[pw_id]]$name %||% pw_id,
            pathway_id    = pw_id,
            ES            = es,
            overlap_size  = n_hit,
            pathway_size  = length(pw_cpd_map[[pw_id]]),
            p_value       = pv,
            organism      = organism,
            method        = "gsea_mixed",
            stringsAsFactors = FALSE
        )
    })

    gsea_res <- do.call(rbind, Filter(Negate(is.null), gsea_res_list))
    if (!is.null(gsea_res) && nrow(gsea_res) > 0) {
        gsea_res$FDR <- p.adjust(gsea_res$p_value, method = "BH")
        gsea_res     <- gsea_res[order(gsea_res$p_value), ]
    }

    # ---- 8. Save results -----------------------------------------------------
    write.csv(mummi_res, file.path(output_dir, paste0(organism, "_mummichog_mixed.csv")),
              row.names = FALSE)
    if (!is.null(gsea_res) && nrow(gsea_res) > 0)
        write.csv(gsea_res, file.path(output_dir, paste0(organism, "_gsea_mixed.csv")),
                  row.names = FALSE)

    # Compound-matching table: for each input feature (m/z, RT), what mummichog
    # assigned it to (adduct used, matched KEGG compound, mass error). One row
    # per (feature, compound) match — a feature can match >1 compound within
    # ppm tolerance.
    compound_matches <- ec_df[, intersect(
        c("feature_id", "Name", "Level", "mz", "retention_time", "polarity", "adduct",
          "neutral_mass", "compound_id", "compound_name", "mw_delta_ppm",
          "p_value", "t_score"),
        colnames(ec_df)
    )]
    compound_matches <- compound_matches[order(compound_matches$feature_id,
                                               compound_matches$mw_delta_ppm), ]
    write.csv(compound_matches,
              file.path(output_dir, paste0(organism, "_compound_matches.csv")),
              row.names = FALSE)

    n_sig_mcg  <- sum(mummi_res$FDR < 0.05, na.rm = TRUE)
    n_sig_gsea <- if (!is.null(gsea_res)) sum(gsea_res$FDR < 0.05, na.rm = TRUE) else 0
    message("native mummichog complete: ", nrow(mummi_res), " pathways tested, ",
            n_sig_mcg, " significant (mummichog FDR<0.05), ",
            n_sig_gsea, " significant (GSEA FDR<0.05); ",
            nrow(compound_matches), " feature-compound matches written to ",
            basename(file.path(output_dir, paste0(organism, "_compound_matches.csv"))))

    list(mummichog = mummi_res, gsea = gsea_res, integrated = NULL,
         compound_matches = compound_matches)
}


#' Run the native R mummichog + GSEA engine for any ionization mode
#'
#' Thin wrapper over run_mummichog_native_mixed() that also covers
#' single-polarity acquisitions (ionization_mode = positive/pos_default/
#' pos_waters or negative/neg_default/neg_waters), not just "mixed". For a
#' single-polarity run, every feature in `input_file` is treated as that one
#' polarity (matching mummichog CLI semantics: --mode picks one adduct pool
#' for the whole run) — the per-row polarity guess from Reference Ion is only
#' used to split "mixed" data, never to re-sort a single-polarity file.
#'
#' @param input_file Path to the mummichog input TSV (single polarity).
#' @param ion_mode   Configured ionization_mode string (not "mixed").
#' @param model_file Path to KEGG JSON model.
#' @param config     Pipeline config list.
#' @param output_dir Output directory.
#' @param organism   Label (e.g. "hsa").
#' @return list(mummichog, gsea, integrated, compound_matches) or NULL.
run_mummichog_native <- function(input_file, ion_mode, model_file, config,
                                  output_dir, organism = "hsa") {
    pol <- if (grepl("^pos", tolower(as.character(ion_mode)))) "positive" else "negative"
    if (pol == "positive") {
        run_mummichog_native_mixed(pos_input = input_file, neg_input = NULL,
                                   model_file = model_file, config = config,
                                   output_dir = output_dir, organism = organism)
    } else {
        run_mummichog_native_mixed(pos_input = NULL, neg_input = input_file,
                                   model_file = model_file, config = config,
                                   output_dir = output_dir, organism = organism)
    }
}


# ==== PLOTTING ================================================================

#' Barplot for mummichog pathway results
#'
#' @param table   data.frame from mummichog pathway results.
#' @param top_n   Number of top pathways to show.
#' @param title   Plot title.
#' @return ggplot object.
plot_mummichog_barplot <- function(table, top_n = 20, title = "Mummichog Pathway Enrichment") {
    if (!requireNamespace("ggplot2", quietly = TRUE)) return(NULL)
    if (is.null(table) || nrow(table) == 0) return(NULL)

    # Use p_value or p-value column
    pval_col <- intersect(c("p_value", "p-value"), colnames(table))
    if (length(pval_col) == 0) return(NULL)

    df <- table
    df$pval <- as.numeric(df[[pval_col[1]]])
    df$neg_log10p <- -log10(pmax(df$pval, 1e-10))
    df <- utils::head(df[order(df$pval), ], top_n)

    df$pathway <- factor(df$pathway, levels = rev(df$pathway))

    ggplot2::ggplot(df, ggplot2::aes(x = neg_log10p, y = pathway)) +
        ggplot2::geom_col(fill = "#2980B9", alpha = 0.85) +
        ggplot2::labs(x = expression(-log[10](p-value)), y = NULL,
                      title = title) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
}


#' Lollipop plot for mummichog pathway results
#'
#' @param table   data.frame from mummichog pathway results.
#' @param top_n   Number of top pathways.
#' @param title   Plot title.
#' @return ggplot object.
plot_mummichog_lollipop <- function(table, top_n = 20,
                                    title = "Mummichog Pathway Enrichment") {
    if (!requireNamespace("ggplot2", quietly = TRUE)) return(NULL)
    if (is.null(table) || nrow(table) == 0) return(NULL)

    pval_col <- intersect(c("p_value", "p-value"), colnames(table))
    if (length(pval_col) == 0) return(NULL)

    size_col <- intersect(c("overlap_size"), colnames(table))

    df <- table
    df$pval <- as.numeric(df[[pval_col[1]]])
    df$neg_log10p <- -log10(pmax(df$pval, 1e-10))
    if (length(size_col) > 0) {
        df$hits <- as.numeric(df[[size_col[1]]])
    } else {
        df$hits <- 1
    }
    df <- utils::head(df[order(df$pval), ], top_n)
    df$pathway <- factor(df$pathway, levels = rev(df$pathway))

    ggplot2::ggplot(df, ggplot2::aes(x = neg_log10p, y = pathway)) +
        ggplot2::geom_segment(ggplot2::aes(xend = 0, yend = pathway),
                              color = "#7F8C8D") +
        ggplot2::geom_point(ggplot2::aes(size = hits), color = "#E74C3C",
                            alpha = 0.8) +
        ggplot2::scale_size_continuous(range = c(3, 10), name = "Overlap size") +
        ggplot2::labs(x = expression(-log[10](p-value)), y = NULL,
                      title = title) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
}


#' Cross-organism comparison heatmap
#'
#' Shows which pathways are significant across different organism models.
#'
#' @param results_list Named list of mummichog result lists (one per organism).
#' @param fdr_cutoff   FDR threshold for marking significance.
#' @return ggplot object.
plot_mummichog_organism_heatmap <- function(results_list, fdr_cutoff = 0.1) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) return(NULL)

    # Collect all pathways and their p-values per organism
    all_data <- list()
    for (org in names(results_list)) {
        res <- results_list[[org]]
        if (is.null(res) || is.null(res$table)) next
        tbl <- res$table
        pval_col <- intersect(c("p_value", "p-value"), colnames(tbl))
        if (length(pval_col) == 0) next

        # Strip organism prefix from combined model pathway names
        pathway_names <- tbl$pathway
        pathway_names <- sub("^\\[(AME|ECO)\\] ", "", pathway_names)

        all_data[[org]] <- data.frame(
            pathway  = pathway_names,
            organism = org,
            pval     = as.numeric(tbl[[pval_col[1]]]),
            stringsAsFactors = FALSE
        )
    }

    if (length(all_data) == 0) return(NULL)
    combined <- do.call(rbind, all_data)
    combined$neg_log10p <- -log10(pmax(combined$pval, 1e-10))

    # Keep only pathways significant in at least one organism
    sig_pathways <- unique(combined$pathway[combined$pval < fdr_cutoff])
    if (length(sig_pathways) == 0) {
        # Fall back to top 20 by min p-value
        pw_min_p <- tapply(combined$pval, combined$pathway, min)
        sig_pathways <- names(sort(pw_min_p))[seq_len(min(20, length(pw_min_p)))]
    }

    combined <- combined[combined$pathway %in% sig_pathways, ]

    ggplot2::ggplot(combined,
                    ggplot2::aes(x = organism, y = pathway, fill = neg_log10p)) +
        ggplot2::geom_tile(color = "white") +
        ggplot2::scale_fill_gradient(low = "#EBF5FB", high = "#1A5276",
                                     name = expression(-log[10](p))) +
        ggplot2::labs(x = "Organism model", y = NULL,
                      title = "Mummichog: Cross-Organism Pathway Comparison") +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(
            axis.text.y = ggplot2::element_text(size = 9),
            plot.title = ggplot2::element_text(face = "bold")
        )
}
