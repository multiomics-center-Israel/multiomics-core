# R/domain/multiomics/00b_bundle_inputs.R
#
# Integration input from omics bundles (MVP WP3). Bundle mode
# (modes.multiomics.bundles) reads finished, immutable bundles written by
# separate single-omics runs (R/core/20_omics_bundle.R) instead of the
# single-omics targets of the same run. This file only builds inputs: the
# selected bundles, the sample links, the contrast correspondence, a
# union-sample MultiAssayExperiment and standardized DE tables. Nothing is
# recomputed, no feature space is harmonised and no engine runs.
#
# Error messages give counts, omics and contrast/organism names -- never sample
# IDs or data values.

# Bundle omics name -> MAE assay name, and -> single-omics mode key.
.BUNDLE_ASSAY    <- c(rnaseq = "transcriptomics", proteomics = "proteomics",
                      metabolomics = "metabolomics", lipidomics = "lipidomics")
.BUNDLE_MODE_KEY <- c(rnaseq = "rna", proteomics = "proteomics",
                      metabolomics = "metabolomics", lipidomics = "lipidomics")


#' Directories of the selected bundles
#'
#' A path is taken as given when absolute (POSIX, home, Windows drive or UNC),
#' otherwise it is resolved under \code{<project.dir>/<paths.out>}, where
#' \code{write_omics_bundle()} puts them. The absolute-path rule is
#' \code{resolve_input_path()}'s, reused with \code{paths.out} as its base.
#'
#' @param config Validated config with \code{modes.multiomics.bundles}.
#' @return Named character vector, omics -> bundle directory, in config order.
resolve_bundle_paths <- function(config) {
    sel <- config$modes$multiomics$bundles
    out_cfg <- config
    out_cfg$paths$raw <- config$paths$out %||% "outputs"
    vapply(sel, function(p) resolve_input_path(out_cfg, p), character(1))
}

#' Path of the sample mapping file, or NULL when none is configured
#'
#' @param config Validated config.
#' @return One path (resolved like other inputs, under \code{paths.raw} unless
#'   absolute) or NULL.
bundle_sample_map_path <- function(config) {
    f <- config$modes$multiomics$samples$file
    if (is.null(f)) return(NULL)
    resolve_input_path(config, f)
}

#' Every file bundle mode reads, for a format = "file" target
#'
#' All files of each selected bundle (manifest, checksums and every part, so a
#' changed part reruns the loader and fails its checksum check) and the sample
#' mapping file.
#'
#' @param config Validated config.
#' @return Character vector of file paths.
bundle_input_files <- function(config) {
    files <- unlist(lapply(resolve_bundle_paths(config), omics_bundle_files),
                    use.names = FALSE)
    map <- bundle_sample_map_path(config)
    if (!is.null(map)) {
        if (!file.exists(map)) {
            stop("modes$multiomics$samples$file not found: ", map, call. = FALSE)
        }
        files <- c(files, map)
    }
    files
}


#' Load the explicitly selected bundles, after validating each one
#'
#' Every part of every bundle is verified against its checksum
#' (\code{validate_omics_bundle()}); \code{pre}, \code{de} and \code{config}
#' are then read. A bundle is refused when its manifest names another omics
#' than the key it was selected under. Organisms are checked with
#' \code{check_bundle_organisms()}.
#'
#' @param config Validated config with \code{modes.multiomics.bundles}.
#' @return List: \code{bundles} (per omics: \code{manifest}, \code{path},
#'   \code{pre}, \code{de}, \code{config}), \code{provenance} (one row per
#'   bundle) and \code{organism} (see \code{check_bundle_organisms()}).
load_selected_bundles <- function(config) {
    paths <- resolve_bundle_paths(config)
    bundles <- list()
    for (om in names(paths)) {
        p <- paths[[om]]
        m <- validate_omics_bundle(p)
        if (!identical(m$omics, om)) {
            stop("modes$multiomics$bundles$", om, " points to a ", m$omics %||% "unknown",
                 " bundle (", m$bundle_id, "), not a ", om, " bundle.", call. = FALSE)
        }
        need <- c("pre", "de", "config")
        missing <- setdiff(need, names(m$parts))
        if (length(missing) > 0) {
            stop("Bundle ", m$bundle_id, " has no ", paste(missing, collapse = ", "),
                 " part; integration needs ", paste(need, collapse = ", "), ".", call. = FALSE)
        }
        parts <- lapply(stats::setNames(need, need), function(nm) {
            readRDS(file.path(p, m$parts[[nm]]$file))
        })
        # Optional: only runs with a pathway step write this part.
        if (!is.null(m$parts$pathway)) {
            parts$pathway <- readRDS(file.path(p, m$parts$pathway$file))
        }
        bundles[[om]] <- c(list(manifest = m, path = p), parts)
    }
    provenance <- do.call(rbind, lapply(names(bundles), function(om) {
        m <- bundles[[om]]$manifest
        data.frame(omics = om, bundle_id = m$bundle_id,
                   project = m$project %||% NA_character_,
                   analysis_round = m$analysis_round %||% NA_character_,
                   run_name = m$info$run_name %||% NA_character_,
                   created_at_utc = m$created_at_utc %||% NA_character_,
                   git_commit = m$provenance$git_commit %||% NA_character_,
                   path = bundles[[om]]$path, stringsAsFactors = FALSE)
    }))
    list(bundles = bundles, provenance = provenance,
         organism = check_bundle_organisms(bundles, config$modes$multiomics$organism))
}


#' Check that the selected bundles come from one organism
#'
#' The organism each run recorded is read from its stored config:
#' \code{modes.rna.annotation.organism}, \code{modes.proteomics.annotation.organism}
#' and \code{modes.metabolomics.organism}. A lipidomics run records none, so a
#' lipidomics bundle is always unknown: \code{modes.lipidomics.pathway.organism}
#' configures its optional pathway module and is not read as the organism of
#' the data. A missing value, an empty one or
#' \code{"auto"} is unknown; compatibility is never assumed for it. Names are
#' compared case- and space-insensitively; aliases (e.g. "human") are not
#' translated.
#'
#' @param bundles Named list of loaded bundles.
#' @param declared \code{modes.multiomics.organism}, or NULL.
#' @return List: \code{organism} (the one organism) and \code{per_omics}
#'   (omics, organism, source "recorded" or "declared").
check_bundle_organisms <- function(bundles, declared = NULL) {
    norm <- function(x) {
        if (is.null(x) || !is.character(x) || length(x) != 1 || is.na(x)) return(NA_character_)
        x <- tolower(gsub("\\s+", " ", trimws(x)))
        if (!nzchar(x) || identical(x, "auto")) NA_character_ else x
    }
    recorded <- vapply(names(bundles), function(om) {
        mode_cfg <- bundles[[om]]$config$modes[[.BUNDLE_MODE_KEY[[om]]]]
        raw <- switch(om,
            metabolomics = mode_cfg$organism,
            lipidomics   = NULL,
            mode_cfg$annotation$organism)
        norm(raw)
    }, character(1))
    known <- recorded[!is.na(recorded)]
    if (length(unique(known)) > 1) {
        stop("The selected bundles were run for different organisms (",
             paste(sprintf("%s: %s", names(known), known), collapse = "; "),
             "). Select bundles of one organism.", call. = FALSE)
    }
    decl <- norm(declared)
    if (!is.na(decl) && length(known) > 0 && !identical(decl, unname(known[1]))) {
        stop("modes$multiomics$organism ('", declared, "') contradicts the organism the ",
             "bundles recorded ('", known[1], "').", call. = FALSE)
    }
    unknown <- names(recorded)[is.na(recorded)]
    if (length(unknown) > 0 && is.na(decl)) {
        stop("No organism is recorded for the ", paste(unknown, collapse = ", "),
             " bundle(s), so compatibility cannot be checked. Set ",
             "modes$multiomics$organism to the organism all selected bundles come from.",
             call. = FALSE)
    }
    list(organism = if (length(known) > 0) unname(known[1]) else decl,
         per_omics = data.frame(omics = names(recorded),
                                organism = ifelse(is.na(recorded), decl, recorded),
                                source = ifelse(is.na(recorded), "declared", "recorded"),
                                stringsAsFactors = FALSE))
}


#' Sample-ID column of a bundle's metadata, as its own pipeline resolved it
#'
#' The same rule each pipeline's preprocessing used to name its matrix
#' columns: RNA \code{id_columns.sample_col}, default \code{SampleID}
#' (\code{preprocess_rna()}); proteomics \code{effects.samples}, then
#' \code{id_columns.sample_col} (\code{preprocess_proteomics()}); metabolomics
#' and lipidomics \code{effects.samples}, default \code{sample_id}
#' (\code{run_lipidomics_de()}, \code{lipid_biological_pre()}).
#'
#' @param b One loaded bundle.
#' @param om Its omics name.
#' @return Column name.
bundle_sample_col <- function(b, om) {
    mode_cfg <- b$config$modes[[.BUNDLE_MODE_KEY[[om]]]]
    switch(om,
        rnaseq       = mode_cfg$id_columns$sample_col %||% "SampleID",
        proteomics   = mode_cfg$effects$samples %||% mode_cfg$id_columns$sample_col %||%
                           "SampleID",
        metabolomics = mode_cfg$effects$samples %||% "sample_id",
        lipidomics   = mode_cfg$effects$samples %||% "sample_id")
}

#' The samples of one bundle that enter integration
#'
#' RNA and proteomics: every column of \code{pre$expr_work}. Lipidomics: every
#' column too, because its bundle's \code{pre} is already the biological-samples
#' view the run's DE tested (\code{lipid_pre_bio}, ADR 0007): QC, pool and blank
#' samples are not in it. Metabolomics: the
#' biological samples DE tested (\code{de$de_input$samples}); for pre-computed
#' DE, which records none, every sample except the QC samples the bundle
#' records (\code{pre$info$qc_samples}). A bundle written before that record
#' existed keeps the name-based \code{filter_to_biological()} rule of its time,
#' which also drops blank and pool samples.
#'
#' @param b One loaded bundle.
#' @param om Its omics name.
#' @return List: \code{samples} (column names of \code{pre$expr_work}) and
#'   \code{rule} ("all_columns", "de_tested" or "filter_to_biological").
bundle_analysis_samples <- function(b, om) {
    cols <- colnames(b$pre$expr_work)
    if (om != "metabolomics") return(list(samples = cols, rule = "all_columns"))
    tested <- b$de$de_input$samples
    if (!is.null(tested)) {
        if (!all(tested %in% cols)) {
            stop("Bundle ", b$manifest$bundle_id, ": ", sum(!tested %in% cols),
                 " DE-tested sample(s) are not columns of pre$expr_work.", call. = FALSE)
        }
        return(list(samples = cols[cols %in% tested], rule = "de_tested"))
    }
    mcfg <- b$config$modes$metabolomics
    cond_col   <- mcfg$de$condition_column %||% mcfg$effects$color %||% "sample_type"
    sample_col <- bundle_sample_col(b, om)
    meta <- b$pre$meta
    # filter_to_biological() given a column that is not there passes every
    # sample through, QC included; without the run's condition column the
    # biological samples cannot be told apart, so this stops instead.
    if (!all(c(cond_col, sample_col) %in% names(meta))) {
        stop("Metabolomics bundle ", b$manifest$bundle_id, " records no DE-tested samples ",
             "(pre-computed DE), and its metadata lacks the condition column '", cond_col,
             "' or sample column '", sample_col, "' needed to exclude QC, blank and pool ",
             "samples by the DE rule.", call. = FALSE)
    }
    meta <- meta[match(cols, meta[[sample_col]]), , drop = FALSE]
    # A bundle written since QC samples are named explicitly (ADR 0008)
    # records them in pre$info$qc_samples, and exactly those are excluded. A
    # bundle without that record predates the rule, whatever QC keys its config
    # carries (both keys existed before, with another meaning), and keeps the
    # name-based rule its own run applied.
    qc_ids <- b$pre$info[["qc_samples"]]
    is_qc  <- if (!is.null(qc_ids)) as.character(meta[[sample_col]]) %in% qc_ids
    bio <- filter_to_biological(b$pre$expr_work, meta, cond_col, sample_col,
                                label = "metabolomics bundle",
                                qc_flag_column = mcfg$qc$qc_flag_column,
                                is_qc = is_qc)
    list(samples = colnames(bio$mat), rule = "filter_to_biological")
}


#' Biological variables compared across omics, and their column per omics
#'
#' \code{modes.multiomics.samples.biological} when given. Otherwise only
#' \code{condition}, read from the condition column each omics' DE recorded
#' (\code{de$contrasts$Factor}, or \code{condition_column} for metabolomics and
#' lipidomics);
#' an omics that recorded none, or several, must be declared.
#'
#' @param bundles Named list of loaded bundles.
#' @param config Validated config.
#' @return Named list: variable -> named character vector omics -> column.
bundle_biological_columns <- function(bundles, config) {
    declared <- config$modes$multiomics$samples$biological
    if (!is.null(declared)) {
        declared <- lapply(declared, unlist)
        # Every selected omics, so no layer goes unchecked (also enforced by
        # validate_multiomics_bundle_config()).
        for (v in names(declared)) {
            absent <- setdiff(names(bundles), names(declared[[v]]))
            if (length(absent) > 0) {
                stop("samples$biological$", v, " must name a column for every selected ",
                     "omics; missing: ", paste(absent, collapse = ", "), ".", call. = FALSE)
            }
        }
        return(declared)
    }
    cols <- vapply(names(bundles), function(om) {
        ct <- bundles[[om]]$de$contrasts
        col <- if (om %in% c("metabolomics", "lipidomics")) ct$condition_column else ct$Factor
        col <- unique(stats::na.omit(as.character(col)))
        if (length(col) == 1) col else NA_character_
    }, character(1))
    if (anyNA(cols)) {
        stop("The condition column is not recorded (or not unique) for the ",
             paste(names(cols)[is.na(cols)], collapse = ", "), " bundle(s). Declare it ",
             "in modes$multiomics$samples$biological$condition.", call. = FALSE)
    }
    list(condition = cols)
}


#' Feature annotation of one bundle, keyed by the rows of its matrix
#'
#' The MAE takes a feature's annotation from the \code{row_data} row whose name
#' is the feature's matrix row name. RNA, proteomics and metabolomics bundles
#' carry \code{row_data} named that way and are returned unchanged. A
#' lipidomics bundle's \code{row_data} is not (its row names are those of the
#' input table) but holds the feature IDs in \code{feature_id}, in the order of
#' the matrix rows (checked when the bundle was written). A copy is named by
#' that column, so each lipid keeps its own annotation; no value is changed,
#' a missing annotation stays missing, and the bundle is not touched.
#'
#' @param b One loaded bundle.
#' @param om Its omics name.
#' @return \code{b$pre$row_data}; for lipidomics a copy named by
#'   \code{feature_id}. Stops when lipidomics feature IDs do not match the
#'   matrix rows.
bundle_row_data <- function(b, om) {
    rd <- b$pre$row_data
    if (om != "lipidomics") return(rd)
    ids <- as.character(rd$feature_id)
    if (!identical(ids, rownames(b$pre$expr_work))) {
        stop("Lipidomics bundle ", b$manifest$bundle_id, ": row_data$feature_id (",
             length(ids), " lipid(s)) is not the rows of pre$expr_work (",
             NROW(b$pre$expr_work), "), in their order; the feature annotation cannot ",
             "be aligned.", call. = FALSE)
    }
    rownames(rd) <- ids
    rd
}


#' Link each bundle's samples to canonical biological samples
#'
#' A canonical ID names one biological sample at one sampling time. Without a
#' mapping file the bundles' own sample IDs are the canonical IDs. With one
#' (columns \code{omics}, \code{sample_id}, \code{canonical_id}) every analysis
#' sample must be mapped exactly once and one-to-one within its omics. The
#' declared biological variables (condition, timepoint, ...) must agree for
#' every canonical ID present in more than one omics; a value missing in one
#' omics is counted, not a conflict. Technical variables are not compared.
#'
#' @param loaded Output of \code{load_selected_bundles()}.
#' @param config Validated config.
#' @return List: \code{links} (omics, assay, sample_id, canonical_id),
#'   \code{omics} (per omics: \code{expr}, \code{meta}, \code{row_data},
#'   \code{sample_col}, \code{matrix}, \code{rule}), \code{biological} (see
#'   \code{bundle_biological_columns()}) and \code{metadata_check} (missing
#'   counts per variable).
link_bundle_samples <- function(loaded, config) {
    bundles <- loaded$bundles
    map_path <- bundle_sample_map_path(config)
    map <- NULL
    if (!is.null(map_path)) {
        map <- as.data.frame(read_table_auto(map_path), stringsAsFactors = FALSE)
        need <- c("omics", "sample_id", "canonical_id")
        if (!all(need %in% names(map))) {
            stop("Sample mapping file must have the columns ", paste(need, collapse = ", "),
                 " (", map_path, ").", call. = FALSE)
        }
        for (cn in need) map[[cn]] <- trimws(as.character(map[[cn]]))
        n_other <- sum(!map$omics %in% names(bundles))
        if (n_other > 0) {
            message("Sample mapping file: ", n_other, " row(s) name an omics that is not ",
                    "selected and are not used.")
        }
    }

    per <- list()
    links <- list()
    for (om in names(bundles)) {
        b <- bundles[[om]]
        sel <- bundle_analysis_samples(b, om)
        ids <- sel$samples
        if (anyDuplicated(ids)) {
            stop("The ", om, " bundle has ", sum(duplicated(ids)), " duplicated sample ",
                 "column name(s).", call. = FALSE)
        }
        sample_col <- bundle_sample_col(b, om)
        # A plain data frame, so rows can be taken by sample ID below.
        meta <- as.data.frame(b$pre$meta, stringsAsFactors = FALSE)
        if (!sample_col %in% names(meta)) {
            stop("The ", om, " bundle's metadata has no sample column '", sample_col, "'.",
                 call. = FALSE)
        }
        n_meta <- vapply(ids, function(s) sum(meta[[sample_col]] %in% s), integer(1))
        if (any(n_meta != 1)) {
            stop("In the ", om, " bundle, ", sum(n_meta != 1), " analysis sample(s) have ",
                 "no metadata row or more than one.", call. = FALSE)
        }
        if (is.null(map)) {
            canonical <- ids
        } else {
            m <- map[map$omics == om, , drop = FALSE]
            problems <- c(
                duplicated_sample    = sum(duplicated(m$sample_id)),
                duplicated_canonical = sum(duplicated(m$canonical_id)),
                empty_canonical      = sum(is.na(m$canonical_id) | !nzchar(m$canonical_id)),
                not_in_bundle        = sum(!m$sample_id %in% ids),
                unmapped             = sum(!ids %in% m$sample_id))
            if (any(problems > 0)) {
                p <- problems[problems > 0]
                stop("Sample mapping for ", om, " is not one-to-one over the analysis ",
                     "samples: ", paste(sprintf("%s = %d", names(p), p), collapse = ", "),
                     ". Every analysis sample needs exactly one row and one canonical ID ",
                     "(QC, blank and pool samples are not analysis samples).", call. = FALSE)
            }
            canonical <- m$canonical_id[match(ids, m$sample_id)]
        }
        per[[om]] <- list(
            expr       = b$pre$expr_work[, ids, drop = FALSE],
            meta       = .mae_align_meta(meta, ids, sample_col, om),
            row_data   = bundle_row_data(b, om),
            sample_col = sample_col,
            matrix     = "expr_work",
            rule       = sel$rule)
        links[[om]] <- data.frame(omics = om, assay = .BUNDLE_ASSAY[[om]], sample_id = ids,
                                  canonical_id = canonical, stringsAsFactors = FALSE)
    }
    links <- do.call(rbind, unname(links))

    biological <- bundle_biological_columns(bundles, config)
    missing_counts <- list()
    for (v in names(biological)) {
        cols <- biological[[v]]
        absent <- names(cols)[!vapply(names(cols), function(om) {
            cols[[om]] %in% names(per[[om]]$meta)
        }, logical(1))]
        if (length(absent) > 0) {
            stop("Biological variable '", v, "': column not found in the ",
                 paste(sprintf("%s metadata ('%s')", absent, cols[absent]), collapse = ", "),
                 ".", call. = FALSE)
        }
        vals <- do.call(rbind, lapply(names(cols), function(om) {
            l <- links[links$omics == om, , drop = FALSE]
            data.frame(canonical_id = l$canonical_id,
                       value = trimws(as.character(per[[om]]$meta[l$sample_id, cols[[om]]])),
                       stringsAsFactors = FALSE)
        }))
        vals$value[!is.na(vals$value) & !nzchar(vals$value)] <- NA
        shared <- names(which(table(vals$canonical_id) > 1))
        vals <- vals[vals$canonical_id %in% shared, , drop = FALSE]
        n_distinct <- tapply(vals$value, vals$canonical_id,
                             function(x) length(unique(stats::na.omit(x))))
        n_missing <- tapply(vals$value, vals$canonical_id,
                            function(x) any(is.na(x)) && any(!is.na(x)))
        if (any(n_distinct > 1)) {
            stop("Biological variable '", v, "' disagrees across omics for ",
                 sum(n_distinct > 1), " canonical sample(s). A canonical ID must name the ",
                 "same biological sample in every omics; check the sample mapping.",
                 call. = FALSE)
        }
        missing_counts[[v]] <- sum(n_missing)
    }

    list(links = links, omics = per, biological = biological,
         metadata_check = data.frame(variable = names(missing_counts),
                                     n_missing_in_one_omics = unlist(missing_counts,
                                                                     use.names = FALSE),
                                     stringsAsFactors = FALSE))
}


#' Union-sample MultiAssayExperiment from linked bundles, without harmonisation
#'
#' One assay per omics holds that omics' analysis samples only (its matrix is
#' \code{pre$expr_work}, as in \code{build_mae()}); a canonical sample missing
#' from an omics simply has no column there -- nothing is padded or filled.
#' The sampleMap links every assay column (the bundle's own sample ID) to its
#' canonical sample, and is checked after construction. colData has one row
#' per canonical sample: the agreed biological variables, then every metadata
#' column of every omics prefixed \code{<assay>_} (technical variables stay
#' omics-specific). No sample-overlap threshold is applied; the overlap is
#' recorded in \code{metadata()} for the engines (WP4) to decide on.
#'
#' @param linked Output of \code{link_bundle_samples()}.
#' @param loaded Output of \code{load_selected_bundles()}.
#' @return A \code{MultiAssayExperiment}.
build_mae_from_bundles <- function(linked, loaded) {
    if (!requireNamespace("MultiAssayExperiment", quietly = TRUE) ||
        !requireNamespace("SummarizedExperiment", quietly = TRUE) ||
        !requireNamespace("S4Vectors", quietly = TRUE)) {
        stop("Packages MultiAssayExperiment, SummarizedExperiment and S4Vectors are ",
             "required to build the multi-omics MAE.", call. = FALSE)
    }
    links <- linked$links
    canonical <- unique(links$canonical_id)

    coldata <- data.frame(canonical_id = canonical, row.names = canonical,
                          stringsAsFactors = FALSE)
    for (v in names(linked$biological)) {
        cols <- linked$biological[[v]]
        agreed <- rep(NA_character_, length(canonical))
        for (om in names(cols)) {
            l <- links[links$omics == om, , drop = FALSE]
            vals <- trimws(as.character(linked$omics[[om]]$meta[l$sample_id, cols[[om]]]))
            idx <- match(l$canonical_id, canonical)
            fill <- is.na(agreed[idx]) & !is.na(vals) & nzchar(vals)
            agreed[idx[fill]] <- vals[fill]
        }
        coldata[[v]] <- agreed
    }
    se_list <- list()
    for (om in names(linked$omics)) {
        o <- linked$omics[[om]]
        assay <- .BUNDLE_ASSAY[[om]]
        l <- links[links$omics == om, , drop = FALSE]
        meta <- o$meta
        prefixed <- meta[match(canonical, l$canonical_id[match(rownames(meta), l$sample_id)]),
                         , drop = FALSE]
        names(prefixed) <- paste0(assay, "_", names(meta))
        rownames(prefixed) <- canonical
        coldata <- cbind(coldata, prefixed)
        se_list[[assay]] <- SummarizedExperiment::SummarizedExperiment(
            assays  = list(expr = o$expr),
            rowData = .mae_align_row_data(o$row_data, o$expr),
            colData = meta)
    }

    expected <- data.frame(assay = links$assay, primary = links$canonical_id,
                           colname = links$sample_id, stringsAsFactors = FALSE)
    sample_map <- S4Vectors::DataFrame(assay = factor(expected$assay, levels = names(se_list)),
                                       primary = expected$primary,
                                       colname = expected$colname)
    presence <- vapply(names(se_list), function(a) {
        canonical %in% links$canonical_id[links$assay == a]
    }, logical(length(canonical)))
    presence <- matrix(presence, nrow = length(canonical), dimnames = list(NULL, names(se_list)))
    pattern <- apply(presence, 1, function(r) paste(names(se_list)[r], collapse = "+"))
    overlap <- as.data.frame(table(pattern = pattern), stringsAsFactors = FALSE)
    names(overlap)[2] <- "n_samples"

    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(se_list),
        colData     = S4Vectors::DataFrame(coldata, check.names = FALSE),
        sampleMap   = sample_map,
        metadata    = list(
            source        = "omics_bundles",
            matrix        = vapply(linked$omics, function(o) o$matrix, character(1)),
            sample_rule   = vapply(linked$omics, function(o) o$rule, character(1)),
            bundles       = loaded$provenance,
            organism      = loaded$organism,
            n_samples     = vapply(se_list, ncol, integer(1)),
            overlap       = overlap,
            metadata_check = linked$metadata_check))

    # The constructor drops or reorders what does not fit; nothing may have been.
    got <- as.data.frame(MultiAssayExperiment::sampleMap(mae))
    key <- function(d) sort(paste(as.character(d$assay), d$primary, d$colname, sep = "\r"))
    ok <- identical(key(got), key(expected)) &&
        identical(sort(rownames(MultiAssayExperiment::colData(mae))), sort(canonical)) &&
        all(vapply(names(se_list), function(a) {
            identical(sort(colnames(MultiAssayExperiment::experiments(mae)[[a]])),
                      sort(links$sample_id[links$assay == a]))
        }, logical(1)))
    if (!ok) {
        stop("The MultiAssayExperiment does not link every assay column to its canonical ",
             "sample as built; refusing to continue.", call. = FALSE)
    }
    mae
}


#' Direction of each DE table a bundle recorded
#'
#' RNA and proteomics: \code{Numerator} / \code{Denominator} / \code{Factor} of
#' \code{de$contrasts}, matched to the table by \code{Contrast_name}.
#' Metabolomics and lipidomics: \code{de$contrasts$expression} when it is exactly
#' "<level> - <level>" (no further terms), with \code{condition_column}. Any
#' other case -- pre-computed DE, no record, a more complex expression -- has
#' an unknown direction (NA).
#'
#' @param b One loaded bundle.
#' @param om Its omics name.
#' @return Data frame: label, std_name (the name extract_de_tables() gives the
#'   table), norm_key, numerator, denominator, factor.
bundle_recorded_contrasts <- function(b, om) {
    de <- b$de
    ct <- de$contrasts
    labels <- switch(om,
        rnaseq       = names(de$tables),
        proteomics   = names(de$runs_de_tables[[1]]) %||%
                           sub("^padj\\.imputs\\.", "",
                               grep("^padj\\.imputs\\.", names(de$summary_df), value = TRUE)),
        metabolomics = names(de$de_tables),
        lipidomics   = names(de$de_tables))
    if (length(labels) == 0) {
        stop("The ", om, " bundle (", b$manifest$bundle_id, ") has no DE contrasts.",
             call. = FALSE)
    }
    # extract_proteomics_de_tables() names a table from its summary column suffix.
    std <- if (om == "proteomics") sub("vs\\.", " vs. ", normalize_contrast_name(labels)) else labels
    num <- den <- fac <- rep(NA_character_, length(labels))
    if (is.data.frame(ct) && nrow(ct) > 0) {
        if (om %in% c("metabolomics", "lipidomics") &&
            all(c("label", "expression") %in% names(ct))) {
            i <- match(labels, ct$label)
            parts <- strsplit(as.character(ct$expression[i]), " - ", fixed = TRUE)
            simple <- vapply(parts, function(p) {
                length(p) == 2 && all(nzchar(trimws(p))) && !any(grepl("[+*/()]", p))
            }, logical(1))
            num[simple] <- trimws(vapply(parts[simple], `[`, "", 1))
            den[simple] <- trimws(vapply(parts[simple], `[`, "", 2))
            if ("condition_column" %in% names(ct)) fac[simple] <- as.character(ct$condition_column[i][simple])
        } else if (all(c("Contrast_name", "Numerator", "Denominator") %in% names(ct))) {
            i <- match(labels, as.character(ct$Contrast_name))
            num <- as.character(ct$Numerator[i])
            den <- as.character(ct$Denominator[i])
            if ("Factor" %in% names(ct)) fac <- as.character(ct$Factor[i])
        }
    }
    known <- !is.na(num) & !is.na(den) & nzchar(num) & nzchar(den)
    num[!known] <- NA_character_
    den[!known] <- NA_character_
    out <- data.frame(label = labels, std_name = std, norm_key = normalize_contrast_key(labels),
                      numerator = num, denominator = den, factor = fac,
                      stringsAsFactors = FALSE)
    if (anyDuplicated(out$norm_key) || anyDuplicated(out$std_name)) {
        stop("The ", om, " bundle has contrast labels that cannot be told apart after ",
             "normalisation (", paste(out$label[duplicated(out$norm_key)], collapse = ", "),
             ").", call. = FALSE)
    }
    out
}


#' Which DE tables correspond across bundles, and in which direction
#'
#' Without \code{modes.multiomics.contrasts}, contrasts correspond by
#' \code{normalize_contrast_key()} and every bundle must hold the same set: an
#' unmatched contrast stops the run rather than being dropped, and partial
#' correspondence needs an explicit map. With the map, each canonical contrast
#' names its table per omics (exact label, else a unique normalised match) and
#' contrasts the map leaves out are excluded on purpose and recorded.
#'
#' Direction is checked, never assumed: each table's numerator and denominator
#' come from what its bundle recorded, or from the map (\code{numerator},
#' \code{denominator}), which must agree with a recorded direction. A table
#' with neither stops. All tables of a canonical contrast must compare the
#' same levels in the same direction -- a reversed one stops, nothing is
#' flipped -- and their condition columns must be the same column or declared
#' the same biological variable.
#'
#' @param loaded Output of \code{load_selected_bundles()}.
#' @param linked Output of \code{link_bundle_samples()} (biological variables).
#' @param config Validated config.
#' A map entry may name only some of the selected omics (the approved plan
#' allows a contrast that exists in some layers only). Such a contrast is kept
#' but marked: \code{cross_omics} is FALSE when it has a single layer, so it is
#' never presented as cross-omics evidence, and its missing layers are
#' recorded in the attribute \code{absent}.
#'
#' @return Data frame, one row per canonical contrast and omics: canonical_key,
#'   omics, assay, label, std_name, numerator, denominator, factor,
#'   direction_source ("recorded" / "declared"), n_omics (layers holding the
#'   canonical contrast) and cross_omics (n_omics >= 2). With a map, attribute
#'   \code{excluded} lists the recorded contrasts it left out and \code{absent}
#'   (canonical_key, omics) the selected omics a canonical contrast lacks.
resolve_bundle_contrasts <- function(loaded, linked, config) {
    rec <- lapply(names(loaded$bundles), function(om) bundle_recorded_contrasts(loaded$bundles[[om]], om))
    names(rec) <- names(loaded$bundles)
    map <- config$modes$multiomics$contrasts
    rows <- list()

    if (is.null(map)) {
        all_keys <- unique(unlist(lapply(rec, `[[`, "norm_key")))
        unmatched <- lapply(rec, function(r) all_keys[!all_keys %in% r$norm_key])
        if (any(lengths(unmatched) > 0)) {
            stop("The selected bundles do not hold the same contrasts. ",
                 paste(sprintf("%s has: %s", names(rec),
                               vapply(rec, function(r) paste(r$label, collapse = ", "), "")),
                       collapse = "; "),
                 ". If only some contrasts correspond, list them in ",
                 "modes$multiomics$contrasts; none is dropped silently.", call. = FALSE)
        }
        for (k in rec[[1]]$norm_key) {
            for (om in names(rec)) {
                r <- rec[[om]][rec[[om]]$norm_key == k, , drop = FALSE]
                rows[[length(rows) + 1]] <- cbind(canonical_key = k, omics = om, r,
                                                  declared_num = NA_character_,
                                                  declared_den = NA_character_,
                                                  stringsAsFactors = FALSE)
            }
        }
    } else {
        used <- lapply(rec, function(r) character(0))
        for (k in names(map)) {
            for (om in names(map[[k]])) {
                e <- map[[k]][[om]]
                lab <- if (is.list(e)) e$label else e
                r <- rec[[om]]
                i <- match(lab, r$label)
                if (is.na(i)) {
                    i <- which(r$norm_key == normalize_contrast_key(lab))
                    if (length(i) != 1) {
                        stop("modes$multiomics$contrasts$", k, "$", om, ": no ", om,
                             " contrast '", lab, "'. Available: ",
                             paste(r$label, collapse = ", "), ".", call. = FALSE)
                    }
                }
                if (r$label[i] %in% used[[om]]) {
                    stop("The ", om, " contrast '", r$label[i], "' is mapped to more than ",
                         "one canonical contrast.", call. = FALSE)
                }
                used[[om]] <- c(used[[om]], r$label[i])
                rows[[length(rows) + 1]] <- cbind(
                    canonical_key = k, omics = om, r[i, , drop = FALSE],
                    declared_num = if (is.list(e)) e$numerator %||% NA_character_ else NA_character_,
                    declared_den = if (is.list(e)) e$denominator %||% NA_character_ else NA_character_,
                    stringsAsFactors = FALSE)
            }
        }
        excluded <- do.call(rbind, lapply(names(rec), function(om) {
            left <- setdiff(rec[[om]]$label, used[[om]])
            if (length(left) == 0) return(NULL)
            data.frame(omics = om, label = left, stringsAsFactors = FALSE)
        }))
        if (!is.null(excluded)) {
            message("modes$multiomics$contrasts leaves out ", nrow(excluded),
                    " contrast(s) (", paste(sprintf("%s: %s", excluded$omics, excluded$label),
                                            collapse = "; "), "); they are not integrated.")
        }
    }
    out <- do.call(rbind, rows)
    rownames(out) <- NULL

    # Direction per table: recorded, declared, or refused.
    out$direction_source <- NA_character_
    for (i in seq_len(nrow(out))) {
        known <- !is.na(out$numerator[i])
        declared <- !is.na(out$declared_num[i])
        where <- sprintf("contrast '%s' of the %s bundle", out$label[i], out$omics[i])
        if (known && declared &&
            !(identical(out$numerator[i], out$declared_num[i]) &&
              identical(out$denominator[i], out$declared_den[i]))) {
            stop("The direction declared for ", where, " (", out$declared_num[i], " vs ",
                 out$declared_den[i], ") contradicts the one it recorded (",
                 out$numerator[i], " vs ", out$denominator[i], ").", call. = FALSE)
        }
        if (known) {
            out$direction_source[i] <- "recorded"
        } else if (declared) {
            out$numerator[i] <- out$declared_num[i]
            out$denominator[i] <- out$declared_den[i]
            out$direction_source[i] <- "declared"
        } else {
            stop("The direction of ", where, " is unknown (no numerator/denominator was ",
                 "recorded, e.g. pre-computed DE). Declare it in modes$multiomics$contrasts ",
                 "with numerator and denominator; it is never assumed.", call. = FALSE)
        }
    }

    # Same levels, same direction, comparable condition columns.
    bio <- linked$biological
    same_variable <- function(om1, f1, om2, f2) {
        if (is.na(f1) || is.na(f2) || identical(f1, f2)) return(TRUE)
        any(vapply(bio, function(cols) {
            identical(unname(cols[om1]), f1) && identical(unname(cols[om2]), f2)
        }, logical(1)))
    }
    for (k in unique(out$canonical_key)) {
        r <- out[out$canonical_key == k, , drop = FALSE]
        for (j in seq_len(nrow(r))[-1]) {
            a <- r[1, ]
            b <- r[j, ]
            if (identical(a$numerator, b$denominator) && identical(a$denominator, b$numerator)) {
                stop("Contrast '", k, "' runs in opposite directions: ", a$omics, " compares ",
                     a$numerator, " vs ", a$denominator, ", ", b$omics, " compares ",
                     b$numerator, " vs ", b$denominator, ". Fold changes are never flipped; ",
                     "rerun one omics with the same direction.", call. = FALSE)
            }
            if (!identical(a$numerator, b$numerator) || !identical(a$denominator, b$denominator)) {
                stop("Contrast '", k, "' compares different levels: ", a$omics, " ",
                     a$numerator, " vs ", a$denominator, ", ", b$omics, " ", b$numerator,
                     " vs ", b$denominator, ".", call. = FALSE)
            }
            if (!same_variable(a$omics, a$factor, b$omics, b$factor)) {
                stop("Contrast '", k, "' compares levels of '", a$factor, "' in ", a$omics,
                     " but of '", b$factor, "' in ", b$omics, ". Declare them as one ",
                     "variable in modes$multiomics$samples$biological.", call. = FALSE)
            }
        }
    }
    out$assay <- unname(.BUNDLE_ASSAY[out$omics])
    out$n_omics <- as.integer(table(out$canonical_key)[out$canonical_key])
    out$cross_omics <- out$n_omics >= 2L
    out <- out[, c("canonical_key", "omics", "assay", "label", "std_name", "numerator",
                   "denominator", "factor", "direction_source", "n_omics", "cross_omics")]
    if (!is.null(map)) {
        absent <- do.call(rbind, lapply(unique(out$canonical_key), function(k) {
            miss <- setdiff(names(loaded$bundles), out$omics[out$canonical_key == k])
            if (length(miss) == 0) return(NULL)
            data.frame(canonical_key = k, omics = miss, stringsAsFactors = FALSE)
        }))
        if (!is.null(absent)) {
            message("modes$multiomics$contrasts declares ", length(unique(absent$canonical_key)),
                    " contrast(s) for only some omics (",
                    paste(sprintf("%s lacks %s", absent$canonical_key, absent$omics),
                          collapse = "; "), "); single-layer ones are marked cross_omics = FALSE.")
        }
        attr(out, "excluded") <- excluded
        attr(out, "absent") <- absent
    }
    out
}


#' Feature-ID column of a proteomics bundle's DE summary
#'
#' The run's \code{de_table.id_col} (default \code{FeatureID}), which
#' \code{summarize_limma_mult_imputation()} keeps as the summary's ID column.
#'
#' @param b The loaded proteomics bundle.
#' @return Column name; stops when the summary has no such column.
bundle_protein_id_col <- function(b) {
    col <- b$config$modes$proteomics$de_table$id_col %||% "FeatureID"
    if (!col %in% names(b$de$summary_df)) {
        stop("Proteomics bundle ", b$manifest$bundle_id, ": the DE summary has no ",
             "feature-ID column '", col, "' (de_table.id_col).", call. = FALSE)
    }
    col
}

#' Validated numeric-ID map for a proteomics bundle's DE summary
#'
#' Non-numeric FeatureIDs need no map (NULL). Numeric ones are positions in
#' \code{pre$expr_work}; they are mapped only when they are a permutation of
#' its rows and every annotation column the summary shares with
#' \code{pre$row_data} (Protein.Names, Genes, First.Protein.Description)
#' agrees at the mapped position. Without such a column the map cannot be
#' checked and is refused.
#'
#' @param b The loaded proteomics bundle.
#' @return Named character vector (position -> protein ID) or NULL.
bundle_protein_id_map <- function(b) {
    sdf <- b$de$summary_df
    ids <- as.character(sdf[[bundle_protein_id_col(b)]])
    num <- suppressWarnings(as.numeric(ids))
    if (all(is.na(num) | is.na(ids))) return(NULL)
    where <- paste0("Proteomics bundle ", b$manifest$bundle_id, ": ")
    if (anyNA(num)) {
        stop(where, "DE FeatureIDs mix numeric and non-numeric values.", call. = FALSE)
    }
    n <- nrow(b$pre$expr_work)
    if (any(num != round(num)) || anyDuplicated(num) || length(num) != n ||
        any(num < 1 | num > n) || NROW(b$pre$row_data) != n) {
        stop(where, "numeric DE FeatureIDs are not a permutation of the ", n,
             " matrix rows, so they cannot be mapped by position.", call. = FALSE)
    }
    cols <- intersect(c("Protein.Names", "Genes", "First.Protein.Description"),
                      intersect(names(sdf), names(b$pre$row_data)))
    if (length(cols) == 0) {
        stop(where, "numeric DE FeatureIDs carry no annotation column to check a ",
             "positional mapping against; refusing to guess.", call. = FALSE)
    }
    for (cn in cols) {
        x <- as.character(sdf[[cn]])
        y <- as.character(b$pre$row_data[[cn]][num])
        bad <- !((is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & x == y))
        if (any(bad)) {
            stop(where, sum(bad), " numeric FeatureID(s) point to a row whose '", cn,
                 "' differs; the positional mapping is not valid.", call. = FALSE)
        }
    }
    stats::setNames(rownames(b$pre$expr_work), as.character(seq_len(n)))
}


#' Standardized DE tables of the corresponding contrasts, by canonical key
#'
#' \code{extract_de_tables()} per omics, without recomputation. Proteomics
#' reads the unrounded \code{log2FC.imputs} and never falls back to re-running
#' limma; its numeric IDs go through \code{bundle_protein_id_map()}. For
#' computed proteomics DE every feature must be a protein of the bundle's
#' matrix; for pre-computed DE the number that are not is recorded.
#'
#' @param loaded Output of \code{load_selected_bundles()}.
#' @param contrasts Output of \code{resolve_bundle_contrasts()}.
#' @return Named list canonical_key -> assay -> data frame (feature_id, log2fc,
#'   pvalue, padj, and statistic for metabolomics); attributes
#'   \code{unmatched_features} (omics, n) for pre-computed proteomics and
#'   \code{cross_omics} (named logical per canonical key; FALSE for a contrast
#'   held by a single layer).
standardize_bundle_de <- function(loaded, contrasts) {
    tabs <- list()
    unmatched <- list()
    for (om in unique(contrasts$omics)) {
        b <- loaded$bundles[[om]]
        assay <- .BUNDLE_ASSAY[[om]]
        tabs[[om]] <- if (om == "proteomics") {
            t <- extract_de_tables(b$de, assay, NULL, fold_change = "log2FC.imputs",
                                   allow_recompute = FALSE, id_map = bundle_protein_id_map(b),
                                   id_col = bundle_protein_id_col(b))
            ids <- unique(unlist(lapply(t, `[[`, "feature_id")))
            off <- sum(!ids %in% rownames(b$pre$expr_work))
            if (off > 0 && !identical(b$de$method, "precomputed")) {
                stop("Proteomics bundle ", b$manifest$bundle_id, ": ", off, " DE feature(s) ",
                     "are not proteins of its matrix.", call. = FALSE)
            }
            unmatched[[om]] <- off
            t
        } else {
            extract_de_tables(b$de, assay)
        }
    }
    out <- list()
    for (i in seq_len(nrow(contrasts))) {
        r <- contrasts[i, ]
        t <- tabs[[r$omics]][[r$std_name]]
        if (is.null(t)) {
            stop("The ", r$omics, " table for contrast '", r$label, "' has no rows with a ",
                 "p-value after standardization.", call. = FALSE)
        }
        out[[r$canonical_key]][[r$assay]] <- t
    }
    attr(out, "unmatched_features") <- data.frame(omics = names(unmatched),
                                                  n = unlist(unmatched, use.names = FALSE),
                                                  stringsAsFactors = FALSE)
    # Carried with the tables so a single-layer contrast cannot be read as
    # cross-omics evidence downstream.
    attr(out, "cross_omics") <- vapply(names(out), function(k) {
        any(contrasts$cross_omics[contrasts$canonical_key == k])
    }, logical(1))
    out
}
