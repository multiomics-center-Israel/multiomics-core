# R/domain/multiomics/08b_bundle_report.R
#
# Facts for the bundle-mode integration report: the layers, samples, contrasts
# and upstream records of the selected bundles, as plain tables. The template
# (report_template_multiomics_bundles.Rmd) only displays them. Nothing here
# recomputes a result or decides a rule; what a bundle did not record is
# reported as not recorded. What the engines did is in 08c_engine_records.R, and
# their result tables in 08d_engine_results.R (lipid classes: 08e_lipid_class_summary.R).

.BUNDLE_REPORT_TEMPLATE <- "report_template_multiomics_bundles.Rmd"

.NOT_RECORDED <- "Not recorded"

# Reader-facing layer name per bundle omics.
.LAYER_LABEL <- c(rnaseq = "Transcriptomics", proteomics = "Proteomics",
                  metabolomics = "Metabolomics", lipidomics = "Lipidomics")

# A single recorded value as text, or "Not recorded".
.recorded <- function(x) {
    if (length(x) != 1 || is.na(x) || !nzchar(as.character(x))) .NOT_RECORDED else as.character(x)
}


#' Everything the bundle-mode report displays
#'
#' @param loaded Output of \code{load_selected_bundles()}.
#' @param linked Output of \code{link_bundle_samples()}.
#' @param contrasts Output of \code{resolve_bundle_contrasts()}.
#' @param mae Union-sample MAE from \code{build_mae_from_bundles()}.
#' @param records Output of \code{read_engine_records()}.
#' @param config Validated config.
#' @param integration_dir The run's \code{integration/} directory.
#' @param seeds Named list, engine -> resolved seed.
#' @param code Provenance of the code rendering the report
#'   (\code{bundle_provenance()}).
#' @return Named list of data frames and scalars: \code{header} (see
#'   \code{bundle_report_header()}), \code{project},
#'   \code{samples} (see \code{bundle_sample_facts()}), \code{inputs},
#'   \code{design}, \code{checks}, \code{contrasts} (table, excluded, absent),
#'   \code{settings}, \code{records}, \code{features}, \code{filtering},
#'   \code{outputs}, \code{run_dir}, \code{results}, \code{comparison},
#'   \code{provenance} and \code{code}.
bundle_report_facts <- function(loaded, linked, contrasts, mae, records, config,
                                integration_dir, seeds, code = bundle_provenance()) {
    samples <- bundle_sample_facts(linked, mae, config)
    n_input <- vapply(MultiAssayExperiment::experiments(mae), nrow, integer(1))
    features <- engine_feature_counts(records)
    project <- list(name = .recorded(config$project$name),
                    analysis_round = .recorded(config$project$analysis_round),
                    analyst = .recorded(config$project$analyst))
    list(
        header     = bundle_report_header(project),
        project    = project,
        samples    = samples,
        inputs     = bundle_input_table(loaded, linked),
        design     = bundle_design_table(loaded, linked, samples, config),
        checks     = bundle_check_table(loaded, linked, contrasts, config),
        contrasts  = list(table = bundle_contrast_table(contrasts),
                          excluded = attr(contrasts, "excluded"),
                          absent = attr(contrasts, "absent")),
        settings   = engine_settings_table(config, records, integration_dir, seeds),
        records    = records,
        features   = selected_feature_table(features, records, linked, n_input),
        filtering  = features,
        outputs    = engine_output_table(records, integration_dir),
        run_dir    = dirname(integration_dir),
        results    = engine_result_tables(records, integration_dir, samples,
                                          lipid_feature_classes(mae)),
        comparison = engine_comparison_table(records),
        provenance = bundle_provenance_table(loaded),
        code       = code)
}


#' The report's title and byline
#'
#' Only what is known goes in the header; a missing name or analyst is listed
#' as not recorded under Analysis Parameters, not here.
#'
#' @param project The \code{project} facts: \code{name}, \code{analyst}.
#' @return List: \code{title}, \code{byline}.
#' @examples
#' bundle_report_header(list(name = "Demo", analyst = "Not recorded"))
bundle_report_header <- function(project) {
    known <- function(x) x != .NOT_RECORDED
    list(title = paste(c("Multi-Omics Integration Report", if (known(project$name)) project$name),
                       collapse = " - "),
         byline = paste(c("Data-driven integration", if (known(project$analyst)) {
             paste("Computational analysis:", gsub("_", " ", project$analyst))
         }), collapse = " | "))
}


#' Which canonical samples each layer measured, and how many per condition
#'
#' A sample counts as measured in a layer when it is a column of that bundle's
#' analysis matrix; single features may still be missing in it.
#'
#' @inheritParams bundle_report_facts
#' @return List: \code{layers} (reader-facing names), \code{condition_col},
#'   \code{conditions} (counts, named), \code{n_union}, \code{n_complete},
#'   \code{availability} (one row per canonical sample) and \code{overlap}
#'   (counts per condition for the union, the complete cases and the samples
#'   missing from each layer).
bundle_sample_facts <- function(linked, mae, config) {
    ids <- rownames(MultiAssayExperiment::colData(mae))
    omics <- names(linked$omics)
    layers <- unname(.LAYER_LABEL[omics])
    measured <- vapply(omics, function(om) {
        ids %in% linked$links$canonical_id[linked$links$omics == om]
    }, logical(length(ids)))
    measured <- matrix(measured, nrow = length(ids), dimnames = list(ids, layers))

    cond <- multiomics_sample_conditions(mae, config)
    cond <- if (is.null(cond)) rep(NA_character_, length(ids)) else unname(cond[ids])
    cond[is.na(cond) | !nzchar(cond)] <- .NOT_RECORDED
    levels <- sort(unique(cond), method = "radix")
    count <- function(keep) {
        c(vapply(levels, function(l) sum(keep & cond == l), integer(1)), Total = sum(keep))
    }
    complete <- rowSums(measured) == length(layers)
    rows <- c(list(count(rep(TRUE, length(ids))), count(complete)),
              lapply(layers, function(l) count(!measured[, l])))
    overlap <- data.frame(
        `Sample population` = c("Union (measured in at least one layer)",
                                paste0("Complete cases (measured in all ", length(layers), " layers)"),
                                paste("Missing", tolower(layers))),
        do.call(rbind, rows), check.names = FALSE, stringsAsFactors = FALSE)
    names(overlap) <- c("Sample population", levels, "Total")

    marks <- ifelse(measured, "\u2713", "\u2014")
    list(layers = layers,
         condition_col = resolve_multiomics_condition_column(config),
         conditions = count(rep(TRUE, length(ids)))[levels],
         n_union = length(ids), n_complete = sum(complete),
         availability = data.frame(`Sample ID` = ids, Condition = cond, marks,
                                   check.names = FALSE, row.names = NULL,
                                   stringsAsFactors = FALSE),
         overlap = overlap)
}


#' The upstream preprocessing one bundle carries, in words
#'
#' From the record of what ran (\code{pre$info}) where the omics writes one. A
#' proteomics bundle records its methods only in its config, and says so.
#'
#' @param b One loaded bundle.
#' @param om Its omics name.
#' @return One string.
#' @examples
#' bundle_preprocessing_label(list(pre = list(info = list(expr_work_method = "VST"))), "rnaseq")
bundle_preprocessing_label <- function(b, om) {
    info <- b$pre$info
    cfg <- b$config$modes[[.BUNDLE_MODE_KEY[[om]]]]
    if (om == "rnaseq") {
        m <- resolve_rna_norm_method(info, cfg$normalization)
        if (!m$recorded) return(.NOT_RECORDED)
        # VST is not a normalization method: it transforms the counts, size
        # factors included, to a scale of roughly constant variance.
        return(if (m$method == "VST") "Variance-stabilizing transformation (VST)" else
            paste("Normalization:", m$label))
    }
    if (om == "proteomics") {
        if (is.null(cfg)) return(.NOT_RECORDED)
        # Defaults as preprocess_proteomics() and impute_proteomics() apply them.
        return(sprintf("Configured normalization: %s; configured upstream imputation: %s",
                       cfg$normalization$method %||% "none (pipeline default)",
                       cfg$imputation$method %||% "perseus_like (pipeline default)"))
    }
    n <- info$normalization
    if (is.null(n)) return(.NOT_RECORDED)
    # The metabolomics record holds the configured transform; these methods
    # always apply log2 (see build_metabolomics_bundle_parts()).
    always_log2 <- om == "metabolomics" && isTRUE(tolower(n$sample_norm) %in%
        c("tss", "pqn", "eigenms", "eigenms_forced", "bio_factor"))
    sprintf("Normalization: %s; transform: %s; scaling: %s%s", .recorded(n$sample_norm),
            if (always_log2) "log2" else .recorded(n$transform), .recorded(n$scaling),
            if (isTRUE(n$drift_applied)) "; drift correction applied" else "")
}


#' The differential-analysis design one bundle carries, in words
#'
#' @inheritParams bundle_preprocessing_label
#' @return One string.
bundle_de_design_label <- function(b, om) {
    de <- b$de
    if (om == "rnaseq") {
        # rna_de_design_record(): the model that was fitted. Absent for
        # pre-computed DE and for bundles older than the record.
        d <- de$design
        if (is.null(d) || nrow(d) == 0) return(.NOT_RECORDED)
        return(sprintf("%s, design %s", d$engine[1], d$formula[1]))
    }
    method <- .recorded(de$method)
    if (method == .NOT_RECORDED) return(method)
    if (method == "precomputed") return("Pre-computed tables; design not recorded")
    if (om == "proteomics") {
        cfg <- b$config$modes$proteomics$de
        if (method %in% c("ttest", "welch")) {
            # run_ttest_de() stops rather than run unpaired when this is set.
            return(if (isTRUE(cfg$paired)) {
                sprintf("%s, paired by '%s'", method, cfg$pairing_col)
            } else paste0(method, ", unpaired"))
        }
        if (method != "limma") return(method)
        if (!nzchar(cfg$block_col %||% "")) return("limma, no blocking")
        # The fit drops the blocking when its correlation cannot be estimated,
        # and the bundle does not record whether it did.
        return(sprintf("limma, blocking on '%s' requested (use not recorded)", cfg$block_col))
    }
    paired <- isTRUE(de$paired)
    label <- if (om == "lipidomics") lipid_de_test_name(method, paired) else
        de_test_name(method, paired)
    label <- sub("^the ", "", label)
    if (paired) sprintf("%s, paired by '%s'", label, .recorded(de$pairing$column)) else
        paste0(label, ", unpaired")
}


#' The column one bundle's own DE paired or blocked its samples by
#'
#' @inheritParams bundle_preprocessing_label
#' @return Column name, or NULL when no record names one. An RNA-seq design is
#'   recorded as a formula, which does not say whether a term is a pairing.
bundle_pairing_column <- function(b, om) {
    de <- b$de
    cfg <- b$config$modes$proteomics$de
    col <- if (om %in% c("metabolomics", "lipidomics")) {
        if (isTRUE(de$paired)) de$pairing$column
    } else if (om == "proteomics") {
        if (isTRUE(de$method %in% c("ttest", "welch"))) {
            if (isTRUE(cfg$paired)) cfg$pairing_col
        } else if (identical(de$method, "limma")) cfg$block_col
    }
    if (length(col) == 1 && !is.na(col) && nzchar(col)) col
}


#' Whether the samples' pairing was compared between layers
#'
#' It was only when every pairing column the bundles name belongs to one
#' biological variable that \code{link_bundle_samples()} compared.
#'
#' @inheritParams bundle_report_facts
#' @return Named character vector: \code{result}, \code{basis}.
bundle_pairing_check <- function(loaded, linked) {
    cols <- unlist(lapply(stats::setNames(nm = names(loaded$bundles)), function(om) {
        bundle_pairing_column(loaded$bundles[[om]], om)
    }))
    if (length(cols) == 0) {
        return(c(result = "Not verified", basis = paste0(
            "No layer's record names a pairing variable.",
            if ("rnaseq" %in% names(loaded$bundles)) {
                " An RNA-seq design formula can hold one, but does not say so."
            })))
    }
    named <- paste(sprintf("%s: '%s'", tolower(.LAYER_LABEL[names(cols)]), cols), collapse = ", ")
    v <- names(linked$biological)[vapply(linked$biological, function(b) {
        identical(unname(b[names(cols)]), unname(cols))
    }, logical(1))]
    if (length(v) == 0) {
        return(c(result = "Not verified", basis = paste0(
            "Pairing or blocking variable named by the layers' own analyses (", named,
            "), not compared between layers.")))
    }
    md <- linked$metadata_check
    n_missing <- md$n_missing_in_one_omics[md$variable == v[1]]
    c(result = if (n_missing == 0) "Consistent" else
          sprintf("No conflict; %d value(s) missing in one layer", n_missing),
      basis = sprintf("Biological variable '%s' (%s), compared for samples present in more than one layer.",
                      v[1], named))
}


#' One row per selected bundle: identity, preprocessing, design, samples
#'
#' @inheritParams bundle_report_facts
#' @return Data frame.
bundle_input_table <- function(loaded, linked) {
    rule <- c(all_columns = "Every sample in the bundle",
              de_tested = "Samples tested by the bundle's own DE",
              filter_to_biological = "Biological samples (QC excluded)")
    do.call(rbind, lapply(names(loaded$bundles), function(om) {
        b <- loaded$bundles[[om]]
        data.frame(`Omics layer` = .LAYER_LABEL[[om]],
                   `Bundle ID` = .recorded(b$manifest$bundle_id),
                   `Upstream preprocessing` = bundle_preprocessing_label(b, om),
                   `Native DE design` = bundle_de_design_label(b, om),
                   `Samples entering integration` = rule[[linked$omics[[om]]$rule]],
                   check.names = FALSE, stringsAsFactors = FALSE)
    }))
}


#' Experimental design of the integration run, as parameter/value rows
#'
#' @param samples Output of \code{bundle_sample_facts()}.
#' @inheritParams bundle_report_facts
#' @return Data frame: Parameter, Value.
bundle_design_table <- function(loaded, linked, samples, config) {
    org <- loaded$organism
    variables <- vapply(names(linked$biological), function(v) {
        cols <- linked$biological[[v]]
        sprintf("%s (%s)", v, paste(sprintf("%s: %s", tolower(.LAYER_LABEL[names(cols)]), cols),
                                    collapse = ", "))
    }, character(1))
    map <- bundle_sample_map_path(config)
    .parameter_table(c(
        Organism = .recorded(org$organism),
        `Study design` = sprintf("%d group(s); each layer's own design is under Omics Inputs",
                                 length(setdiff(names(samples$conditions), .NOT_RECORDED))),
        `Condition variable` = samples$condition_col,
        `Experimental groups` = paste(sprintf("%s (%d)", names(samples$conditions),
                                              samples$conditions), collapse = ", "),
        `Biological variables compared across layers` = paste(variables, collapse = "; "),
        `Sample correspondence` = if (is.null(map)) {
            "The bundles' own sample IDs, taken as the same sample where they are equal"
        } else paste("Sample mapping file:", basename(map))))
}

.parameter_table <- function(x) {
    data.frame(Parameter = names(x), Value = unname(x), stringsAsFactors = FALSE)
}


#' What was checked about the inputs, and on what basis
#'
#' The loader and linker stop on a mismatch, so a report exists only for inputs
#' that passed; each row says what that check covers. The one-to-one count is
#' taken from the links themselves.
#'
#' @inheritParams bundle_report_facts
#' @return Data frame: Check, Result, Basis.
bundle_check_table <- function(loaded, linked, contrasts, config) {
    org <- loaded$organism$per_omics
    declared <- tolower(.LAYER_LABEL[org$omics[org$source == "declared"]])
    links <- linked$links
    dup <- sum(duplicated(links[c("omics", "sample_id")])) +
        sum(duplicated(links[c("omics", "canonical_id")]))
    md <- linked$metadata_check
    n_missing <- sum(md$n_missing_in_one_omics)
    n_declared <- sum(contrasts$direction_source == "declared")
    pairing <- bundle_pairing_check(loaded, linked)
    row <- function(check, result, basis) {
        data.frame(Check = check, Result = result, Basis = basis, stringsAsFactors = FALSE)
    }
    rbind(
        row("Bundle integrity", "Passed",
            "Every part of every bundle matched its recorded checksum when it was loaded."),
        row("Organism", if (length(declared) == 0) "Recorded and consistent" else
                "No conflict; partly declared",
            if (length(declared) == 0) "Every bundle recorded the same organism." else
                paste0("Not recorded by: ", paste(declared, collapse = ", "),
                       ". Taken from this run's config for these layers.")),
        row("Sample links", if (dup == 0) "One-to-one" else paste(dup, "duplicated link(s)"),
            if (is.null(bundle_sample_map_path(config))) {
                "Samples are linked by equal IDs; no mapping file was given."
            } else "Samples are linked through the sample mapping file."),
        row("Biological variables", if (n_missing == 0) "Consistent" else
                sprintf("No conflict; %d value(s) missing in one layer", n_missing),
            paste0("Compared for samples present in more than one layer: ",
                   paste(md$variable, collapse = ", "), ".")),
        row("Pairing across layers", pairing[["result"]], pairing[["basis"]]),
        row("Contrast directions", "Consistent",
            if (n_declared == 0) "Numerator and denominator were recorded by every bundle." else
                sprintf("%d of %d directions were declared in this run's config, not recorded by the bundle.",
                        n_declared, nrow(contrasts))),
        row("Biological identity of linked samples", "Not checked",
            paste("The pipeline matches IDs and metadata. It cannot confirm that linked samples",
                  "come from the same biological specimen; that rests on the study design.")))
}


#' Readable name of each canonical contrast
#'
#' Without a contrast map the canonical key is a normalised string made for
#' matching ("trtxvsctl"); it is shown as its recorded levels
#' ("Trt_x_vs_Ctl"), else as the bundle's own label. A name chosen in the
#' map is kept. Display only: the keys themselves are not changed.
#'
#' @param contrasts Output of \code{resolve_bundle_contrasts()}.
#' @return Character vector, one per row; equal for the rows of one contrast.
bundle_contrast_names <- function(contrasts) {
    key <- contrasts$canonical_key
    first <- match(key, key)
    levels <- paste0(contrasts$numerator, "_vs_", contrasts$denominator)
    label <- contrasts$label[first]
    ifelse(key == normalize_contrast_key(levels), levels,
           ifelse(key == normalize_contrast_key(label), label, key))
}


#' Contrast correspondence for display
#'
#' @param contrasts Output of \code{resolve_bundle_contrasts()}.
#' @return Data frame, one row per canonical contrast and layer.
bundle_contrast_table <- function(contrasts) {
    data.frame(Contrast = bundle_contrast_names(contrasts),
               `Omics layer` = unname(.LAYER_LABEL[contrasts$omics]),
               `Label in the bundle` = contrasts$label,
               Numerator = contrasts$numerator, Denominator = contrasts$denominator,
               `Direction source` = contrasts$direction_source,
               `Layers with this contrast` = contrasts$n_omics,
               check.names = FALSE, stringsAsFactors = FALSE)
}


#' Where each bundle came from, as its manifest records it
#'
#' @param loaded Output of \code{load_selected_bundles()}.
#' @return Data frame, one row per bundle.
bundle_provenance_table <- function(loaded) {
    do.call(rbind, lapply(names(loaded$bundles), function(om) {
        m <- loaded$bundles[[om]]$manifest
        p <- m$provenance
        data.frame(`Omics layer` = .LAYER_LABEL[[om]], `Bundle ID` = .recorded(m$bundle_id),
                   `Created (UTC)` = .recorded(m$created_at_utc),
                   `Code revision` = .recorded(p$git_commit),
                   `Uncommitted changes` = .recorded_flag(p$git_dirty),
                   R = .recorded(p$r_version),
                   check.names = FALSE, stringsAsFactors = FALSE)
    }))
}

# A recorded TRUE/FALSE as yes/no, or "Not recorded".
.recorded_flag <- function(x) {
    if (isTRUE(x)) "Yes" else if (isFALSE(x)) "No" else .NOT_RECORDED
}
