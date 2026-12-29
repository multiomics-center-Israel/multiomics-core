# R/domain/multiomics/08c_engine_records.R
#
# What the integration engines recorded about their run, read for the
# bundle-mode report. integration/engine_status.csv decides which engines have
# results: a PNG or CSV in an engine's folder never does. Settings are shown as
# requested (config, else the engine's default) beside what the run recorded;
# a value no record holds is reported as not recorded.

# The engine settings the report shows: config block, key, label and the
# default run_*_integration() applies. A test compares these defaults with the
# engines' code.
.ENGINE_SETTINGS <- list(
    list("MOFA2", "mofa2", "num_factors", "Number of factors", 10),
    list("MOFA2", "mofa2", "convergence_mode", "Convergence mode", "fast"),
    list("MOFA2", "mofa2", "scale_views", "Scale layers to unit variance", TRUE),
    list("DIABLO", "diablo", "ncomp", "Number of components", 2),
    list("DIABLO", "diablo", "design_matrix", "Between-layer design", "full"),
    list("DIABLO", "diablo", "circos_cutoff", "Circos plot similarity cutoff", 0.7),
    list("SNF", "snf", "K", "Number of neighbors (K)", 20),
    list("SNF", "snf", "alpha", "Alpha", 0.5),
    list("SNF", "snf", "T", "Fusion iterations (T)", 20),
    list("SNF", "snf", "n_clusters", "Number of clusters", 2))

# Files an engine writes: name pattern, what it holds, and, for a plot of two
# factors, how many factors it needs.
.ENGINE_FILES <- list(
    MOFA2 = list(
        list("mofa_factors.csv", "Factor values per sample"),
        list("mofa_variance_explained.csv", "Variance explained per layer and factor"),
        list("mofa_weights_<layer>.csv", "Weights of every feature, per layer"),
        list("mofa_top_features.csv", "Highest absolute weights per layer and factor"),
        list("mofa_model.hdf5", "Trained model"),
        list("mofa_variance_heatmap.png", "Variance explained heatmap"),
        list("mofa_factors_1_2.png", "Factor 1 vs 2", 2),
        list("mofa_factors_1_2_labeled.png", "Factor 1 vs 2 with sample names", 2),
        list("mofa_factors_1_3.png", "Factor 1 vs 3", 3),
        list("mofa_top_weights_<layer>.png", "Top weights per layer")),
    DIABLO = list(
        list("diablo_scores_<layer>.csv", "Sample scores per layer"),
        list("diablo_top_features_<layer>.csv", "Highest absolute loadings per layer"),
        list("diablo_design_matrix.csv", "Between-layer design matrix"),
        list("diablo_sample_plot.png", "Sample scores plot"),
        list("diablo_feature_heatmap.png", "Feature heatmap"),
        list("diablo_circos.png", "Circos plot")),
    SNF = list(
        list("snf_clusters.csv", "Cluster of each sample"),
        list("snf_silhouette_scores.csv", "Silhouette width of each sample"),
        list("snf_fused_network.csv", "Fused similarity network"),
        list("snf_network_heatmap.png", "Fused network heatmap"),
        list("snf_silhouette.png", "Silhouette plot")))


#' The engines' status records, one row per engine
#'
#' Reads \code{integration/engine_status.csv}, the file
#' \code{summarize_engine_status()} writes (also when an engine failed). An
#' engine without a row there is \code{"not recorded"}, never successful.
#'
#' Its target is re-read on every run: when an engine target errors, {targets}
#' keeps the summary's earlier value, and a report depending on that alone
#' would keep showing the last successful run.
#'
#' @param integration_dir The run's \code{integration/} directory.
#' @return Data frame with the columns of \code{engine_status.csv}, all
#'   character except the three sample counts (integer); engines in the order
#'   MOFA2, DIABLO, SNF.
read_engine_records <- function(integration_dir) {
    path <- file.path(integration_dir, "engine_status.csv")
    counts <- c("n_samples_union", "n_samples_used", "n_samples_excluded")
    cols <- c("engine", "status", "reason", "requested", "sample_rule", counts,
              "feature_selection", "views", "seed", "package_version", "notes")
    found <- if (file.exists(path)) {
        utils::read.csv(path, colClasses = "character", na.strings = c("NA", ""))
    } else data.frame(engine = character(0))
    engines <- names(.ENGINE_DIR)
    out <- data.frame(engine = engines, stringsAsFactors = FALSE)
    for (cn in cols[-1]) out[[cn]] <- found[[cn]][match(engines, found$engine)] %||%
        rep(NA_character_, length(engines))
    for (cn in counts) out[[cn]] <- as.integer(out[[cn]])
    unknown <- is.na(out$status)
    out$status[unknown] <- "not recorded"
    out$reason[unknown] <- "integration/engine_status.csv has no record for this engine"
    out
}


#' Which engines completed, by their status record
#'
#' @param records Output of \code{read_engine_records()}.
#' @return Character vector of engine names.
engines_ok <- function(records) records$engine[records$status == "ok"]


#' Per-layer feature counts from the engines' status records
#'
#' Reads the \code{views} text \code{mod_multiomics_engine()} writes. Text of
#' another form gives no rows rather than guessed counts.
#'
#' @param records Output of \code{read_engine_records()}.
#' @return Data frame: engine, assay, n_input, n_missing, n_constant (both NA
#'   for MOFA2, which records only the usable count), n_usable, n_selected (NA
#'   when selection was not reached); zero rows when nothing was recorded.
#' @examples
#' engine_feature_counts(data.frame(engine = "SNF",
#'     views = "proteomics:5 selected,2 with missing values dropped,1 constant dropped,9 features in"))
engine_feature_counts <- function(records) {
    mofa <- "^(\\w+):(\\d+|NA) selected of (\\d+) usable/(\\d+) features,"
    other <- paste0("^(\\w+):(\\d+) selected,(\\d+) with missing values dropped,",
                    "(\\d+) constant dropped,(\\d+) features in$")
    num <- function(x) suppressWarnings(as.integer(x))
    rows <- lapply(seq_len(nrow(records)), function(i) {
        if (is.na(records$views[i])) return(NULL)
        lapply(strsplit(records$views[i], "; ", fixed = TRUE)[[1]], function(v) {
            m <- regmatches(v, regexec(mofa, v))[[1]]
            if (length(m) > 0) {
                n <- list(input = num(m[5]), missing = NA_integer_, constant = NA_integer_,
                          usable = num(m[4]))
            } else {
                m <- regmatches(v, regexec(other, v))[[1]]
                if (length(m) == 0) return(NULL)
                n <- list(input = num(m[6]), missing = num(m[4]), constant = num(m[5]),
                          usable = num(m[6]) - num(m[4]) - num(m[5]))
            }
            data.frame(engine = records$engine[i], assay = m[2], n_input = n$input,
                       n_missing = n$missing, n_constant = n$constant, n_usable = n$usable,
                       n_selected = num(m[3]), stringsAsFactors = FALSE)
        })
    })
    empty <- data.frame(engine = character(0), assay = character(0), n_input = integer(0),
                        n_missing = integer(0), n_constant = integer(0),
                        n_usable = integer(0), n_selected = integer(0),
                        stringsAsFactors = FALSE)
    do.call(rbind, c(list(empty), unlist(rows, recursive = FALSE)))
}


#' The layers an engine analysed, by its status record
#'
#' Files of any other layer in the engine's folder are not results of this run.
#'
#' @param records Output of \code{read_engine_records()}.
#' @param engine Engine name.
#' @return Character vector of assay names, in the engine's order; empty when
#'   the record names none.
engine_layers <- function(records, engine) {
    n <- engine_feature_counts(records)
    n$assay[n$engine == engine & !is.na(n$n_selected) & n$n_selected > 0]
}


#' Selected features per layer, one column per engine
#'
#' Only a completed engine analysed the features it selected; for any other
#' the cell holds its status.
#'
#' @param counts Output of \code{engine_feature_counts()}.
#' @param records Output of \code{read_engine_records()}.
#' @param linked Output of \code{link_bundle_samples()}.
#' @param n_input Features per MAE assay (named integer).
#' @return Data frame, one row per layer.
selected_feature_table <- function(counts, records, linked, n_input) {
    omics <- names(linked$omics)
    assays <- unname(.BUNDLE_ASSAY[omics])
    out <- data.frame(`Omics layer` = unname(.LAYER_LABEL[omics]),
                      `Biological samples` = as.integer(table(factor(linked$links$omics, omics))),
                      `Input features` = unname(n_input[assays]),
                      check.names = FALSE, stringsAsFactors = FALSE)
    for (i in seq_len(nrow(records))) {
        e <- records$engine[i]
        n <- counts$n_selected[counts$engine == e][match(assays, counts$assay[counts$engine == e])]
        out[[paste(e, "selected")]] <- if (records$status[i] == "ok") {
            ifelse(is.na(n), .NOT_RECORDED, as.character(n))
        } else rep(paste0("\u2014 (", records$status[i], ")"), length(assays))
    }
    out
}


#' Engine settings: requested, and used where the run recorded it
#'
#' \code{Requested} is the config value, else the engine's default.
#' \code{Used} comes from the status record (seed) or is counted in the
#' engine's own result tables (factors, components, clusters). Every other
#' setting has no record of the value used and says so.
#'
#' @param config Validated config.
#' @param records Output of \code{read_engine_records()}.
#' @param integration_dir The run's \code{integration/} directory.
#' @param seeds Named list, engine -> the seed its config slice resolved
#'   (\code{multiomics_engine_config()}).
#' @return Data frame: Engine, Setting, Requested, Source, Used.
engine_settings_table <- function(config, records, integration_dir, seeds) {
    mo <- config$modes$multiomics
    row <- function(engine, label, value, default, used) {
        show <- function(v) if (is.matrix(v) || length(v) > 1) "user-supplied matrix" else as.character(v)
        data.frame(Engine = engine, Setting = label, Requested = show(value %||% default),
                   Source = if (is.null(value)) "pipeline default" else "config",
                   Used = used, stringsAsFactors = FALSE)
    }
    rows <- lapply(.ENGINE_SETTINGS, function(s) {
        done <- s[[1]] %in% engines_ok(records)
        used <- if (!done) paste("Engine", records$status[records$engine == s[[1]]]) else
            engine_setting_used(s[[1]], s[[3]], integration_dir, engine_layers(records, s[[1]]))
        row(s[[1]], s[[4]], mo$integration[[s[[2]]]][[s[[3]]]], s[[5]], used)
    })
    seed_rows <- lapply(records$engine, function(e) {
        own <- if (e == "MOFA2") mo$integration$mofa2$seed
        r <- records[records$engine == e, ]
        row(e, "Seed", own %||% config$params$seed, seeds[[e]],
            if (r$status == "ok") .recorded(r$seed) else paste("Engine", r$status))
    })
    out <- do.call(rbind, c(rows, seed_rows))
    out <- out[order(match(out$Engine, records$engine)), , drop = FALSE]
    rownames(out) <- NULL
    out
}


#' The value of a setting an engine's result tables show
#'
#' @inheritParams engine_result_count
#' @return One string, "Not recorded" when no result table shows it.
engine_setting_used <- function(engine, key, integration_dir, layers) {
    n <- engine_result_count(engine, key, integration_dir, layers)
    if (n > 0) paste(n, "(counted in the results)") else .NOT_RECORDED
}


#' Factors, components or clusters counted in an engine's result tables
#'
#' @param engine Engine name.
#' @param key Config key of the setting.
#' @param integration_dir The run's \code{integration/} directory.
#' @param layers Output of \code{engine_layers()}; DIABLO writes one score
#'   table per layer.
#' @return Integer; 0 when no result table shows the setting.
engine_result_count <- function(engine, key, integration_dir, layers) {
    dir <- file.path(integration_dir, .ENGINE_DIR[[engine]])
    header <- function(files) {
        f <- file.path(dir, files)
        f <- f[file.exists(f)]
        if (length(f) == 0) character(0) else names(utils::read.csv(f[1], nrows = 1))
    }
    switch(paste(engine, key),
        "MOFA2 num_factors" = sum(grepl("^Factor[0-9]+$", header("mofa_factors.csv"))),
        "DIABLO ncomp" = sum(grepl("^comp[0-9]+$", header(sprintf("diablo_scores_%s.csv", layers)))),
        "SNF n_clusters" = {
            f <- file.path(dir, "snf_clusters.csv")
            if (file.exists(f)) length(unique(utils::read.csv(f)$cluster)) else 0L
        }, 0L)
}


#' Files of the integration run, by engine
#'
#' For a completed engine, the files it writes, each present, missing, or not
#' applicable to this run (a plot of a factor the model does not have). A file
#' of a factor or layer this run does not have is an older one: it is listed,
#' but never as "Written". For any
#' other engine only its status record: files left in its folder are not
#' results of this run, and are counted, not listed.
#'
#' @param records Output of \code{read_engine_records()}.
#' @param integration_dir The run's \code{integration/} directory.
#' @return List: \code{files} (data frame: Engine, File, Contents,
#'   Availability; "Written" marks the files that exist and belong to this
#'   run) and \code{ignored} (named integer: files not listed per engine that
#'   did not complete; engines with none are left out).
engine_output_table <- function(records, integration_dir) {
    row <- function(engine, file, contents, available) {
        data.frame(Engine = engine, File = file, Contents = contents,
                   Availability = available, stringsAsFactors = FALSE)
    }
    as_regex <- function(name) {
        paste0("^", sub("<layer>", "(\\w+)", gsub(".", "\\.", name, fixed = TRUE), fixed = TRUE), "$")
    }
    has_summary <- file.exists(file.path(integration_dir, "engine_status.csv"))
    rows <- list(row("All", "integration/engine_status.csv", "Status record of every engine",
                     if (has_summary) "Written" else "Missing"))
    ignored <- integer(0)
    for (e in records$engine) {
        sub_dir <- .ENGINE_DIR[[e]]
        dir <- file.path(integration_dir, sub_dir)
        files <- setdiff(basename(list.files(dir)), list.dirs(dir, FALSE, FALSE))
        shown <- function(f) file.path("integration", sub_dir, f)
        if ("engine_status.csv" %in% files && records$status[records$engine == e] != "not recorded") {
            rows <- c(rows, list(row(e, shown("engine_status.csv"),
                                     "Status record of this engine", "Written")))
            files <- setdiff(files, "engine_status.csv")
        }
        if (!e %in% engines_ok(records)) {
            if (length(files) > 0) ignored[e] <- length(files)
            next
        }
        layers <- engine_layers(records, e)
        n_factors <- if (e == "MOFA2") engine_result_count(e, "num_factors", integration_dir, layers) else 0L
        for (known in .ENGINE_FILES[[e]]) {
            hit <- grep(as_regex(known[[1]]), files, value = TRUE)
            per_layer <- grepl("<layer>", known[[1]], fixed = TRUE)
            # One file per layer the engine used, so that a single missing
            # layer is named; the pattern itself when no layer is recorded.
            expected <- if (!per_layer) known[[1]] else if (length(layers) == 0) {
                if (length(hit) == 0) known[[1]]
            } else vapply(layers, function(l) sub("<layer>", l, known[[1]], fixed = TRUE), "",
                          USE.NAMES = FALSE)
            absent <- setdiff(expected, hit)
            if (length(known) == 3 && n_factors > 0 && n_factors < known[[3]]) {
                # Also when the file is there: an older run had more factors.
                rows <- c(rows, list(row(e, shown(known[[1]]), known[[2]], sprintf(
                    "Not applicable (only %s)", if (n_factors == 1) "one factor" else "two factors"))))
            } else {
                # The gene-symbol weight plot belongs to its layer.
                layer <- sub("_genesymbol$", "", sub(as_regex(known[[1]]), "\\1", hit))
                state <- if (per_layer) ifelse(layer %in% layers, "Written", "Not from this run (layer not used)") else
                    rep("Written", length(hit))
                if (length(hit) > 0) rows <- c(rows, list(row(e, shown(hit), known[[2]], state)))
                if (length(absent) > 0) rows <- c(rows, list(row(e, shown(absent), known[[2]], "Missing")))
            }
            files <- setdiff(files, hit)
        }
        # Not a file the engine is known to write, so not vouched for.
        if (length(files) > 0) {
            rows <- c(rows, list(row(e, shown(files), "Other file in the folder", "Not a known output")))
        }
    }
    list(files = do.call(rbind, rows), ignored = ignored)
}
