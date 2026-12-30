# R/domain/multiomics/08d_engine_results.R
#
# The engines' own result tables, read for display in the bundle-mode report.
# Values are shown as the engines wrote them: nothing is refitted, rescaled or
# combined across engines. Only an engine whose status record says it completed
# is read (engines_ok()), whatever files its folder holds.

# One result CSV as text, so an ID such as "007" stays as it is; NULL when the
# file is missing, unreadable or lacks a needed column.
.read_engine_csv <- function(dir, file, need) {
    path <- file.path(dir, file)
    if (!file.exists(path)) return(NULL)
    x <- tryCatch(utils::read.csv(path, colClasses = "character", check.names = FALSE),
                  error = function(e) NULL)
    if (is.null(x) || nrow(x) == 0 || !all(need %in% names(x))) NULL else x
}

# Ranked features in one layout: the full ID and name beside every value, since
# the plots shorten long names. Rows are in the engine's own order, which is by
# absolute value within each layer and factor or component.
.ranked_features <- function(layer, axis, id, name, value, axis_label, value_label) {
    known <- !is.na(name) & nzchar(name)
    out <- data.frame(tools::toTitleCase(layer), axis,
                      as.integer(stats::ave(seq_along(id), layer, axis, FUN = seq_along)),
                      id, ifelse(known, name, id), as.numeric(value), stringsAsFactors = FALSE)
    stats::setNames(out, c("Omics layer", axis_label, "Rank", "Feature ID", "Name", value_label))
}


#' The result tables of every completed engine
#'
#' @param records Output of \code{read_engine_records()}.
#' @param integration_dir The run's \code{integration/} directory.
#' @param samples Output of \code{bundle_sample_facts()}, for the condition of
#'   each canonical sample.
#' @param lipids Output of \code{lipid_feature_classes()}; NULL without
#'   lipidomics.
#' @return Named list, one element per completed engine (see
#'   \code{mofa_result_tables()}, \code{diablo_result_tables()} and
#'   \code{snf_result_tables()}). A table whose file is missing is NULL. MOFA2
#'   and DIABLO with lipidomics also hold \code{lipid_classes}
#'   (\code{add_lipid_class_results()}).
engine_result_tables <- function(records, integration_dir, samples, lipids = NULL) {
    conditions <- stats::setNames(samples$availability$Condition,
                                  samples$availability$`Sample ID`)
    ok <- engines_ok(records)
    lapply(stats::setNames(ok, ok), function(e) {
        dir <- file.path(integration_dir, .ENGINE_DIR[[e]])
        layers <- engine_layers(records, e)
        tables <- switch(e, MOFA2 = mofa_result_tables(dir, conditions, layers),
                         DIABLO = diablo_result_tables(dir, conditions, layers),
                         SNF = snf_result_tables(dir, conditions))
        if (e == "SNF") tables else add_lipid_class_results(tables, e, dir, records, lipids)
    })
}


#' MOFA2 result tables for display
#'
#' @param dir The engine's output directory.
#' @param conditions Condition by canonical sample ID (named character).
#' @param layers Output of \code{engine_layers()}; other layers are not shown.
#' @return List: \code{variance} (percent, one row per factor), \code{scores}
#'   (one row per sample) and \code{weights} (top weights per layer and
#'   factor), for the factors in \code{mofa_factors.csv} when it can be read.
mofa_result_tables <- function(dir, conditions, layers) {
    f <- .read_engine_csv(dir, "mofa_factors.csv", c("sample_id", "Factor1"))
    factors <- grep("^Factor[0-9]+$", names(f), value = TRUE)
    current <- function(x) is.null(f) | x %in% factors
    # The first column of this file is headed "view" but holds the factor names.
    r2 <- .read_engine_csv(dir, "mofa_variance_explained.csv", "view")
    shown <- intersect(names(r2), layers)
    if (length(shown) > 0) {
        r2 <- r2[current(r2$view), , drop = FALSE]
        r2 <- data.frame(Factor = r2$view, lapply(r2[shown], as.numeric), stringsAsFactors = FALSE)
        names(r2)[-1] <- tools::toTitleCase(shown)
    } else r2 <- NULL
    top <- .read_engine_csv(dir, "mofa_top_features.csv", c("feature_id", "weight", "factor", "view"))
    if (!is.null(top)) top <- top[top$view %in% layers & current(top$factor), , drop = FALSE]
    if (identical(nrow(top), 0L)) top <- NULL
    list(variance = r2,
         scores = if (!is.null(f)) .score_table(f$sample_id, f[factors], conditions),
         weights = if (!is.null(top)) .ranked_features(
             top$view, top$factor, top$feature_id,
             top$original_name %||% rep(NA_character_, nrow(top)), top$weight, "Factor", "Weight"))
}


#' DIABLO result tables for display
#'
#' @inheritParams mofa_result_tables
#' @return List: \code{scores} (one row per layer and sample) and
#'   \code{loadings} (top loadings per layer and component).
diablo_result_tables <- function(dir, conditions, layers) {
    scores <- lapply(layers, function(l) {
        x <- .read_engine_csv(dir, paste0("diablo_scores_", l, ".csv"), "comp1")
        if (is.null(x)) return(NULL)
        # The sample IDs are the row names, written without a header.
        cbind(`Omics layer` = tools::toTitleCase(l),
              .score_table(x[[1]], x[grepl("^comp[0-9]+$", names(x))], conditions))
    })
    loadings <- lapply(layers, function(l) {
        x <- .read_engine_csv(dir, paste0("diablo_top_features_", l, ".csv"),
                              c("feature", "loading", "component"))
        if (is.null(x)) return(NULL)
        .ranked_features(rep(l, nrow(x)), x$component, x$feature,
                         x$original_name %||% rep(NA_character_, nrow(x)), x$loading,
                         "Component", "Loading")
    })
    list(scores = do.call(rbind, scores), loadings = do.call(rbind, loadings))
}


#' SNF result tables for display
#'
#' \code{snf_silhouette_scores.csv} holds no sample IDs. SNF computes the
#' widths from the fused network, in its sample order, so the widths are added
#' only when \code{snf_clusters.csv} lists the same samples in the same order
#' as the network's rows and columns, and the cluster columns of the two files
#' agree row by row. Otherwise they are left out, with the reason.
#'
#' @inheritParams mofa_result_tables
#' @return List: \code{clusters} (one row per sample), \code{by_condition}
#'   (samples per condition and cluster) and \code{no_widths} (why the
#'   silhouette widths are left out; NULL when they are shown).
snf_result_tables <- function(dir, conditions) {
    cl <- .read_engine_csv(dir, "snf_clusters.csv", c("sample_id", "cluster"))
    if (is.null(cl)) return(list(clusters = NULL, by_condition = NULL, no_widths = NULL))
    cond <- .condition_of(cl$sample_id, conditions)
    out <- data.frame(`Sample ID` = cl$sample_id, Condition = cond, Cluster = cl$cluster,
                      check.names = FALSE, stringsAsFactors = FALSE)
    sil <- .read_engine_csv(dir, "snf_silhouette_scores.csv", c("cluster", "sil_width"))
    net <- .read_engine_csv(dir, "snf_fused_network.csv", character(0))
    no_widths <- if (is.null(sil)) "the silhouette file is missing or cannot be read" else
        if (is.null(net)) "the fused network, which gives their sample order, is missing or cannot be read" else
        # The network's first column holds its row names.
        if (!identical(net[[1]], cl$sample_id) || !identical(names(net)[-1], cl$sample_id)) {
            "the cluster table and the fused network do not list the same samples in the same order"
        } else if (!identical(sil$cluster, cl$cluster)) {
            "the clusters in the silhouette file do not match the cluster table"
        }
    if (is.null(no_widths)) out$`Silhouette width` <- as.numeric(sil$sil_width)
    numbers <- as.character(sort(as.integer(unique(cl$cluster))))
    tab <- table(factor(cond, sort(unique(cond), method = "radix")), factor(cl$cluster, numbers))
    by_condition <- data.frame(Condition = rownames(tab), unclass(tab), row.names = NULL,
                               stringsAsFactors = FALSE)
    names(by_condition)[-1] <- paste("Cluster", numbers)
    list(clusters = out, by_condition = by_condition, no_widths = no_widths)
}

.condition_of <- function(ids, conditions) {
    x <- unname(conditions[ids])
    ifelse(is.na(x), .NOT_RECORDED, x)
}

.score_table <- function(ids, scores, conditions) {
    data.frame(`Sample ID` = ids, Condition = .condition_of(ids, conditions),
               lapply(scores, as.numeric), check.names = FALSE, stringsAsFactors = FALSE)
}


#' What each engine asks, of which samples, and whether it is told the condition
#'
#' Descriptive only: it states how the methods differ and compares no results.
#'
#' @param records Output of \code{read_engine_records()}.
#' @return Data frame, one row per engine.
#' @examples
#' engine_comparison_table(data.frame(engine = "SNF", status = "ok",
#'                                    sample_rule = "complete", n_samples_used = 10L))
engine_comparison_table <- function(records) {
    question <- c(MOFA2 = "Shared and layer-specific sources of variation",
                  DIABLO = "Feature combinations, correlated between layers, associated with the condition",
                  SNF = "Which samples resemble each other over all layers")
    gives <- c(MOFA2 = "Continuous factors", DIABLO = "Components per layer",
               SNF = "Sample network and clusters")
    done <- records$status == "ok"
    rule <- c(union = "Union", complete = "Complete cases")[records$sample_rule]
    data.frame(Method = records$engine, Question = unname(question[records$engine]),
               `Samples analysed` = ifelse(done, sprintf("%s (%s)", rule, records$n_samples_used),
                                           paste0("None (", records$status, ")")),
               `Condition labels used in the fit` = ifelse(records$engine == "DIABLO", "Yes", "No"),
               Result = unname(gives[records$engine]), check.names = FALSE, stringsAsFactors = FALSE)
}
