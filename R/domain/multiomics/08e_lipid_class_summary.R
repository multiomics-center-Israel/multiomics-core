# R/domain/multiomics/08e_lipid_class_summary.R
#
# The lipid class of the lipidomics features in the MOFA2 and DIABLO results,
# for the bundle-mode report. The classes are the ones the lipidomics run
# stored in its bundle; no name is parsed here. Everything is a count or a mean
# of values the engines exported: no test, and nothing is refitted.

.LIPID_ASSAY         <- .BUNDLE_ASSAY[["lipidomics"]]
.LIPID_CLASS_UNKNOWN <- "Unknown / not annotated"
.LIPID_ID_UNMATCHED  <- "ID not matched"
.LIPID_CLASS_NONE    <- c(.LIPID_CLASS_UNKNOWN, .LIPID_ID_UNMATCHED)
.LIPID_OWN_NAME      <- " (own name)"


#' The lipid class of every lipidomics feature, from the bundle's annotation
#'
#' @param mae Union-sample MAE from \code{build_mae_from_bundles()}; its
#'   \code{rowData} is the bundle's own feature annotation, keyed by feature ID.
#' @return Data frame, one row per lipidomics feature: \code{feature_id},
#'   \code{name}, \code{lipid_class} (a missing, empty or "Unknown" class is
#'   "Unknown / not annotated"), \code{own_name} (TRUE when the class is only
#'   the lipid's own name; NA when the bundle does not allow to tell) and
#'   \code{shared} (the ID also occurs in another layer). NULL when the run has
#'   no lipidomics layer.
lipid_feature_classes <- function(mae) {
    if (!.LIPID_ASSAY %in% names(mae)) return(NULL)
    lipids <- mae[[.LIPID_ASSAY]]
    ids <- rownames(lipids)
    rd <- SummarizedExperiment::rowData(lipids)
    cls <- trimws(as.character(rd$lipid_class %||% rep(NA_character_, length(ids))))
    cls[is.na(cls) | !nzchar(cls) | cls == "Unknown"] <- .LIPID_CLASS_UNKNOWN
    source <- as.character(rd$class_source %||% rep(NA_character_, length(ids)))
    own <- source == .class_source_levels[["own_name"]]
    # Without a recorded source, or with a class from the input table, the class
    # can still be the lipid's whole name.
    unsure <- is.na(source) | source == .class_source_levels[["input_parser"]]
    whole <- cls == trimws(as.character(rd$shorthand_name %||% rep(NA_character_, length(ids))))
    own[unsure] <- whole[unsure]
    own[cls == .LIPID_CLASS_UNKNOWN] <- FALSE
    others <- lapply(setdiff(names(mae), .LIPID_ASSAY), function(a) rownames(mae[[a]]))
    # Only the lipid layer, so that a shared ID gets the lipid's name.
    name <- build_feature_name_map(suppressMessages(suppressWarnings(mae[, , .LIPID_ASSAY])))
    data.frame(feature_id = ids, name = unname(name[ids]), lipid_class = cls,
               own_name = own, shared = ids %in% unlist(others), stringsAsFactors = FALSE)
}


#' Rows of the lipid annotation that exported feature IDs belong to
#'
#' DIABLO exports the IDs unchanged. MOFA2 appends the layer's name to an ID
#' that two layers share, and \code{run_mofa2_integration()} replaces non-ASCII
#' characters. The first is undone, only for an ID that is in another layer
#' too. An ID that could stand for two lipids is not matched, never guessed.
#'
#' @param ids Feature IDs as exported.
#' @param lipids Output of \code{lipid_feature_classes()}.
#' @param engine \code{"MOFA2"} or \code{"DIABLO"}.
#' @return Integer row numbers in \code{lipids}; NA for an ID without a match.
#' @examples
#' lipids <- data.frame(feature_id = c("F1", "F2"), shared = c(TRUE, FALSE))
#' match_lipid_ids(c("F1_lipidomics", "F2_lipidomics"), lipids, "MOFA2")  # 1 NA
match_lipid_ids <- function(ids, lipids, engine) {
    exact <- match(ids, lipids$feature_id)
    if (engine != "MOFA2") return(exact)
    suffix <- paste0("_", .LIPID_ASSAY)
    renamed <- match(ids, ifelse(lipids$shared, paste0(lipids$feature_id, suffix), NA),
                     incomparables = NA)
    ascii <- iconv(lipids$feature_id, from = "UTF-8", to = "ASCII//TRANSLIT", sub = "")
    ascii <- ascii[!is.na(ascii) & ascii != lipids$feature_id]
    out <- ifelse(is.na(exact), renamed, exact)
    out[(!is.na(exact) & !is.na(renamed)) | ids %in% c(ascii, paste0(ascii, suffix))] <- NA
    out
}

# Class of each exported ID. A class that is only the lipid's own name, and an
# ID without a match, say so.
.lipid_class_of <- function(ids, lipids, engine) {
    cls <- paste0(lipids$lipid_class, ifelse(lipids$own_name %in% TRUE, .LIPID_OWN_NAME, ""))
    cls <- cls[match_lipid_ids(ids, lipids, engine)]
    ifelse(is.na(cls), .LIPID_ID_UNMATCHED, cls)
}

.is_biological_class <- function(cls) !cls %in% .LIPID_CLASS_NONE & !endsWith(cls, .LIPID_OWN_NAME)

# The bundle's name of each exported ID. The engines look names up in one list
# for all layers, so their name can be that of another layer's feature. An ID
# without a match is shown as it is.
.lipid_name_of <- function(ids, lipids, engine) {
    name <- lipids$name[match_lipid_ids(ids, lipids, engine)]
    ifelse(is.na(name), ids, name)
}


#' Add the lipid class and the bundle's lipid names to a table of ranked features
#'
#' A column is added after \code{Name}, and \code{Name} is the bundle's own for
#' lipids; every other value and the row order stay as they are. Features of
#' other layers keep their name, and their class is "Not applicable".
#'
#' @param tab A \code{weights} or \code{loadings} table of
#'   \code{engine_result_tables()}, or NULL.
#' @inheritParams match_lipid_ids
#' @return \code{tab} with a \code{Lipid class} column.
add_lipid_class <- function(tab, lipids, engine) {
    if (is.null(tab)) return(NULL)
    is_lipid <- tab$`Omics layer` == .LAYER_LABEL[["lipidomics"]]
    cls <- rep("Not applicable", nrow(tab))
    cls[is_lipid] <- .lipid_class_of(tab$`Feature ID`[is_lipid], lipids, engine)
    tab$Name[is_lipid] <- .lipid_name_of(tab$`Feature ID`[is_lipid], lipids, engine)
    at <- match("Name", names(tab))
    data.frame(tab[seq_len(at)], `Lipid class` = cls, tab[-seq_len(at)],
               check.names = FALSE, stringsAsFactors = FALSE)
}


#' How many features have a biological class
#'
#' @param ids Named list of exported feature IDs, one entry per set of features.
#' @inheritParams match_lipid_ids
#' @return Data frame, one row per set. A class that is only the lipid's own
#'   name is counted apart and is not covered. When the bundle does not allow to
#'   tell the two apart, both and the coverage are "Not recorded".
lipid_class_coverage <- function(ids, lipids, engine) {
    rows <- lapply(ids, function(set) {
        cls <- .lipid_class_of(set, lipids, engine)
        c(length(cls), sum(.is_biological_class(cls)), sum(endsWith(cls, .LIPID_OWN_NAME)),
          sum(cls == .LIPID_CLASS_UNKNOWN), sum(cls == .LIPID_ID_UNMATCHED))
    })
    n <- do.call(rbind, rows)
    out <- data.frame(names(ids), n, 100 * n[, 2] / n[, 1], row.names = NULL, stringsAsFactors = FALSE)
    names(out) <- c("Features", "Lipid features", "Biological class", "Own name only",
                    .LIPID_CLASS_NONE, "Biological class coverage (%)")
    if (anyNA(lipids$own_name)) {
        out[c("Biological class", "Own name only", "Biological class coverage (%)")] <- .NOT_RECORDED
    }
    out
}

# Biological classes by number of features, then the lipids that are their own
# class, then those without a class.
.lipid_class_order <- function(cls) {
    n <- table(cls)
    known <- setdiff(names(n), .LIPID_CLASS_NONE)
    c(known[order(!.is_biological_class(known), -n[known], known, method = "radix")],
      intersect(.LIPID_CLASS_NONE, names(n)))
}


#' MOFA2 lipid classes, per factor
#'
#' The means use every lipid in \code{mofa_weights_lipidomics.csv}, not only
#' the top features. The file is used only when it holds as many lipids as the
#' engine recorded and agrees with the table of top weights.
#'
#' @param dir The engine's output directory.
#' @param lipids Output of \code{lipid_feature_classes()}.
#' @param weights The \code{weights} table of \code{mofa_result_tables()}.
#' @param n_selected Lipids in the model, by the engine's status record.
#' @return List: \code{problem} (why there is no summary, or NULL),
#'   \code{summary} (one row per factor and class), \code{coverage} and
#'   \code{features} (one row per lipid, with its weight on every factor).
mofa_lipid_classes <- function(dir, lipids, weights, n_selected) {
    file <- paste0("mofa_weights_", .LIPID_ASSAY, ".csv")
    fail <- function(...) list(problem = paste0(...))
    w <- .read_engine_csv(dir, file, c("feature_id", "Factor1"))
    if (is.null(w)) return(fail(file, " is missing or cannot be read"))
    top <- weights[weights$`Omics layer` == .LAYER_LABEL[["lipidomics"]], , drop = FALSE]
    if (NROW(top) == 0) return(fail("the top lipid weights are missing or cannot be read"))
    if (nrow(w) != n_selected || anyDuplicated(w$feature_id) > 0) {
        return(fail(file, " does not hold the lipids that the engine recorded"))
    }
    factors <- unique(top$Factor)
    if (!all(factors %in% names(w))) return(fail(file, " does not hold every factor"))
    values <- suppressWarnings(vapply(w[factors], as.numeric, numeric(nrow(w))))
    values <- matrix(values, nrow = nrow(w), dimnames = list(NULL, factors))
    if (!all(is.finite(values))) return(fail(file, " holds weights that are not numbers"))
    at <- cbind(match(top$`Feature ID`, w$feature_id), match(top$Factor, factors))
    if (!identical(values[at], top$Weight)) {
        return(fail(file, " and mofa_top_features.csv do not agree"))
    }

    cls <- .lipid_class_of(w$feature_id, lipids, "MOFA2")
    classes <- .lipid_class_order(cls)
    top_cls <- .lipid_class_of(top$`Feature ID`, lipids, "MOFA2")
    summary <- do.call(rbind, lapply(factors, function(f) data.frame(
        Factor = f, `Lipid class` = classes,
        `Model features` = as.integer(table(factor(cls, classes))),
        `Top-ranked features` = as.integer(table(factor(top_cls[top$Factor == f], classes))),
        `Mean absolute weight` = as.numeric(tapply(abs(values[, f]), factor(cls, classes), mean)),
        check.names = FALSE, stringsAsFactors = FALSE)))
    list(problem = NULL, summary = summary,
         coverage = lipid_class_coverage(
             c(list(`All lipids in the model` = w$feature_id),
               stats::setNames(lapply(factors, function(f) top$`Feature ID`[top$Factor == f]),
                               paste(factors, "top-ranked"))), lipids, "MOFA2"),
         features = data.frame(`Feature ID` = w$feature_id,
                               Name = .lipid_name_of(w$feature_id, lipids, "MOFA2"),
                               `Lipid class` = cls, values,
                               check.names = FALSE, stringsAsFactors = FALSE))
}


#' DIABLO lipid classes, per component, among the exported top features
#'
#' DIABLO exports only the features with the highest absolute loadings, so
#' there is no count or mean over the whole model.
#'
#' @param loadings The \code{loadings} table of \code{diablo_result_tables()},
#'   with \code{add_lipid_class()} applied.
#' @inheritParams mofa_lipid_classes
#' @return List: \code{problem}, \code{summary} (one row per component and
#'   class), \code{coverage} and \code{features} (the exported lipids).
diablo_lipid_classes <- function(loadings, lipids, n_selected) {
    top <- loadings[loadings$`Omics layer` == .LAYER_LABEL[["lipidomics"]], , drop = FALSE]
    if (NROW(top) == 0) {
        return(list(problem = "the top lipid loadings are missing or cannot be read"))
    }
    comps <- unique(top$Component)
    if (anyDuplicated(top[c("Component", "Feature ID")]) > 0 ||
        any(table(top$Component) > n_selected)) {
        return(list(problem = "the top lipid loadings do not fit the lipids that the engine recorded"))
    }
    summary <- do.call(rbind, lapply(comps, function(cp) {
        cls <- top$`Lipid class`[top$Component == cp]
        classes <- .lipid_class_order(cls)
        data.frame(Component = cp, `Lipid class` = classes,
                   `Top-ranked features` = as.integer(table(factor(cls, classes))),
                   check.names = FALSE, stringsAsFactors = FALSE)
    }))
    ids <- lapply(comps, function(cp) top$`Feature ID`[top$Component == cp])
    rownames(top) <- NULL
    list(problem = NULL, summary = summary,
         coverage = lipid_class_coverage(stats::setNames(ids, paste(comps, "top-ranked")),
                                         lipids, "DIABLO"),
         features = top[setdiff(names(top), "Omics layer")])
}


#' Add the lipid classes and names to one engine's result tables
#'
#' @param tables Output of \code{mofa_result_tables()} or
#'   \code{diablo_result_tables()}.
#' @param records Output of \code{read_engine_records()}.
#' @inheritParams match_lipid_ids
#' @inheritParams mofa_lipid_classes
#' @return \code{tables} with the class and the bundle's name in its feature
#'   table, and the elements \code{lipid_classes} and \code{lipid_names_differ}
#'   (the engine wrote another name for a lipid in that table); unchanged when
#'   the engine used no lipidomics.
add_lipid_class_results <- function(tables, engine, dir, records, lipids) {
    n <- engine_feature_counts(records)
    n <- n$n_selected[n$engine == engine & n$assay == .LIPID_ASSAY]
    if (is.null(lipids) || !.LIPID_ASSAY %in% engine_layers(records, engine)) return(tables)
    slot <- c(MOFA2 = "weights", DIABLO = "loadings")[[engine]]
    exported <- tables[[slot]]$Name
    tables[[slot]] <- add_lipid_class(tables[[slot]], lipids, engine)
    tables$lipid_names_differ <- !identical(tables[[slot]]$Name, exported)
    tables$lipid_classes <- if (engine == "MOFA2") {
        mofa_lipid_classes(dir, lipids, tables$weights, n)
    } else diablo_lipid_classes(tables$loadings, lipids, n)
    tables
}


#' Bars of one value per lipid class, one panel per factor or component
#'
#' @param summary The \code{summary} of \code{mofa_lipid_classes()} or
#'   \code{diablo_lipid_classes()}.
#' @param value Column to draw.
#' @param max_classes Most classes drawn; those with the most features are
#'   kept. Lipids without a class are always drawn.
#' @return A ggplot; \code{attr(, "n_hidden")} is the number of classes left out.
#' @examples
#' plot_lipid_classes(data.frame(Component = "comp1", `Lipid class` = c("PC", "TG"),
#'                               `Top-ranked features` = c(3, 1), check.names = FALSE),
#'                    "Top-ranked features")
plot_lipid_classes <- function(summary, value, max_classes = 20) {
    axis <- names(summary)[1]
    size <- intersect(c("Model features", "Top-ranked features"), names(summary))[1]
    total <- tapply(summary[[size]], summary$`Lipid class`, sum)
    classes <- .lipid_class_order(rep(names(total), total))
    none <- intersect(classes, .LIPID_CLASS_NONE)
    shown <- c(utils::head(setdiff(classes, none), max_classes), none)
    d <- data.frame(axis = factor(summary[[axis]], unique(summary[[axis]])),
                    class = factor(summary$`Lipid class`, rev(shown)),
                    value = summary[[value]],
                    known = .is_biological_class(summary$`Lipid class`))
    d <- d[!is.na(d$class), , drop = FALSE]
    # A mean needs the number of lipids behind it, which is the same for every factor.
    n <- summary$`Model features`[match(shown, summary$`Lipid class`)]
    labels <- stats::setNames(if (is.null(n)) shown else sprintf("%s (%d)", shown, n), shown)
    p <- ggplot2::ggplot(d, ggplot2::aes(x = value, y = class, fill = known)) +
        ggplot2::geom_col(width = 0.7) +
        ggplot2::facet_wrap(~ axis, ncol = 3) +
        ggplot2::scale_fill_manual(values = c(`TRUE` = "steelblue", `FALSE` = "grey70"),
                                   guide = "none") +
        ggplot2::scale_y_discrete(labels = labels) +
        ggplot2::labs(x = value, y = NULL) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                       panel.spacing.x = ggplot2::unit(1.5, "lines"))
    attr(p, "n_hidden") <- length(classes) - length(shown)
    p
}

# Figure height in inches for plot_lipid_classes(); knitr evaluates it also for
# a chunk that is not run, so it takes a missing summary.
.lipid_plot_height <- function(summary, max_classes = 20) {
    if (is.null(summary)) return(4)
    n_rows <- ceiling(length(unique(summary[[1]])) / 3)
    n_classes <- min(length(unique(summary$`Lipid class`)), max_classes + length(.LIPID_CLASS_NONE))
    n_rows * (0.7 + 0.24 * n_classes) + 0.6
}
