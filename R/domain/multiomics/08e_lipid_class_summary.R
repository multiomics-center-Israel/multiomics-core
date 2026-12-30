# R/domain/multiomics/08e_lipid_class_summary.R
#
# The lipid class of the lipidomics features in the MOFA2 and DIABLO results,
# for the bundle-mode report. The classes are the ones the lipidomics run
# stored in its bundle; no name is parsed here. Everything is a count or a mean
# of values the engines exported: no test, and nothing is refitted.

.LIPID_ASSAY         <- .BUNDLE_ASSAY[["lipidomics"]]
.LIPID_CLASS_UNKNOWN <- "Unknown / not annotated"
.LIPID_ID_UNMATCHED  <- "ID not matched"
.LIPID_OWN_NAME      <- "Own name only"
# What create_mofa_plots() draws in mofa_top_weights_<layer>.png.
.TOP_WEIGHTS_FIGURE  <- list(features = 20L, factors = 3L)
.LIPID_STATUS_CLASS  <- "Biological class"
.LIPID_STATUS_OPEN   <- "Not recorded whether the class is only the lipid's name"
.LIPID_CLASS_NONE    <- c(.LIPID_OWN_NAME, .LIPID_CLASS_UNKNOWN, .LIPID_ID_UNMATCHED)


#' The lipid class of every lipidomics feature, from the bundle's annotation
#'
#' A class can be only the lipid's own name. The lipidomics run records this
#' when it used the name for want of a class, but a class it took from the input
#' table (\code{class_source} "Family column, as supplied") can be the name just
#' as well. For every class that was not read from a shorthand name, the class
#' is therefore compared, whole and exactly, with the names recorded for the
#' same lipid. No lipid or class is known here by name.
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
    others <- lapply(setdiff(names(mae), .LIPID_ASSAY), function(a) rownames(mae[[a]]))
    # Only the lipid layer, so that a shared ID gets the lipid's name.
    name <- build_feature_name_map(suppressMessages(suppressWarnings(mae[, , .LIPID_ASSAY])))
    name <- unname(name[ids])
    # NA when no shorthand name is recorded and the display name differs.
    is_name <- cls == trimws(name) |
        cls == trimws(as.character(rd$shorthand_name %||% rep(NA_character_, length(ids))))
    own <- source == .class_source_levels[["own_name"]]
    from_input <- !source %in% .class_source_levels[c("shorthand", "own_name", "none")]
    own[from_input] <- is_name[from_input]
    # A recorded source other than the name itself settles the open cases.
    own[is.na(own) & !is.na(source)] <- FALSE
    own[cls == .LIPID_CLASS_UNKNOWN] <- FALSE
    data.frame(feature_id = ids, name = name, lipid_class = cls,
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

# Class of each exported ID. A class that is only the lipid's own name groups
# nothing, so it is not shown as a class; the name is in the name column.
.lipid_class_of <- function(ids, lipids, engine) {
    cls <- ifelse(lipids$own_name %in% TRUE, .LIPID_OWN_NAME, lipids$lipid_class)
    cls <- cls[match_lipid_ids(ids, lipids, engine)]
    ifelse(is.na(cls), .LIPID_ID_UNMATCHED, cls)
}

# "Biological class", or why the lipid has none.
.lipid_status_of <- function(ids, lipids, engine) {
    cls <- .lipid_class_of(ids, lipids, engine)
    own <- lipids$own_name[match_lipid_ids(ids, lipids, engine)]
    ifelse(cls %in% .LIPID_CLASS_NONE, cls,
           ifelse(is.na(own), .LIPID_STATUS_OPEN, .LIPID_STATUS_CLASS))
}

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
        c(length(cls), sum(!cls %in% .LIPID_CLASS_NONE),
          vapply(.LIPID_CLASS_NONE, function(none) sum(cls == none), integer(1)))
    })
    n <- do.call(rbind, rows)
    out <- data.frame(names(ids), n, 100 * n[, 2] / n[, 1], row.names = NULL, stringsAsFactors = FALSE)
    names(out) <- c("Features", "Lipid features", .LIPID_STATUS_CLASS, .LIPID_CLASS_NONE, "Biological class coverage (%)")
    if (anyNA(lipids$own_name)) {
        out[c(.LIPID_STATUS_CLASS, .LIPID_OWN_NAME, "Biological class coverage (%)")] <- .NOT_RECORDED
    }
    out
}

# Classes by number of features, then the groups without a biological class.
.lipid_class_order <- function(cls) {
    n <- table(cls)
    known <- setdiff(names(n), .LIPID_CLASS_NONE)
    c(known[order(-n[known], known, method = "radix")], intersect(.LIPID_CLASS_NONE, names(n)))
}

# One row per lipid and factor or component, for plot_lipid_class_values().
.lipid_points <- function(panel, ids, value, rank, lipids, engine) {
    data.frame(panel = panel, feature_id = ids, name = .lipid_name_of(ids, lipids, engine),
               lipid_class = .lipid_class_of(ids, lipids, engine),
               status = .lipid_status_of(ids, lipids, engine),
               value = value, rank = rank, stringsAsFactors = FALSE)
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
#'   \code{summary} (one row per factor and class), \code{coverage},
#'   \code{features} (one row per lipid, with its weight on every factor) and
#'   \code{points} (one row per lipid and factor, ranked by absolute weight
#'   among all lipids in the model; \code{in_figure} says whether the lipid is
#'   in the engine's top weights figure, NA for a factor the figure leaves out).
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
    drawn <- if (file.exists(file.path(dir, paste0("mofa_top_weights_", .LIPID_ASSAY, ".png")))) {
        utils::head(factors, .TOP_WEIGHTS_FIGURE$factors)
    }
    list(problem = NULL, summary = summary,
         coverage = lipid_class_coverage(
             c(list(`All lipids in the model` = w$feature_id),
               stats::setNames(lapply(factors, function(f) top$`Feature ID`[top$Factor == f]),
                               paste(factors, "top-ranked"))), lipids, "MOFA2"),
         features = data.frame(`Feature ID` = w$feature_id,
                               Name = .lipid_name_of(w$feature_id, lipids, "MOFA2"),
                               `Lipid class` = cls,
                               `Annotation status` = .lipid_status_of(w$feature_id, lipids, "MOFA2"),
                               values, check.names = FALSE, stringsAsFactors = FALSE),
         points = do.call(rbind, lapply(factors, function(f) {
             # The exported ranks go first: the engine's figure and its table of
             # top weights break ties in the same way, by the engine's row order.
             exported <- top[top$Factor == f, ]
             exported <- exported$Rank[match(w$feature_id, exported$`Feature ID`)]
             rank <- integer(nrow(w))
             rank[order(exported, -abs(values[, f]))] <- seq_len(nrow(w))
             data.frame(.lipid_points(f, w$feature_id, values[, f], rank, lipids, "MOFA2"),
                        in_figure = if (f %in% drawn) rank <= .TOP_WEIGHTS_FIGURE$features else NA)
         })))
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
#'   class), \code{coverage}, \code{features} (the exported lipids) and
#'   \code{points} (the same lipids, for the plot).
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
    features <- top[setdiff(names(top), "Omics layer")]
    at <- match("Lipid class", names(features))
    list(problem = NULL, summary = summary,
         coverage = lipid_class_coverage(stats::setNames(ids, paste(comps, "top-ranked")),
                                         lipids, "DIABLO"),
         features = data.frame(features[seq_len(at)],
                               `Annotation status` = .lipid_status_of(top$`Feature ID`, lipids, "DIABLO"),
                               features[-seq_len(at)], check.names = FALSE, stringsAsFactors = FALSE),
         points = .lipid_points(top$Component, top$`Feature ID`, top$Loading, top$Rank,
                                lipids, "DIABLO"))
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
    if (engine == "MOFA2" && is.null(tables$lipid_classes$problem)) {
        tables$lipid_classes$titles <- lipid_factor_titles(
            tables$variance, unique(tables$lipid_classes$points$panel))
    }
    tables
}


#' Panel titles with the lipidomics variance that each factor explains
#'
#' @param variance The \code{variance} table of \code{mofa_result_tables()}.
#' @param factors Factor names.
#' @return Character vector of titles, named by factor.
#' @examples
#' lipid_factor_titles(data.frame(Factor = "Factor1", Lipidomics = 12.34), "Factor1")
lipid_factor_titles <- function(variance, factors) {
    r2 <- variance[[.LAYER_LABEL[["lipidomics"]]]][match(factors, variance$Factor)]
    if (is.null(r2)) r2 <- rep(NA_real_, length(factors))
    text <- ifelse(is.na(r2), "lipidomics variance explained: not recorded",
                   sprintf("%.1f%% of lipidomics variance explained", r2))
    stats::setNames(paste0(factors, ": ", text), factors)
}

# Vertical positions that keep points of one class apart: points in the same
# narrow bin of x are stacked around the class's line. Nothing is random.
.swarm_offset <- function(x, bin_width) {
    k <- stats::ave(x, floor(x / bin_width), FUN = function(v) rank(v, ties.method = "first")) - 1
    side <- ceiling(k / 2) * ifelse(k %% 2 == 1, 1, -1)
    side * min(0.15, 0.4 / max(abs(side), 1))
}


#' Signed weights or loadings of single lipids, by class
#'
#' One panel per factor or component and one point per lipid. All panels have
#' the same horizontal scale, centred on zero, so a factor with small weights
#' looks small. Color is the sign, a diamond is a lipid without a confirmed
#' class, and a black outline is a lipid of the engine's top weights figure.
#'
#' @param points The \code{points} of \code{mofa_lipid_classes()} or
#'   \code{diablo_lipid_classes()}; without a column \code{in_figure}, nothing
#'   is outlined and the tooltip does not mention the figure.
#' @param what \code{"Weight"} or \code{"Loading"}.
#' @param titles Panel titles, named by panel; the panel's name by default.
#' @return A plotly widget.
#' @examples
#' plot_lipid_class_values(data.frame(
#'     panel = "comp1", feature_id = c("F1", "F2"), name = c("PC 34:1", "TG 52:2"),
#'     lipid_class = c("PC", "TG"), status = "Biological class", value = c(0.2, -0.1),
#'     rank = 1:2), "Loading")
plot_lipid_class_values <- function(points, what, titles = NULL) {
    panels <- unique(points$panel)
    titles <- titles %||% stats::setNames(panels, panels)
    limit <- max(abs(points$value), 1e-12) * 1.08
    # Colors of the engines' own weight plots.
    signs <- c(Positive = "firebrick", Zero = "grey50", Negative = "steelblue")
    points$sign <- names(signs)[2 - sign(points$value)]
    points$known <- points$status == .LIPID_STATUS_CLASS
    esc <- htmltools::htmlEscape
    points$hover <- sprintf(
        "<b>%s</b><br>Feature ID: %s<br>Lipid class: %s<br>Annotation status: %s<br>%s<br>%s: %s<br>Rank by absolute %s: %s",
        esc(points$name), esc(points$feature_id), esc(points$lipid_class), esc(points$status),
        esc(points$panel), what, formatC(points$value, digits = 4, width = 1, format = "g"),
        tolower(what), ifelse(is.na(points$rank), "not recorded", points$rank))
    points$top <- FALSE
    if ("in_figure" %in% names(points)) {
        points$top <- points$in_figure %in% TRUE
        points$hover <- paste0(points$hover, "<br>In the Top Weights figure (top ",
                               .TOP_WEIGHTS_FIGURE$features, "): ",
                               ifelse(is.na(points$in_figure), "the figure does not show this factor",
                                      ifelse(points$top, "yes", "no")))
    }
    marker <- function(color, known, top) {
        list(color = color, size = if (top) 11 else if (known) 8 else 10,
             symbol = if (known) "circle" else if (top) "diamond" else "diamond-open",
             line = list(width = if (top || !known) 2 else 0.5,
                         color = if (top) "black" else if (known) "white" else color))
    }
    # Outlined points last, so that no other point covers them.
    keys <- expand.grid(sign = names(signs), known = c(TRUE, FALSE), top = c(FALSE, TRUE),
                        stringsAsFactors = FALSE)

    n_col <- min(2, length(panels))
    n_row <- ceiling(length(panels) / n_col)
    n_class <- max(tapply(points$lipid_class, points$panel, function(x) length(unique(x))))
    height <- n_row * (110 + 26 * n_class) + 60
    plots <- list()
    for (panel in panels) {
        d <- points[points$panel == panel, , drop = FALSE]
        d <- d[order(d$feature_id, method = "radix"), , drop = FALSE]
        classes <- .lipid_class_order(d$lipid_class)
        line <- rev(seq_along(classes))
        d$y <- line[match(d$lipid_class, classes)]
        for (i in split(seq_len(nrow(d)), d$lipid_class)) {
            d$y[i] <- d$y[i] + .swarm_offset(d$value[i], limit / 30)
        }
        p <- plotly::plot_ly(height = height)
        for (k in seq_len(nrow(keys))) {
            key <- keys[k, ]
            g <- d[d$sign == key$sign & d$known == key$known & d$top == key$top, , drop = FALSE]
            if (nrow(g) == 0) next
            p <- plotly::add_markers(
                p, x = g$value, y = g$y, text = g$hover, customdata = as.list(g$feature_id),
                hoverinfo = "text", showlegend = FALSE, opacity = if (key$top) 0.95 else 0.75,
                marker = marker(plotly::toRGB(signs[[key$sign]]), key$known, key$top))
        }
        plots[[panel]] <- plotly::layout(
            p, xaxis = list(title = paste("Signed", tolower(what)), range = c(-limit, limit),
                            zeroline = TRUE, zerolinecolor = "black", zerolinewidth = 1.5),
            yaxis = list(title = "", tickvals = rev(line), range = c(0.4, length(classes) + 0.6),
                         ticktext = rev(sprintf("%s (%d)", sub(" / ", " /<br>", esc(classes)),
                                                as.integer(table(factor(d$lipid_class, classes))))),
                         zeroline = FALSE),
            annotations = list(text = sub(": ", "<br>", esc(titles[[panel]])), align = "left", showarrow = FALSE,
                               x = 0, y = 1, xref = "paper", yref = "paper",
                               xanchor = "left", yanchor = "bottom", font = list(size = 12)))
    }
    p <- plotly::subplot(plots, nrows = n_row, titleX = TRUE, titleY = FALSE,
                         margin = c(0.08, 0.08, 40 / height, 60 / height))
    # The legend explains each visual feature once, with entries that hold no data.
    entries <- c(
        lapply(intersect(names(signs), points$sign), function(x) {
            list(name = x, marker = marker(plotly::toRGB(signs[[x]]), TRUE, FALSE))
        }),
        if (any(!points$known)) list(list(name = "No confirmed class", marker = marker("grey", FALSE, FALSE))),
        if (any(points$top)) list(list(name = "In the Top Weights figure", marker = marker("lightgrey", TRUE, TRUE))))
    p$x$data <- c(p$x$data, lapply(entries, function(e) {
        c(e, list(type = "scatter", mode = "markers", x = list(NULL), y = list(NULL),
                  xaxis = "x", yaxis = "y", showlegend = TRUE))
    }))
    p <- plotly::layout(p, legend = list(itemclick = FALSE, itemdoubleclick = FALSE, orientation = "h",
                                         x = 0, y = 1 + 45 / (height - 130), yanchor = "bottom"),
                        margin = list(t = 90, b = 40), hoverlabel = list(align = "left"))
    plotly::config(p, displaylogo = FALSE)
}
