# Lipid classes of the MOFA2 and DIABLO results (08e_lipid_class_summary.R).
# The rendered sections are in test-multiomics-bundle-report-render.R.
# All data are synthetic.

skip_if_not_installed("MultiAssayExperiment")
skip_if_not_installed("withr")

put <- function(x, dir, file) utils::write.csv(x, file.path(dir, file), row.names = FALSE)

# Six lipids: two share a name, one has no class, F1 is also in another layer.
lipids6 <- function() data.frame(
    feature_id = paste0("F", 1:6), name = c("PC a", "PC a", "PC b", "TG a", "x", "Co(Q8)"),
    lipid_class = c("PC", "PC", "PC", "TG", "Unknown / not annotated", "Co(Q8)"),
    own_name = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE),
    shared = c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE), stringsAsFactors = FALSE)

# MOFA2's lipid files, the weights in a shuffled row order; three top features.
mofa_dir <- function(ids = c("F1_lipidomics", paste0("F", 2:6)), env = parent.frame()) {
    d <- withr::local_tempdir(.local_envir = env)
    w <- data.frame(feature_id = ids, original_name = "n",
                    Factor1 = c(0.123456789012345, -3, 0.5, -2, 0, 1),
                    Factor2 = c(1, 1, -1, 4, 0.1, 0))
    put(w[c(4, 6, 1, 3, 5, 2), ], d, "mofa_weights_lipidomics.csv")
    put(data.frame(sample_id = "S1", Factor1 = 1, Factor2 = 2), d, "mofa_factors.csv")
    top <- do.call(rbind, lapply(c("Factor1", "Factor2"), function(f) {
        o <- utils::head(order(-abs(w[[f]])), 3)
        data.frame(feature_id = w$feature_id[o], weight = w[[f]][o], factor = f,
                   view = "lipidomics", original_name = "same name")
    }))
    put(top, d, "mofa_top_features.csv")
    d
}
mofa_classes <- function(d, lipids = lipids6(), n = 6) {
    mofa_lipid_classes(d, lipids, mofa_result_tables(d, character(0), "lipidomics")$weights, n)
}

test_that("classes come from the bundle's annotation, by feature ID", {
    x <- report_inputs(4)
    l <- lipid_feature_classes(x$mae)
    rd <- x$loaded$bundles$lipidomics$pre$row_data
    want <- rd$lipid_class[match(l$feature_id, rd$feature_id)]
    expect_identical(l$lipid_class[!is.na(want)], want[!is.na(want)])
    expect_identical(l$lipid_class[is.na(want)], "Unknown / not annotated")
    expect_identical(l$name, rd$Name[match(l$feature_id, rd$feature_id)])
    # This bundle records no class source; a lipid without a class needs none.
    expect_identical(l$own_name, ifelse(is.na(want), FALSE, NA))
    expect_false(any(l$shared))
    expect_null(lipid_feature_classes(report_inputs(3)$mae))
})

test_that("empty and 'Unknown' classes are one group; a shared ID keeps the lipid's name", {
    se <- function(ids, ...) SummarizedExperiment::SummarizedExperiment(
        list(expr = matrix(1, length(ids), 2, dimnames = list(ids, c("S1", "S2")))),
        rowData = data.frame(..., row.names = ids))
    mae <- MultiAssayExperiment::MultiAssayExperiment(list(
        metabolomics = se(c("F1", "M2"), Name = c("glucose", "urea")),
        lipidomics = se(paste0("F", 1:5), Name = paste("lipid", 1:5),
                        lipid_class = c("PC", "", " ", "Unknown", "Co(Q8)"),
                        class_source = c("shorthand name", NA, NA, NA, .class_source_levels[["own_name"]]))))
    l <- lipid_feature_classes(mae)
    expect_identical(l$lipid_class, c("PC", rep("Unknown / not annotated", 3), "Co(Q8)"))
    expect_identical(l$name, paste("lipid", 1:5))
    expect_identical(l$shared, c(TRUE, FALSE, FALSE, FALSE, FALSE))
    expect_identical(l$own_name, c(FALSE, FALSE, FALSE, FALSE, TRUE))
})

test_that("a class that is only the lipid's own name is found also when the source does not say so", {
    own <- function(...) {
        rd <- data.frame(..., row.names = c("F1", "F2", "F3"))
        lipid_feature_classes(MultiAssayExperiment::MultiAssayExperiment(list(
            lipidomics = SummarizedExperiment::SummarizedExperiment(
                list(expr = matrix(1, 3, 2, dimnames = list(rownames(rd), c("S1", "S2")))),
                rowData = rd))))$own_name
    }
    cls <- c("PC", "Cholesterol", "Unknown")
    name <- c("PC(34:1)", "Cholesterol", NA)
    # The input table's class can be the name itself; an older bundle has no source.
    parser <- .class_source_levels[["input_parser"]]
    expect_identical(own(lipid_class = cls, shorthand_name = name, class_source = parser), c(FALSE, TRUE, FALSE))
    expect_identical(own(lipid_class = cls, shorthand_name = name), c(FALSE, TRUE, FALSE))
    # Without source and name nothing is claimed.
    expect_identical(own(lipid_class = cls), c(NA, NA, FALSE))
})

test_that("a class the input table supplied is not covered when it is the lipid's own name", {
    # As resolve_lipid_annotation() records a Family column that repeats the
    # name: no shorthand name, and "Family column, as supplied" as the source.
    rd <- data.frame(feature_id = paste0("F", 1:5),
                     Name = c("PC(34:1)", "Co(Q8)", "Co(Q9)", "Cholesterol", "Zx"),
                     Name_Shorthand = c("PC 34:1", NA, NA, "Cholesterol", NA),
                     Family = c("PC", "Co(Q8)", "CoQ", "Cholesterol", NA))
    ann <- resolve_lipid_annotation(rd)
    expect_identical(ann$class_source[2:4], rep("Family column, as supplied", 3))
    rd <- data.frame(rd, ann[c("shorthand_name", "lipid_class", "class_source")], row.names = rd$feature_id)
    l <- lipid_feature_classes(MultiAssayExperiment::MultiAssayExperiment(list(
        lipidomics = SummarizedExperiment::SummarizedExperiment(
            list(expr = matrix(1, 5, 2, dimnames = list(rd$feature_id, c("S1", "S2")))), rowData = rd))))
    # F3 has a supplied class that is not its name, so it stays a class.
    expect_identical(l$own_name, c(FALSE, TRUE, FALSE, TRUE, FALSE))
    expect_identical(l$name, rd$Name)
    cv <- lipid_class_coverage(list(a = l$feature_id), l, "DIABLO")
    expect_identical(c(cv$`Biological class`, cv$`Own name only`, cv$`Unknown / not annotated`), c(2L, 2L, 1L))
    expect_equal(cv$`Biological class coverage (%)`, 40)
    # The same answer in the table of top features, the lipid table and the plot.
    tab <- add_lipid_class(data.frame(`Omics layer` = "Lipidomics", Component = "comp1", Rank = 1:5,
                                      `Feature ID` = l$feature_id, Name = "x", Loading = c(5, -4, 3, -2, 1),
                                      check.names = FALSE), l, "DIABLO")
    want <- c("PC", "Own name only", "CoQ", "Own name only", "Unknown / not annotated")
    x <- diablo_lipid_classes(tab, l, 5)
    expect_identical(tab$`Lipid class`, want)
    expect_identical(x$features$`Lipid class`, want)
    expect_identical(x$points$lipid_class, want)
    expect_identical(x$features$`Annotation status`, x$points$status)
    expect_identical(x$points$status == "Biological class", c(TRUE, FALSE, TRUE, FALSE, FALSE))
    expect_identical(x$features$Name, rd$Name)
})

test_that("only MOFA2's suffix on a shared ID is undone, and nothing is guessed", {
    # What the conversion gives differs between systems ("cafe", "caf'e").
    ascii <- iconv("caf\u00e9", "UTF-8", "ASCII//TRANSLIT", sub = "")
    l <- data.frame(feature_id = c("F1", "F2", "F3", "F3_lipidomics", "caf\u00e9", ascii),
                    shared = c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE))
    m <- function(ids, engine = "MOFA2") match_lipid_ids(ids, l, engine)
    expect_identical(m(c("F2", "F1_lipidomics", "F1")), c(2L, 1L, 1L))
    # Not shared, so not a name MOFA2 gives; another layer's; not a lipid.
    expect_true(all(is.na(m(c("F2_lipidomics", "F1_metabolomics", "zz", NA)))))
    # Two lipids could carry this ID, by the suffix or by the ASCII conversion.
    expect_true(all(is.na(m(c("F3_lipidomics", ascii)))))
    # DIABLO renames nothing.
    expect_identical(m(c("F1_lipidomics", "F3_lipidomics", ascii, "F1"), "DIABLO"), c(NA, 4L, 6L, 1L))
})

test_that("MOFA2 really renames shared IDs this way", {
    skip_if_not_installed("MOFA2")
    m <- function(ids) matrix(stats::rnorm(30), 3, dimnames = list(ids, paste0("S", 1:10)))
    obj <- withr::with_seed(1, suppressWarnings(suppressMessages(MOFA2::create_mofa(
        list(metabolomics = m(c("F1", "M2", "M3")), lipidomics = m(c("F1", "F2", "F3")))))))
    ids <- MOFA2::features_names(obj)$lipidomics
    expect_identical(match_lipid_ids(ids, lipids6(), "MOFA2"), 1:3)
})

test_that("MOFA2 means and counts use every weight, whatever the row order", {
    r <- mofa_classes(mofa_dir())
    expect_null(r$problem)
    s <- r$summary[r$summary$Factor == "Factor1", ]
    # Calculated by hand; PC has three lipids, the others one each.
    expect_identical(s$`Lipid class`, c("PC", "TG", "Own name only", "Unknown / not annotated"))
    expect_identical(s$`Model features`, c(3L, 1L, 1L, 1L))
    expect_equal(s$`Mean absolute weight`, c((0.123456789012345 + 3 + 0.5) / 3, 2, 1, 0), tolerance = 1e-15)
    # Top three by |weight|: F2 (PC), F4 (TG), F6 (Co(Q8)). A mean of the top
    # features alone would give 3 for PC.
    expect_identical(s$`Top-ranked features`, c(1L, 1L, 1L, 0L))
    # Every lipid keeps its own row, ID, name, class and full weight.
    f <- r$features
    expect_setequal(f$`Feature ID`, c("F1_lipidomics", paste0("F", 2:6)))
    f1 <- f[f$`Feature ID` == "F1_lipidomics", ]
    expect_identical(c(f1$Name, f1$`Lipid class`), c("PC a", "PC"))
    expect_identical(f1$Factor1, 0.123456789012345)
    expect_identical(sum(f$Name == "PC a"), 2L)
    expect_identical(f$`Lipid class`[f$`Feature ID` == "F4"], "TG")
    own <- f[f$`Feature ID` == "F6", ]
    expect_identical(c(own$Name, own$`Annotation status`), c("Co(Q8)", "Own name only"))
})

test_that("coverage counts unknown, unmatched and own-name classes apart", {
    cv <- mofa_classes(mofa_dir(c("F1_lipidomics", "F2", "nowhere", "F4", "F5", "F6")))$coverage
    expect_identical(cv$Features, c("All lipids in the model", "Factor1 top-ranked", "Factor2 top-ranked"))
    a <- cv[1, ]
    expect_identical(c(a$`Lipid features`, a$`Biological class`, a$`Own name only`,
                       a$`Unknown / not annotated`, a$`ID not matched`), c(6L, 3L, 1L, 1L, 1L))
    # F1, F2 and F4 of six: the lipid that is its own class is not covered.
    expect_equal(a$`Biological class coverage (%)`, 100 * 3 / 6)
    # The source is not recorded for a lipid with a class: no split is claimed.
    l <- lipids6()
    l$own_name <- NA
    cv <- lipid_class_coverage(list(a = c("F1", "F5")), l, "DIABLO")
    expect_identical(unlist(cv[c("Biological class", "Own name only", "Biological class coverage (%)")],
                            use.names = FALSE), rep("Not recorded", 3))
    expect_identical(cv$`Unknown / not annotated`, 1L)
})

test_that("the top-weight table and the lipid tables give a lipid the same, bundle name", {
    ids <- c("F1_lipidomics", "F2", "nowhere", "F4", "F5", "F6")
    d <- mofa_dir(ids)   # the engine wrote "same name" for every feature
    top <- utils::read.csv(file.path(d, "mofa_top_features.csv"))
    put(rbind(top, data.frame(feature_id = "F1_metabolomics", weight = 9, factor = "Factor1",
                              view = "metabolomics", original_name = "glucose")), d, "mofa_top_features.csv")
    sums <- tools::md5sum(list.files(d, full.names = TRUE))
    raw <- mofa_result_tables(d, character(0), c("metabolomics", "lipidomics"))$weights
    tab <- add_lipid_class(raw, lipids6(), "MOFA2")
    want <- c(F1_lipidomics = "PC a", F2 = "PC a", nowhere = "nowhere", F4 = "TG a", F5 = "x",
              F6 = "Co(Q8)", F1_metabolomics = "glucose")
    expect_identical(tab$Name, unname(want[tab$`Feature ID`]))
    keep <- setdiff(names(raw), "Name")
    expect_identical(tab[keep], raw[keep])
    f <- mofa_lipid_classes(d, lipids6(), tab, 6)$features
    expect_identical(f$Name, unname(want[f$`Feature ID`]))
    expect_identical(tools::md5sum(list.files(d, full.names = TRUE)), sums)
})

test_that("a missing, incomplete, damaged or older weight file gives a reason, not a summary", {
    d <- mofa_dir()
    path <- file.path(d, "mofa_weights_lipidomics.csv")
    w <- utils::read.csv(path)
    expect_match(mofa_classes(d, n = 7)$problem, "does not hold the lipids")
    put(rbind(w[-1, ], w[2, ]), d, basename(path))
    expect_match(mofa_classes(d)$problem, "does not hold the lipids")
    put(transform(w, Factor1 = rev(Factor1)), d, basename(path))
    expect_match(mofa_classes(d)$problem, "do not agree")
    put(transform(w, Factor2 = "x"), d, basename(path))
    expect_match(mofa_classes(d)$problem, "not numbers")
    put(w[c("feature_id", "Factor1")], d, basename(path))
    expect_match(mofa_classes(d)$problem, "every factor")
    file.remove(path)
    expect_match(mofa_classes(d)$problem, "missing or cannot be read")
    put(w, d, basename(path))
    file.remove(file.path(d, "mofa_top_features.csv"))
    expect_match(mofa_classes(d)$problem, "top lipid weights are missing")
})

test_that("DIABLO classes count the exported features only, per component", {
    d <- withr::local_tempdir()
    put(data.frame(feature = c("F4", "F1", "F2", "F9", "F3"), loading = c(-.9, .5, .1, .8, .2),
                   component = c("comp1", "comp1", "comp1", "comp2", "comp2"),
                   original_name = c("TG a", "glucose", "PC a", NA, "PC b")), d,
        "diablo_top_features_lipidomics.csv")
    put(data.frame(feature = "F1", loading = 1, component = "comp1", original_name = "glucose"), d,
        "diablo_top_features_metabolomics.csv")
    raw <- diablo_result_tables(d, character(0), c("metabolomics", "lipidomics"))$loadings
    tab <- add_lipid_class(raw, lipids6(), "DIABLO")
    # Only the lipids' names change: F1 is a metabolite and a lipid.
    keep <- setdiff(names(raw), "Name")
    expect_identical(tab[keep], raw[keep])
    expect_identical(raw$Name[c(1, 3)], c("glucose", "glucose"))
    expect_identical(tab$Name, c("glucose", "TG a", "PC a", "PC a", "F9", "PC b"))
    expect_identical(tab$`Lipid class`, c("Not applicable", "TG", "PC", "PC", "ID not matched", "PC"))
    r <- diablo_lipid_classes(tab, lipids6(), 6)
    expect_identical(names(r$summary), c("Component", "Lipid class", "Top-ranked features"))
    expect_identical(r$summary$`Lipid class`, c("PC", "TG", "PC", "ID not matched"))
    expect_identical(r$summary$`Top-ranked features`, c(2L, 1L, 1L, 1L))
    expect_identical(r$coverage$`Lipid features`, c(3L, 2L))
    # A lipid ID that a metabolite shares gets the lipid's name.
    expect_identical(r$features$Name, c("TG a", "PC a", "PC a", "F9", "PC b"))
    expect_identical(r$features$Loading, c(-.9, .5, .1, .8, .2))
    expect_match(diablo_lipid_classes(tab, lipids6(), 2)$problem, "do not fit")
    expect_match(diablo_lipid_classes(raw[1, ], lipids6(), 6)$problem, "missing")
})

test_that("only completed engines that used lipidomics get classes, and nothing else changes", {
    need_engines()
    x <- report_inputs(4)
    run <- run_engines(x)
    integ <- file.path(run, "integration")
    files <- list.files(integ, recursive = TRUE, full.names = TRUE)
    sums <- tools::md5sum(files)
    records <- read_engine_records(integ)
    samples <- bundle_sample_facts(x$linked, x$mae, x$cfg)
    lipids <- lipid_feature_classes(x$mae)
    before <- engine_result_tables(records, integ, samples)
    after <- engine_result_tables(records, integ, samples, lipids)
    for (e in c("MOFA2", "DIABLO")) {
        expect_null(after[[e]]$lipid_classes$problem)
        after[[e]]$lipid_classes <- after[[e]]$lipid_names_differ <- NULL
        tab <- c(MOFA2 = "weights", DIABLO = "loadings")[[e]]
        expect_true("Lipid class" %in% names(after[[e]][[tab]]))
        after[[e]][[tab]]$`Lipid class` <- NULL
        # Lipids have the bundle's name; the other layers' names stay.
        is_lipid <- after[[e]][[tab]]$`Omics layer` == "Lipidomics"
        expect_identical(after[[e]][[tab]]$Name[is_lipid],
                         lipids$name[match(after[[e]][[tab]]$`Feature ID`[is_lipid], lipids$feature_id)])
        after[[e]][[tab]]$Name[is_lipid] <- before[[e]][[tab]]$Name[is_lipid]
    }
    expect_identical(after, before)
    expect_identical(tools::md5sum(files), sums)

    records$status[records$engine == "DIABLO"] <- "failed"
    r <- engine_result_tables(records, integ, samples, lipids)
    expect_named(r, c("MOFA2", "SNF"))
    # Lipidomics was in the run, but this engine dropped it.
    records$views <- gsub("lipidomics:\\d+ selected", "lipidomics:0 selected", records$views)
    r <- engine_result_tables(records, integ, samples, lipids)
    expect_null(r$MOFA2$lipid_classes)
    expect_false("Lipid class" %in% names(r$MOFA2$weights))
})

# The points of a built plotly widget, one row each.
drawn <- function(p) {
    traces <- Filter(function(t) !is.null(t$customdata), plotly::plotly_build(p)$x$data)
    do.call(rbind, lapply(traces, function(t) data.frame(
        id = unlist(t$customdata), x = as.numeric(t$x), y = as.numeric(t$y), text = as.character(t$text),
        color = as.character(t$marker$color)[1], symbol = t$marker$symbol[1], axis = t$xaxis,
        outline = t$marker$line$color[1])))
}
legend_of <- function(p) unlist(lapply(plotly::plotly_build(p)$x$data, function(t) if (isTRUE(t$showlegend)) t$name))

test_that("the MOFA2 plot has every lipid once per factor, with its exact signed weight", {
    d <- mofa_dir()
    r <- mofa_classes(d)
    w <- utils::read.csv(file.path(d, "mofa_weights_lipidomics.csv"))
    p <- plot_lipid_class_values(r$points, "Weight", lipid_factor_titles(
        data.frame(Factor = c("Factor2", "Factor1"), Lipidomics = c(3, 41.26)), c("Factor1", "Factor2")))
    pts <- drawn(p)
    expect_identical(nrow(pts), 12L)
    for (f in 1:2) {
        one <- pts[pts$axis == c("x", "x2")[f], ]
        expect_setequal(one$id, w$feature_id)
        expect_identical(one$x, w[[paste0("Factor", f)]][match(one$id, w$feature_id)])
    }
    # Red is positive, blue negative, zero neither; a diamond has no class.
    expect_length(unique(pts$color[pts$x > 0]), 1)
    expect_length(unique(pts$color[pts$x < 0]), 1)
    expect_length(unique(pts$color), 3)
    expect_setequal(pts$id[pts$symbol == "diamond-open"], c("F5", "F6"))
    # The tooltip belongs to its point: F1 and F2 share a name, not an ID.
    at <- pts[pts$id == "F2" & pts$x == -3, ]
    for (t in c("<b>PC a</b>", "Feature ID: F2<", "Lipid class: PC<", "status: Biological class<",
                "Factor1", "Weight: -3<", "weight: 1<")) expect_match(at$text, t)
    expect_true(all(mapply(function(id, text) grepl(paste0("Feature ID: ", id, "<"), text, fixed = TRUE),
                           pts$id, pts$text)))
    # Each value is written by itself: a tiny one does not change the others.
    expect_match(pts$text[pts$id == "F1_lipidomics"][1], "Weight: 0.1235<", fixed = TRUE)
    tiny <- transform(r$points, value = replace(value, 1, 1e-9))
    expect_true(any(grepl("Weight: 0.1235<", drawn(plot_lipid_class_values(tiny, "Weight"))$text, fixed = TRUE)))
    expect_match(pts$text[pts$id == "F6"][1], "Lipid class: Own name only<br>Annotation status: Own name only")

    lay <- plotly::plotly_build(p)$x$layout
    # One scale for both factors, centred on zero, that holds every weight.
    expect_identical(lay$xaxis$range, lay$xaxis2$range)
    expect_equal(sum(unlist(lay$xaxis$range)), 0)
    expect_gt(max(unlist(lay$xaxis$range)), 4)
    expect_identical(rev(lay$yaxis$ticktext), c("PC (3)", "TG (1)", "Own name only (1)", "Unknown /<br>not annotated (1)"))
    expect_identical(vapply(lay$annotations, `[[`, "", "text"),
                     c("Factor1<br>41.3% of lipidomics variance explained",
                       "Factor2<br>3.0% of lipidomics variance explained"))
    # Every point is on its class's line, and the layout is always the same.
    expect_true(all(abs(pts$y - round(pts$y)) <= 0.4))
    expect_identical(drawn(plot_lipid_class_values(r$points, "Weight")), pts)
})

test_that("the outlined lipids are those of the engine's own top weights figure", {
    skip_if_not_installed("patchwork")
    # Four factors, 30 lipids; Factor1 has ties across the 20th place, and
    # Factor2 only ties. The engine draws, ranks and writes them itself.
    ids <- sprintf("L%02d", c(17:30, 1:16))
    w <- cbind(Factor1 = c(rep(c(-1, 1), 9), rep(c(0.5, -0.5), 3), rep(0.1, 6)),
               Factor2 = rep(c(-2, 2), 15), Factor3 = seq(-3.1, 2.7, by = 0.2), Factor4 = 30:1)
    w <- list(lipidomics = `rownames<-`(w, ids))
    d <- withr::local_tempdir()
    res <- list(weights = w, factors = data.frame(sample_id = "S1", t(c(Factor1 = 1, Factor2 = 1, Factor3 = 1, Factor4 = 1))),
                top_features = extract_top_mofa_features(w))
    figs <- suppressWarnings(suppressMessages(create_mofa_plots(NULL, res, data.frame(), list(), d)))
    # Its plots of one view; the IDs are short, so the figure shows them whole.
    panels <- figs$top_weights_lipidomics
    in_fig <- lapply(1:3, function(k) as.character(panels[[k]]$data$feature))
    expect_identical(lengths(in_fig), rep(20L, 3))
    expect_length(panels$patches$plots, 2)   # and the last one: three factors
    suppressMessages(write_mofa_results(res, d))
    l <- data.frame(feature_id = ids, name = ids, lipid_class = "PC", own_name = FALSE, shared = FALSE)
    get <- function() mofa_lipid_classes(d, l, mofa_result_tables(d, character(0), "lipidomics")$weights, 30)
    pts <- get()$points
    for (k in 1:3) {
        one <- pts[pts$panel == paste0("Factor", k), ]
        expect_setequal(one$feature_id[one$in_figure], in_fig[[k]])
        # The figure's own order is the rank.
        expect_identical(one$feature_id[order(one$rank)][1:20], in_fig[[k]])
        expect_setequal(one$rank, 1:30)
    }
    expect_true(all(is.na(pts$in_figure[pts$panel == "Factor4"])))

    p <- plot_lipid_class_values(pts, "Weight")
    shown <- drawn(p)
    expect_identical(nrow(shown), 120L)
    for (k in 1:4) {
        one <- shown[shown$axis == c("x", "x2", "x3", "x4")[k], ]
        expect_setequal(one$id[one$outline == "black"], if (k < 4) in_fig[[k]] else character(0))
    }
    expect_identical(grepl("figure (top 20): yes", shown$text, fixed = TRUE), shown$outline == "black")
    expect_true(all(grepl("does not show this factor", shown$text[shown$axis == "x4"])))
    # The outline leaves the color of the sign as it is.
    expect_length(unique(shown$color[shown$x > 0]), 1)
    expect_length(unique(shown$color), 2)
    expect_identical(legend_of(p), c("Positive", "Negative", "In the Top Weights figure"))

    # Without the figure nothing is said to be in it.
    file.remove(file.path(d, "mofa_top_weights_lipidomics.png"))
    pts <- get()$points
    expect_true(all(is.na(pts$in_figure)))
    expect_false("In the Top Weights figure" %in% legend_of(plot_lipid_class_values(pts, "Weight")))
})

test_that("the DIABLO plot counts the exported lipids of each component", {
    l <- lipids6()
    tab <- add_lipid_class(data.frame(
        `Omics layer` = "Lipidomics", Component = c("comp1", "comp1", "comp1", "comp2"), Rank = c(1:3, 1L),
        `Feature ID` = c("F1", "F2", "F6", "F4"), Name = "x", Loading = c(-.9, .5, .1, .2),
        check.names = FALSE), l, "DIABLO")
    r <- diablo_lipid_classes(tab, l, 6)
    p <- plot_lipid_class_values(r$points, "Loading")
    pts <- drawn(p)
    expect_identical(pts$x[match(c("F1", "F2", "F6", "F4"), pts$id)], c(-.9, .5, .1, .2))
    expect_match(pts$text[pts$id == "F2"], "comp1<br>Loading: 0.5<br>Rank by absolute loading: 2$")
    lay <- plotly::plotly_build(p)$x$layout
    expect_identical(rev(lay$yaxis$ticktext), c("PC (2)", "Own name only (1)"))
    expect_identical(as.character(lay$yaxis2$ticktext), "TG (1)")
    # The top weights figure is MOFA2's.
    expect_false(any(grepl("Top Weights", c(pts$text, legend_of(p)))))
})

test_that("points are kept apart, names are escaped, and missing facts are said", {
    y <- .swarm_offset(rep(0.1, 41), 0.01)
    expect_length(unique(y), 41)
    expect_equal(range(y), c(-0.4, 0.4))
    expect_identical(.swarm_offset(c(0, 1, 2), 0.1), c(0, 0, 0))
    pt <- data.frame(panel = "comp1", feature_id = "F1", name = "<i>x</i>", lipid_class = "PC",
                     status = "Biological class", value = 0, rank = NA)
    text <- drawn(plot_lipid_class_values(pt, "Loading"))$text
    expect_match(text, "&lt;i&gt;x", fixed = TRUE)
    expect_match(text, "not recorded")
    expect_match(lipid_factor_titles(NULL, "Factor1"), "not recorded")
    # An older bundle does not say what the class is, so the plot does not either.
    l <- lipids6()
    l$own_name <- NA
    expect_identical(unique(.lipid_status_of("F1", l, "DIABLO")), .LIPID_STATUS_OPEN)
})
