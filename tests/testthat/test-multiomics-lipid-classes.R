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
    # A supplied class stays a class; without source and name nothing is claimed.
    supplied <- sprintf(.class_source_levels[["supplied"]], "Family")
    expect_identical(own(lipid_class = cls, shorthand_name = name, class_source = supplied), rep(FALSE, 3))
    expect_identical(own(lipid_class = cls), c(NA, NA, FALSE))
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
    expect_identical(s$`Lipid class`, c("PC", "TG", "Co(Q8) (own name)", "Unknown / not annotated"))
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

test_that("the plot shows the summary's values and says how many classes it leaves out", {
    s <- mofa_classes(mofa_dir())$summary
    p <- plot_lipid_classes(s, "Mean absolute weight")
    expect_identical(attr(p, "n_hidden"), 0L)
    expect_equal(p$data$value, s$`Mean absolute weight`)
    # Drawn from the bottom up; the class with the most lipids is on top.
    expect_identical(utils::tail(levels(p$data$class), 1), "PC")
    expect_silent(ggplot2::ggplot_build(p))
    # Blue only for a biological class.
    expect_identical(as.character(unique(p$data$class[p$data$known])), c("PC", "TG"))
    # The lipids without a class are drawn also when other classes are left out.
    p <- plot_lipid_classes(s, "Mean absolute weight", max_classes = 2)
    expect_identical(attr(p, "n_hidden"), 1L)
    expect_identical(rev(levels(p$data$class)), c("PC", "TG", "Unknown / not annotated"))
    expect_gt(.lipid_plot_height(s), 0)
    expect_gt(.lipid_plot_height(NULL), 0)
})
