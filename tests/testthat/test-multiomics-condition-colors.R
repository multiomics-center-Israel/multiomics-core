# One colour per condition in the MOFA2, DIABLO and SNF plots
# (multiomics_condition_colors(), R/domain/multiomics/04c_engine_inputs.R),
# whatever the sample order and whichever samples an engine keeps; and the
# DIABLO sample plot's headers fit their panels. All data are synthetic.

cc_cfg <- function(col = "condition") {
    list(modes = list(multiomics = list(condition_column = col)))
}

cc_mae <- function(conditions, ids = sprintf("S%d", seq_along(conditions)), col = "condition") {
    x <- matrix(0, 2, length(ids), dimnames = list(c("f1", "f2"), ids))
    cd <- S4Vectors::DataFrame(conditions, row.names = ids)
    names(cd) <- col
    MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(list(
            a = SummarizedExperiment::SummarizedExperiment(list(expr = x)))),
        colData = cd)
}

# Three layers over 12 samples; `shift` separates the conditions in each.
cc_layers_mae <- function(ids, conditions, blocks) {
    exps <- lapply(stats::setNames(seq_along(blocks), blocks), function(i) {
        m <- withr::with_seed(i, matrix(stats::rnorm(8 * length(ids)), 8, length(ids),
                                        dimnames = list(paste0("b", i, "_", 1:8), ids)))
        m[1:4, ] <- m[1:4, ] + rep(2 * as.integer(factor(conditions)), each = 4)
        SummarizedExperiment::SummarizedExperiment(list(expr = m))
    })
    MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(exps),
        colData = S4Vectors::DataFrame(condition = conditions, row.names = ids))
}


# --- the mapping ---------------------------------------------------------------------

test_that("the mapping depends on the condition names only", {
    skip_if_not_installed("MultiAssayExperiment")
    ref <- multiomics_condition_colors(cc_mae(c("beta", "Alpha", "gamma")), cc_cfg())
    # C-locale order: capitals first, on every machine.
    expect_identical(ref, stats::setNames(scales::hue_pal()(3), c("Alpha", "beta", "gamma")))
    for (v in list(c("gamma", "beta", "Alpha"),
                   c("Alpha", NA, "gamma", "gamma", "beta"),
                   factor(c("beta", "Alpha", "gamma"), levels = c("gamma", "beta", "Alpha")))) {
        expect_identical(multiomics_condition_colors(cc_mae(v), cc_cfg()), ref)
    }
    expect_named(multiomics_condition_colors(cc_mae(c(10, 2, 2)), cc_cfg()), c("10", "2"))
})

test_that("the condition column is read by name; without one there is no mapping", {
    skip_if_not_installed("MultiAssayExperiment")
    mae <- cc_mae(c("x", "y"), col = "my group")
    expect_named(multiomics_condition_colors(mae, cc_cfg("my group")), c("x", "y"))
    expect_identical(multiomics_sample_conditions(mae, cc_cfg("my group")), c(S1 = "x", S2 = "y"))
    expect_null(multiomics_condition_colors(mae, cc_cfg()))
    expect_null(multiomics_condition_colors(cc_mae(c(NA_character_, NA)), cc_cfg()))
})

test_that("every engine gets the colours of all canonical samples", {
    skip_if_not_installed("MultiAssayExperiment")
    # Condition A is measured by l1 only, so DIABLO and SNF never see it.
    ids <- sprintf("S%d", 1:10)
    conditions <- rep(c("B", "A", "C", "B", "C"), 2)
    full <- cc_layers_mae(ids, conditions, c("l1", "l2"))
    kept <- ids[conditions != "A"]
    exps <- list(l1 = full[["l1"]], l2 = full[["l2"]][, kept])
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = MultiAssayExperiment::ExperimentList(exps),
        colData = MultiAssayExperiment::colData(full))
    stub <- function(name, fn, env = parent.frame()) {
        old <- get(name, envir = globalenv())
        assign(name, fn, envir = globalenv())
        withr::defer(assign(name, old, envir = globalenv()), envir = env)
    }
    seen <- list()
    capture <- function(engine) function(mae, ..., cond_colors) {
        seen[[engine]] <<- list(colors = cond_colors, conditions = unique(mae$condition))
        list(ok = TRUE)
    }
    stub("run_mofa2_integration", capture("MOFA2"))
    stub("run_diablo_integration", capture("DIABLO"))
    stub("run_snf_integration", capture("SNF"))
    stub("plot_diablo_feature_heatmap", capture("heatmap"))
    for (w in c("write_mofa_results", "write_diablo_results", "write_snf_results")) {
        stub(w, function(...) invisible(NULL))
    }
    cfg <- list(params = list(seed = 7), modes = list(multiomics = list(
        bundles = list(a = "/a"), feature_selection = list(min_var_percentile = 0))))
    for (engine in c("MOFA2", "DIABLO", "SNF")) {
        suppressMessages(mod_multiomics_engine(engine, mae, multiomics_engine_config(cfg, engine),
                                               withr::local_tempdir(),
                                               list(problem = NULL, version = "0.0")))
    }
    expected <- stats::setNames(scales::hue_pal()(3), c("A", "B", "C"))
    for (plot in c("MOFA2", "DIABLO", "heatmap", "SNF")) {
        expect_identical(seen[[plot]]$colors, expected, info = plot)
    }
    expect_setequal(seen$SNF$conditions, c("B", "C"))
})


# --- the plots -----------------------------------------------------------------------

test_that("MOFA2, DIABLO and SNF plots draw a condition in the same colour", {
    for (p in c("MultiAssayExperiment", "mixOmics", "SNFtool", "MOFA2", "ComplexHeatmap")) {
        skip_if_not_installed(p)
    }
    ids <- sprintf("S%02d", 1:12)
    conditions <- rep(c("treated", "control", "mock"), 4)   # not in sorted order
    expected <- stats::setNames(scales::hue_pal()(3), c("control", "mock", "treated"))
    loadNamespace("ComplexHeatmap")

    for (ord in list(1:12, c(8, 3, 12, 1, 5, 10, 2, 7, 11, 4, 9, 6))) {
        mae <- cc_layers_mae(ids[ord], conditions[ord], c("l1", "l2"))
        truth <- stats::setNames(conditions, ids)
        cfg <- list(modes = list(multiomics = list(integration = list(
            diablo = list(cv_folds = 0), snf = list(K = 4, T = 5)))))
        dir <- withr::local_tempdir()

        # DIABLO sample scores: colour of every point.
        points <- NULL
        real_plot <- mixOmics::plotIndiv
        testthat::with_mocked_bindings(
            suppressWarnings(suppressMessages(diablo <- run_diablo_integration(mae, cfg, dir))),
            plotIndiv = function(...) points <<- real_plot(...)$df, .package = "mixOmics")
        expect_identical(points$col, unname(expected[as.character(points$group)]))

        # DIABLO and SNF heatmaps: the colours given to the Condition strip.
        strips <- list()
        testthat::with_mocked_bindings(suppressMessages({
            write_diablo_results(diablo, dir)
            plot_diablo_feature_heatmap(mae, dir, cfg)
            run_snf_integration(mae, cfg, dir)
        }), draw = function(object, ...) strips[[length(strips) + 1]] <<- object,
        .package = "ComplexHeatmap")
        expect_length(strips, 2L)
        for (ht in strips) {
            strip <- ht@top_annotation@anno_list$Condition@color_mapping
            hex <- substr(ComplexHeatmap::map_to_colors(strip, names(expected)), 1, 7)
            expect_identical(unname(hex), unname(expected))
        }

        # MOFA2's labelled factor plot, by sample.
        factors <- withr::with_seed(5, matrix(stats::rnorm(24), 12, 2, dimnames = list(ids, NULL)))
        meta <- as.data.frame(MultiAssayExperiment::colData(mae))
        p <- plot_mofa_factors(factors, meta, "condition",
                               cond_colors = multiomics_condition_colors(mae, cfg))
        expect_identical(ggplot2::layer_data(p, 1)$colour, unname(expected[truth[ids]]))
    }
})

test_that("MOFA2's own scatter plots use the mapping", {
    skip_if_not_installed("MOFA2")
    # The small trained model MOFA2 ships; no training.
    path <- system.file("extdata", "model.hdf5", package = "MOFA2")
    skip_if(!nzchar(path))
    model <- suppressWarnings(suppressMessages(MOFA2::load_model(path)))
    meta <- MOFA2::samples_metadata(model)
    meta$condition <- factor(rep(c("treated", "control"), length.out = nrow(meta)))
    MOFA2::samples_metadata(model) <- meta
    rownames(meta) <- meta$sample
    colors <- c(control = "#112233", mock = "#445566", treated = "#778899")
    factors <- do.call(rbind, MOFA2::get_factors(model))
    testthat::local_mocked_bindings(ggsave = function(...) NULL, .package = "ggplot2")
    plots <- suppressMessages(create_mofa_plots(
        model, list(factors = factors, weights = list(), r2_per_factor = diag(2)),
        meta, cc_cfg(), withr::local_tempdir(), cond_colors = colors))
    for (name in c("factors_1_2", "factors_1_3")) {
        p <- plots[[name]]
        expect_identical(ggplot2::layer_data(p, 1)$fill,
                         unname(colors[as.character(p$data$color_by)]), info = name)
    }
})

test_that("conditions coded as numbers are coloured as groups", {
    factors <- matrix(c(1, 2, 3, 3, 1, 2), 3, 2, dimnames = list(c("a", "b", "c"), NULL))
    meta <- data.frame(condition = c(1, 2, 1), row.names = c("a", "b", "c"))
    colors <- c("1" = "#112233", "2" = "#445566")
    p <- plot_mofa_factors(factors, meta, "condition", cond_colors = colors)
    expect_identical(ggplot2::layer_data(p, 1)$colour, c("#112233", "#445566", "#112233"))
})


# --- DIABLO sample plot headers ------------------------------------------------------

test_that("block headers fit their panels, blocks and legend are kept", {
    skip_if_not_installed("mixOmics")
    skip_if_not_installed("MultiAssayExperiment")
    ids <- sprintf("S%02d", 1:12)
    conditions <- rep(c("control", "a_long_condition_name"), 6)
    for (blocks in list(c("transcriptomics", "proteomics"),
                        c("transcriptomics", "proteomics", "metabolomics"),
                        c("transcriptomics", "a_block_with_quite_a_long_name", "lipidomics"))) {
        graph <- NULL
        header_in <- panel_in <- NULL
        real_plot <- mixOmics::plotIndiv
        testthat::with_mocked_bindings(
            suppressWarnings(suppressMessages(run_diablo_integration(
                cc_layers_mae(ids, conditions, blocks),
                list(modes = list(multiomics = list(integration = list(
                    diablo = list(cv_folds = 0))))),
                withr::local_tempdir()))),
            plotIndiv = function(...) {
                graph <<- real_plot(...)$graph
                # Measured on the PNG device the plot is drawn on.
                size <- ggplot2::calc_element("strip.text.x", ggplot2::theme_bw() + graph$theme)$size
                header_in <<- max(grid::convertWidth(grid::stringWidth(paste("Block:", blocks)),
                                                     "in", valueOnly = TRUE)) * size /
                    grid::get.gpar("fontsize")$fontsize
                gt <- ggplot2::ggplotGrob(graph)
                fixed <- sum(grid::convertWidth(gt$widths, "in", valueOnly = TRUE))
                panel_in <<- (grDevices::dev.size("in")[1] - fixed) / 2
            }, .package = "mixOmics")
        # Bold is up to a tenth wider than the plain text measured above.
        expect_lt(header_in * 1.1, panel_in)
        built <- ggplot2::ggplot_build(graph)
        expect_setequal(as.character(built$layout$layout$Block), paste("Block:", blocks))
        expect_true(all(unlist(built$layout$facet$params$free)))
        expect_identical(graph$theme$legend.position, "right")
    }
})
