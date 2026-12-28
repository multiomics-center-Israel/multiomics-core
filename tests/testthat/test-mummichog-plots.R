# tests/testthat/test-mummichog-plots.R
#
# Unit tests for the mummichog report presentation builders (06e):
# plot_mummichog_bubble(), build_mummichog_pathway_table(), and
# mummichog_report_titles(), the report sections, their exports and the
# export cleanup. Object-introspection style (no vdiffr / ggsave), matching
# test-plot-volcano.R; the fixture carries the columns
# read_mummichog_ma_pathways() produces, including the literal hyphenated
# `p-value` (the FET).

# A small pathway table shaped like read_mummichog_ma_pathways() output. Its
# MetaboAnalyst row order (ma_rank) is not the p-value order, so a builder that
# re-sorted by p would be caught.
make_pw <- function() {
  data.frame(
    check.names      = FALSE,
    stringsAsFactors = FALSE,
    ma_rank        = c(2, 1, 3),
    pathway_id     = c("map00380", "map00565", "map00970"),
    pathway        = c("Tryptophan metabolism", "Ether lipid metabolism",
                       "Aminoacyl-tRNA biosynthesis"),
    overlap_size   = c(5, 3, 8),
    pathway_size   = c(10, 6, 12),
    "p-value"      = c(0.02, 0.20, 0.60),
    FET            = c(0.02, 0.20, 0.60),
    EASE           = c(0.03, 0.25, 0.70),
    Gamma          = c(0.04, 0.30, 0.80),
    Empirical      = c(0.05, 0.35, 0.90),
    Holm_adj_FET   = c(0.06, 0.40, 0.60),
    Holm_adj_EASE  = c(0.09, 0.50, 0.70),
    Holm_adj_Gamma = c(0.12, 0.60, 0.80),
    ec_hits        = c("EC1", "EC2", "EC3")
  )
}

test_that("plot_mummichog_bubble builds a ggplot with the mockup mappings", {
  pw <- make_pw()
  p  <- plot_mummichog_bubble(pw, title = "T", subtitle = "S", p_cutoff = 0.05)

  expect_s3_class(p, "ggplot")
  expect_identical(p$labels$title, "T")
  expect_identical(p$labels$subtitle, "S")
  expect_match(p$labels$x, "Enrichment ratio")
  expect_match(p$labels$y, "-log10")

  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomHline" %in% geoms)   # the p = 0.05 reference line
  expect_true("GeomPoint" %in% geoms)   # the bubbles

  b  <- ggplot2::ggplot_build(p)
  pd <- b$data[[which(geoms == "GeomPoint")[1]]]
  expect_equal(sort(pd$x), sort(pw$overlap_size / pw$pathway_size))
  expect_equal(sort(pd$y), sort(-log10(pw[["p-value"]])), tolerance = 1e-6)
})

test_that("plot_mummichog_bubble returns NULL on empty / unusable input", {
  expect_null(plot_mummichog_bubble(NULL, title = "T"))
  expect_null(plot_mummichog_bubble(data.frame(), title = "T"))
  # missing the required overlap_size / pathway_size columns
  expect_null(plot_mummichog_bubble(data.frame(pathway = "x", `p-value` = 0.1,
                                               check.names = FALSE), title = "T"))
})

test_that("build_mummichog_pathway_table keeps MetaboAnalyst's order and names Holm", {
  pw <- make_pw()
  tb <- build_mummichog_pathway_table(pw)

  expect_s3_class(tb, "data.frame")
  expect_identical(colnames(tb),
                   c("Pathway", "Overlap", "Pathway size",
                     "Enrichment ratio", "p.value", "p.value EASE",
                     "p.value Gamma", "p.value empirical", "adj.p Holm FET",
                     "adj.p Holm EASE", "adj.p Holm Gamma"))
  # rows in MetaboAnalyst's own order (ma_rank), not re-sorted by p
  expect_identical(tb$Pathway, pw$pathway[order(pw$ma_rank)])
  expect_equal(tb[["p.value"]], pw$FET[order(pw$ma_rank)])
  expect_equal(tb[["Enrichment ratio"]][1], round(3 / 6, 3))
  expect_equal(tb[["adj.p Holm FET"]], pw$Holm_adj_FET[order(pw$ma_rank)])
  expect_equal(nrow(tb), nrow(pw))
})

test_that("build_mummichog_pathway_table returns NULL on empty input", {
  expect_null(build_mummichog_pathway_table(NULL))
  expect_null(build_mummichog_pathway_table(data.frame()))
})

test_that("mummichog_report_titles composes title/subtitle by model precedence", {
  de <- list(de_tables = list("LL_vs_HL" = data.frame(x = 1)))

  # model_ref URL -> leading token of the basename ("cre")
  cfg_ref <- list(modes = list(metabolomics = list(
    organism   = "Coelastrella",
    enrichment = list(mummichog = list(model_ref = list(
      url    = "https://x/releases/cre_kegg_20260711.json",
      sha256 = paste(rep("a", 64), collapse = "")))))))
  t1 <- mummichog_report_titles(cfg_ref, de)
  expect_identical(t1$title, "Mummichog pathway analysis — Coelastrella (cre model)")
  expect_identical(t1$subtitle, "LL vs HL, all features")

  # model_json -> basename without extension
  cfg_json <- list(modes = list(metabolomics = list(
    organism   = "Mus musculus",
    enrichment = list(mummichog = list(model_json = "/data/mmu_model.json")))))
  t2 <- mummichog_report_titles(cfg_json, de)
  expect_match(t2$title, "Mus musculus")
  expect_match(t2$title, "\\(mmu_model model\\)")

  # no organism and no model -> neither is named (there is no built-in model)
  cfg_none <- list(modes = list(metabolomics = list(
    enrichment = list(mummichog = list(enabled = TRUE)))))
  t3 <- mummichog_report_titles(cfg_none, de)
  expect_identical(t3$title, "Mummichog pathway analysis")

  # no contrast -> NULL subtitle
  expect_null(mummichog_report_titles(cfg_none, list())$subtitle)
})

test_that("save_mummichog_exports writes the table as TSV + CSV", {
  tmp <- withr::local_tempdir()
  tb  <- build_mummichog_pathway_table(make_pw())

  paths <- save_mummichog_exports(NULL, tb, tmp, contrast_label = "LL vs HL")

  tsv <- file.path(tmp, "mummichog_pinned", "mummichog_pathway_table_LL_vs_HL.tsv")
  csv <- file.path(tmp, "mummichog_pinned", "mummichog_pathway_table_LL_vs_HL.csv")
  expect_setequal(paths, c(tsv, csv))
  expect_true(file.exists(tsv))
  expect_true(file.exists(csv))
  # round-trips with the same rows
  back <- readr::read_tsv(tsv, show_col_types = FALSE)
  expect_equal(nrow(back), nrow(tb))
})

test_that("every TSV and CSV export round-trips a newline, a tab and a quote (#305)", {
  # Synthetic annotations of the kind a model or a user's annotation column can
  # carry. Row 5 repeats row 1 exactly, on purpose: a reader must get both
  # copies back, and the duplicate is the row whose newline splits a raw TSV.
  input <- data.frame(
    id    = c("EC1", "EC2", "EC3", "EC4", "EC1"),
    note  = c("line one\nline two", "col a\tcol b", "the \"best\" hit", "plain",
              "line one\nline two"),
    score = c(0.5, 0.25, 0.125, 0.0625, 0.5),
    stringsAsFactors = FALSE
  )
  # Guard the fixture itself, so a later edit cannot silently drop the case.
  expect_identical(sum(duplicated(input)), 1L)
  out <- withr::local_tempdir()

  # Every table the export helper writes, so the convention is pinned for all
  # of them and not only the one the defect was first seen in.
  written <- save_mummichog_exports(
    NULL, input, out, contrast_label = "A_vs_B",
    gsea = list(table = input), summary = input,
    evidence = list(pathway_summary = input, ec_table = input,
                    feature_table = input))

  stems <- c("mummichog_pathway_table", "mummichog_summary",
             "mummichog_gsea_table", "mummichog_evidence_pathways",
             "mummichog_evidence_empirical_compounds",
             "mummichog_evidence_features")
  files <- file.path(out, "mummichog_pinned",
                     c(outer(paste0(stems, "_A_vs_B"), c(".tsv", ".csv"), paste0)))
  expect_setequal(written, files)

  # Strict: declared types, no whitespace trimming, nothing read as NA, and
  # zero parse problems -- a split record cannot pass as a near miss.
  spec <- readr::cols(id = readr::col_character(),
                      note = readr::col_character(),
                      score = readr::col_double())
  for (f in files) {
    reader <- if (endsWith(f, ".tsv")) readr::read_tsv else readr::read_csv
    back <- reader(f, col_types = spec, na = character(), trim_ws = FALSE,
                   progress = FALSE)
    expect_identical(nrow(readr::problems(back)), 0L, label = basename(f))
    expect_identical(names(back), names(input), label = basename(f))
    expect_identical(nrow(back), nrow(input), label = basename(f))
    # Column by column, in order: together that is every row's full content,
    # duplicates included, without the reader's spec attributes getting in.
    for (col in names(input)) {
      expect_identical(back[[col]], input[[col]],
                       label = paste0(basename(f), "$", col))
    }
  }
})

test_that("save_mummichog_exports writes the plot as PNG + PDF (when a device exists)", {
  skip_if_not(isTRUE(capabilities("png")), "no PNG graphics device")
  tmp <- withr::local_tempdir()
  p   <- plot_mummichog_bubble(make_pw(), title = "T")

  paths <- save_mummichog_exports(p, NULL, tmp, contrast_label = "LL_vs_HL")

  png <- file.path(tmp, "mummichog_pinned", "mummichog_pathway_bubble_LL_vs_HL.png")
  pdf <- file.path(tmp, "mummichog_pinned", "mummichog_pathway_bubble_LL_vs_HL.pdf")
  expect_true(all(c(png, pdf) %in% paths))
  expect_true(file.exists(png))
  expect_true(file.exists(pdf))
})

test_that("save_mummichog_exports is a no-op when there is nothing to save", {
  tmp <- withr::local_tempdir()
  expect_length(save_mummichog_exports(NULL, NULL, tmp), 0)
})

test_that("mummichog_report_titles uses an explicit contrast for the subtitle", {
  cfg <- list(modes = list(metabolomics = list(
    organism   = "Coelastrella",
    enrichment = list(mummichog = list(model_json = "/m/cre.json")))))
  t <- mummichog_report_titles(cfg, contrast = "HL_48h_vs_LL_48h")
  expect_identical(t$subtitle, "HL_48h vs LL_48h, all features")
  expect_match(t$title, "Coelastrella")
})

test_that("build_mummichog_report_sections builds one section per usable contrast", {
  cfg <- list(modes = list(metabolomics = list(
    enrichment = list(mummichog = list(p_cutoff = 0.05)))))
  by_contrast <- list(
    "HL_24h_vs_LL_24h" = make_pw(),
    "HL_48h_vs_LL_48h" = make_pw(),
    "empty_contrast"   = NULL             # no result -> dropped
  )
  # No result files here, so each section says why it has no evidence.
  secs <- suppressWarnings(build_mummichog_report_sections(by_contrast, cfg))

  expect_named(secs, c("HL_24h_vs_LL_24h", "HL_48h_vs_LL_48h"))
  for (nm in names(secs)) {
    expect_s3_class(secs[[nm]]$plot, "ggplot")
    expect_s3_class(secs[[nm]]$table, "data.frame")
    expect_true(nzchar(secs[[nm]]$title))
    expect_true(nzchar(secs[[nm]]$slug))
  }
  expect_match(secs[["HL_24h_vs_LL_24h"]]$subtitle, "HL_24h vs LL_24h")
  expect_null(secs[["HL_24h_vs_LL_24h"]]$evidence)
  expect_match(secs[["HL_24h_vs_LL_24h"]]$evidence_note, "no MetaboAnalyst-compatible")
})

test_that("build_mummichog_report_sections gives colliding labels distinct slugs", {
  cfg <- list(modes = list(metabolomics = list(
    enrichment = list(mummichog = list(p_cutoff = 0.05)))))
  # two distinct labels that sanitise to the same token must not share a slug,
  # else their standalone exports would overwrite each other
  secs  <- suppressWarnings(build_mummichog_report_sections(
    list("A-B" = make_pw(), "A_B" = make_pw()), cfg))
  slugs <- vapply(secs, `[[`, character(1), "slug")

  expect_named(secs, c("A-B", "A_B"))                    # display keys keep originals
  expect_length(unique(slugs), 2L)                       # slugs are unique
  expect_true(all(grepl("^[A-Za-z0-9_]+$", slugs)))      # filesystem-safe
})

test_that("build_mummichog_report_sections returns empty list on NULL/empty input", {
  cfg <- list(modes = list(metabolomics = list(
    enrichment = list(mummichog = list()))))
  expect_length(build_mummichog_report_sections(NULL, cfg), 0)
  expect_length(build_mummichog_report_sections(list(), cfg), 0)
  expect_length(build_mummichog_report_sections(list(a = NULL), cfg), 0)
})


# ---- GSEA wiring: the engine's GSEA travels on the section ------------------------
#
# These exercise the wiring, not the statistics: the engine ran its GSEA in the
# stage (06o) and the pathway table carries it; the section must attach it
# without changing what was already there. The GSEA itself is covered by
# test-mummichog-ma-gsea.R.

# Sections of the hand-written R-engine fixture (helper-mummichog-ma.R).
ma_sections_of <- function(fx, cfg = fx$config) {
  suppressMessages(build_mummichog_report_sections(
    list(HL_vs_LL = fx$pathways), cfg, files = fx$files, row_data = fx$row_data,
    de_res = fx$de_res, model = fx$model))
}

test_that("GSEA is attached per contrast without disturbing the ORA fields", {
  fx <- ma_evidence_fixture()
  s  <- ma_sections_of(fx)[["HL_vs_LL"]]
  expect_identical(s$gsea, attr(fx$pathways, "ma_gsea"))
  expect_s3_class(s$gsea_plot, "ggplot")

  # `plot` is still the ORA bubble, not the GSEA scatter: the Shiny payload
  # carries this field and its meaning must not change.
  expect_s3_class(s$plot, "ggplot")
  bubble <- plot_mummichog_bubble(fx$pathways, title = s$title,
                                  subtitle = s$subtitle, p_cutoff = 0.05)
  expect_identical(s$plot$labels, bubble$labels)
  expect_false(identical(s$plot$labels, s$gsea_plot$labels))

  # And the ORA table is untouched by GSEA being there.
  expect_identical(s$table, build_mummichog_pathway_table(fx$pathways))
})

test_that("gsea_enabled = FALSE shows the ORA alone", {
  fx  <- ma_evidence_fixture()
  cfg <- fx$config
  cfg$modes$metabolomics$enrichment$mummichog$gsea_enabled <- FALSE
  s <- ma_sections_of(fx, cfg)[["HL_vs_LL"]]
  expect_null(s$gsea)
  expect_null(s$gsea_plot)
  expect_s3_class(s$plot, "ggplot")

  # Absent key means ON, so configs written before GSEA existed keep working.
  cfg$modes$metabolomics$enrichment$mummichog$gsea_enabled <- NULL
  expect_false(is.null(ma_sections_of(fx, cfg)[["HL_vs_LL"]]$gsea))
})

test_that("save_mummichog_exports writes and then clears the GSEA files", {
  fx  <- ma_evidence_fixture()
  out <- withr::local_tempdir()
  s   <- ma_sections_of(fx)[["HL_vs_LL"]]

  written <- save_mummichog_exports(NULL, s$table, out, contrast_label = s$slug,
                                    gsea = s$gsea)
  gsea_tsv <- file.path(out, "mummichog_pinned",
                        "mummichog_gsea_table_HL_vs_LL.tsv")
  expect_true(file.exists(gsea_tsv))
  expect_true(gsea_tsv %in% written)

  # A rerun that comes back without GSEA must not leave the old table behind
  # reading as current -- and must not touch the pathway exports beside it.
  pathway_tsv <- file.path(out, "mummichog_pinned",
                           "mummichog_pathway_table_HL_vs_LL.tsv")
  expect_true(file.exists(pathway_tsv))
  save_mummichog_exports(NULL, s$table, out, contrast_label = s$slug)
  expect_false(file.exists(gsea_tsv))
  expect_true(file.exists(pathway_tsv))
})

test_that("the GSEA scatter is drawn at the configured p cutoff", {
  fx  <- ma_evidence_fixture()
  cfg <- fx$config
  cfg$modes$metabolomics$enrichment$mummichog$p_cutoff <- 0.2
  s <- ma_sections_of(fx, cfg)[["HL_vs_LL"]]

  # The report's figure legend quotes the cutoff from config, so a scatter
  # drawn at the function default would caption a line it did not draw.
  ref <- plot_mummichog_gsea_scatter(s$gsea$table, title = s$title,
                                     subtitle = s$subtitle, p_cutoff = 0.2)
  other <- plot_mummichog_gsea_scatter(s$gsea$table, title = s$title,
                                       subtitle = s$subtitle, p_cutoff = 0.05)
  yint <- function(p) {
    vapply(p$layers, function(l) {
      v <- l$data$yintercept
      if (is.null(v)) NA_real_ else as.numeric(v)[1]
    }, numeric(1))
  }
  expect_equal(yint(s$gsea_plot), yint(ref))
  expect_false(isTRUE(all.equal(yint(s$gsea_plot), yint(other))))
})

test_that("the evidence and GSEA cleanups coexist in one call", {
  out <- withr::local_tempdir()
  dest <- file.path(out, "mummichog_pinned")

  tbl  <- data.frame(Pathway = "P", stringsAsFactors = FALSE)
  evid <- list(pathway_summary = tbl, ec_table = tbl, feature_table = tbl)
  gsea <- list(table = tbl)

  first <- save_mummichog_exports(NULL, tbl, out, contrast_label = "C",
                                  gsea = gsea, evidence = evid)
  ev_tsv   <- file.path(dest, "mummichog_evidence_pathways_C.tsv")
  gs_tsv   <- file.path(dest, "mummichog_gsea_table_C.tsv")
  path_tsv <- file.path(dest, "mummichog_pathway_table_C.tsv")
  expect_true(all(file.exists(ev_tsv, gs_tsv, path_tsv)))
  expect_true(all(c(ev_tsv, gs_tsv) %in% first))

  # A rerun with neither must clear BOTH sets. Adding the GSEA cleanup once
  # replaced the evidence one instead of sitting beside it, which left stale
  # evidence tables on disk reading as current; this pins that they coexist.
  save_mummichog_exports(NULL, tbl, out, contrast_label = "C")
  expect_false(file.exists(ev_tsv))
  expect_false(file.exists(gs_tsv))
  expect_true(file.exists(path_tsv))
})

test_that("a contrast with no section still loses its stale GSEA exports", {
  root <- withr::local_tempdir()
  out  <- withr::local_tempdir()
  dest <- file.path(out, "mummichog_pinned")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)

  f <- ma_evidence_fixture(root)         # one contrast: HL_vs_LL

  # A previous run's GSEA exports for that contrast, left behind because this
  # run produced no section for it (no plottable ORA table, so the section
  # loop never visits it and never clears them by name).
  stale <- file.path(dest, c("mummichog_gsea_table_HL_vs_LL.tsv",
                             "mummichog_gsea_table_HL_vs_LL.csv",
                             "mummichog_gsea_scatter_HL_vs_LL.png",
                             "mummichog_gsea_scatter_HL_vs_LL.pdf"))
  file.create(stale)
  # Exports of other kinds, and of other contrasts, must survive.
  keep <- file.path(dest, c("mummichog_pathway_table_HL_vs_LL.tsv",
                            "mummichog_evidence_pathways_HL_vs_LL.tsv",
                            "mummichog_gsea_table_OTHER.tsv"))
  file.create(keep)

  gone <- clear_orphan_mummichog_gsea_exports(f$files, list(), out)

  expect_setequal(gone, stale)
  expect_false(any(file.exists(stale)))
  expect_true(all(file.exists(keep)))
})

test_that("a contrast with no section also loses its stale Summary exports", {
  root <- withr::local_tempdir()
  out  <- withr::local_tempdir()
  dest <- file.path(out, "mummichog_pinned")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)

  f <- ma_evidence_fixture(root)         # one contrast: HL_vs_LL

  stale <- file.path(dest, c("mummichog_summary_HL_vs_LL.tsv",
                             "mummichog_summary_HL_vs_LL.csv"))
  file.create(stale)
  keep <- file.path(dest, "mummichog_summary_OTHER.tsv")
  file.create(keep)

  gone <- clear_orphan_mummichog_gsea_exports(f$files, list(), out)
  expect_setequal(gone, stale)
  expect_false(any(file.exists(stale)))
  expect_true(file.exists(keep))

  # A live section's Summary is the section's to manage, never an orphan.
  file.create(stale)
  gone <- clear_orphan_mummichog_gsea_exports(
    f$files, list(HL_vs_LL = list(slug = "HL_vs_LL")), out)
  expect_length(gone, 0L)
  expect_true(all(file.exists(stale)))
})

test_that("a live section's GSEA exports are never cleared as orphans", {
  root <- withr::local_tempdir()
  out  <- withr::local_tempdir()
  dest <- file.path(out, "mummichog_pinned")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)

  f <- ma_evidence_fixture(root)
  live <- file.path(dest, "mummichog_gsea_table_HL_vs_LL.tsv")
  file.create(live)

  # The same contrast DOES have a section this run, so its exports are the
  # section's to manage -- deleting them here would remove a current result.
  gone <- clear_orphan_mummichog_gsea_exports(
    f$files, list(HL_vs_LL = list(slug = "HL_vs_LL")), out)

  expect_length(gone, 0L)
  expect_true(file.exists(live))
})

test_that("orphan cleanup follows the de-duplicated slug, not the bare sanitise", {
  out  <- withr::local_tempdir()
  root <- withr::local_tempdir()
  dest <- file.path(out, "mummichog_pinned")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)

  # Two contrast labels that collapse to ONE token. The stage therefore names
  # its directories A_B and A_B_1, and a run in which both produced sections
  # wrote exports under both slugs.
  mp <- file.path(root, "mummichog_pinned")
  for (d in c("A_B", "A_B_1")) {
    dir.create(file.path(mp, d, "metaboanalyst"), recursive = TRUE,
               showWarnings = FALSE)
    file.create(file.path(mp, d, "metaboanalyst", "ma_pathway_results.tsv"))
  }
  readr::write_tsv(
    data.frame(dir = c("A_B", "A_B_1"), contrast = c("A-B", "A_B"),
               stringsAsFactors = FALSE),
    file.path(mp, "contrasts.tsv"))
  files <- list.files(mp, recursive = TRUE, full.names = TRUE)

  live_f  <- file.path(dest, "mummichog_gsea_table_A_B.tsv")
  stale_f <- file.path(dest, "mummichog_gsea_table_A_B_1.tsv")
  file.create(live_f, stale_f)

  # Only one contrast has a section this run, so its slug is the bare token.
  # Sanitising each label independently would yield c("A_B", "A_B") and the
  # "_1" file would never be named -- the case this function exists to catch.
  gone <- clear_orphan_mummichog_gsea_exports(
    files, list(A_B = list(slug = "A_B")), out)

  expect_true(stale_f %in% gone)
  expect_false(file.exists(stale_f))
  expect_true(file.exists(live_f))       # never the live section's own file
})


# =============================================================================
# Issue #306: the target-ready wrappers (05c) that lift the sections and their
# exports out of the HTML report module. The DAG side is asserted in
# test-pipeline-orchestration.R; these cover what the two functions actually do.
# =============================================================================

test_that("mod_mummichog_exports writes exactly what save_mummichog_exports writes", {
  fx   <- ma_evidence_fixture()
  secs <- ma_sections_of(fx)

  via_wrapper <- withr::local_tempdir()
  direct      <- withr::local_tempdir()

  written <- mod_mummichog_exports(secs, fx$files, via_wrapper)

  s <- secs[["HL_vs_LL"]]
  expected <- save_mummichog_exports(s$plot, s$table, direct,
                                     contrast_label = s$slug,
                                     gsea      = s$gsea,
                                     gsea_plot = s$gsea_plot,
                                     evidence  = s$evidence,
                                     summary   = s$summary,
                                     gsea_evidence = s$gsea_evidence)

  # Same file set, same names -- the move must not rename or drop an export.
  # The one addition is the all-contrast mummichog workbook (06v).
  expect_setequal(setdiff(basename(written), .MMC_WORKBOOK_FILE), basename(expected))
  if (requireNamespace("openxlsx", quietly = TRUE)) {
    expect_true(.MMC_WORKBOOK_FILE %in% basename(written))
  }
  expect_true(length(written) > 0)
  expect_true(all(file.exists(written)))
  expect_true(all(dirname(written) == file.path(via_wrapper, "mummichog_pinned")))
})

test_that("mod_mummichog_exports is a no-op when there are no sections", {
  f   <- ma_evidence_fixture()
  out <- withr::local_tempdir()

  expect_length(mod_mummichog_exports(NULL,   f$files, out), 0L)
  expect_length(mod_mummichog_exports(list(), f$files, out), 0L)
  expect_length(list.files(out, recursive = TRUE), 0L)
})

test_that("mod_mummichog_exports still sweeps a section-less contrast's stale GSEA", {
  f    <- ma_evidence_fixture()
  out  <- withr::local_tempdir()
  dest <- file.path(out, "mummichog_pinned")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)

  # A previous run's GSEA table for a contrast that produced no section this
  # time. The by-name clearing inside save_mummichog_exports() never visits it,
  # so the wrapper has to carry the orphan sweep across with the loop -- losing
  # it would leave a stale table reading as current.
  stale <- file.path(dest, "mummichog_gsea_table_HL_vs_LL.tsv")
  file.create(stale)

  expect_length(mod_mummichog_exports(list(), f$files, out), 0L)
  expect_false(file.exists(stale))
})

test_that("mod_mummichog_exports consumes the sections and never rebuilds them", {
  fx   <- ma_evidence_fixture()
  out  <- withr::local_tempdir()
  secs <- ma_sections_of(fx)

  # Booby-trap the builder AFTER the sections exist: a writer that recomputed
  # them would rebuild the evidence on every deleted export, and could produce
  # a PNG that disagrees with the one the report embedded.
  target <- environment(mod_mummichog_exports)
  orig   <- get("build_mummichog_report_sections", envir = target)
  assign("build_mummichog_report_sections",
         function(...) stop("the exports target must not rebuild sections"),
         envir = target)
  withr::defer(assign("build_mummichog_report_sections", orig, envir = target))

  written <- mod_mummichog_exports(secs, fx$files, out)
  expect_true(length(written) > 0)
  expect_true(all(file.exists(written)))
})

test_that("mod_mummichog_sections forwards row_data and the whole DE result", {
  seen   <- NULL
  target <- environment(mod_mummichog_sections)
  orig   <- get("build_mummichog_report_sections", envir = target)
  assign("build_mummichog_report_sections",
         function(pathways_by_contrast, config, files = NULL, row_data = NULL,
                  de_res = NULL, model = NULL, enrichment_res = NULL,
                  main_de_res = de_res) {
           seen <<- list(pathways = pathways_by_contrast, config = config,
                         files = files, row_data = row_data, de_res = de_res,
                         enrichment_res = enrichment_res,
                         main_de_res = main_de_res)
           list()
         }, envir = target)
  withr::defer(assign("build_mummichog_report_sections", orig, envir = target))

  pre    <- list(row_data = data.frame(feature_id = c("f1", "f2")))
  de_res <- list(method = "wilcoxon",
                 de_tables = list(A_vs_B = data.frame(logFC = 1)))
  pw     <- list(A_vs_B = data.frame(pathway = "P", `p-value` = 0.01,
                                     check.names = FALSE))

  enr    <- list(ora = data.frame(pathway = "P"))
  mod_mummichog_sections(pathways = pw, files = "a.tsv", pre = pre,
                         de_res = de_res, config = list(cfg = TRUE),
                         enrichment_res = enr)

  expect_identical(seen$pathways, pw)
  # The Summary's "also supported by identified-metabolite enrichment" column.
  expect_identical(seen$enrichment_res, enr)
  expect_identical(seen$files, "a.tsv")
  expect_identical(seen$row_data, pre$row_data)
  # The WHOLE de_res, not just its tables: the input counts read
  # de_res$summary_df (pass_any_contrast) beside the contrast's own table.
  expect_identical(seen$de_res, de_res)
  # One population: the main DE result is that same result.
  expect_identical(seen$main_de_res, de_res)

  # A mummichog population of its own: its DE result ranks and annotates,
  # the main analysis's supplies the overall-selection count.
  main_de <- list(method = "wilcoxon",
                  summary_df = data.frame(feature_id = "f1", pass_any_contrast = 1))
  mod_mummichog_sections(pathways = pw, files = "a.tsv", pre = pre,
                         de_res = de_res, config = list(cfg = TRUE),
                         enrichment_res = enr, main_de_res = main_de)
  expect_identical(seen$de_res, de_res)
  expect_identical(seen$main_de_res, main_de)
})
