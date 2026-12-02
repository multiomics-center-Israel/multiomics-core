# tests/testthat/test-mummichog-gsea-evidence-presentation.R
#
# How the GSEA Evidence (06w) is presented (06t): which pathways the report's
# GSEA Evidence tab shows, the display order of a pathway's ECs, and the
# overview's GSEA evidence column, which uses the same rule as the tab. None of
# this changes a result. Expected values are worked out by hand from
# ma_two_contrast_sections() and ma_evidence_fixture() (helper-mummichog-ma.R)
# or from the synthetic tables below. All data SYNTHETIC.

# A GSEA Evidence pathway summary with only the columns the presentation reads.
gev_synthetic <- function(p, pathways = sprintf("PW%02d", seq_along(p))) {
  list(pathway_summary = data.frame(
    check.names = FALSE, stringsAsFactors = FALSE,
    Pathway = pathways, "GSEA raw p" = p, "GSEA BH FDR" = pmin(1, 2 * p),
    "GSEA p-value available" = !is.na(p)))
}

gev_ov_row <- function(ov, pathway) {
  r <- ov[ov$Pathway == pathway, , drop = FALSE]
  expect_identical(nrow(r), 1L, label = pathway)
  r
}

# ---- which pathways the GSEA Evidence tab shows -------------------------------------

test_that("the tab shows nominal pathways by p-value, then name, at most 25", {
  ev <- gev_synthetic(c(0.04, 0.01, NA, 0.2, 0.01), c("d", "b", "n", "x", "a"))
  # Ties on p are broken by name; no p-value and not nominal are never shown.
  expect_identical(mmc_gsea_evidence_shown(ev, 0.05), c("a", "b", "d"))
  expect_identical(mmc_gsea_evidence_shown(ev, 0.05, max_n = 2), c("a", "b"))
  expect_identical(mmc_gsea_evidence_shown(ev, 0.03), c("a", "b"))
  expect_identical(mmc_gsea_evidence_shown(NULL, 0.05), character(0))
  ev30 <- gev_synthetic(seq(0.001, 0.03, length.out = 30))
  expect_identical(.MMC_GSEA_EVIDENCE_SHOWN_MAX, 25L)
  expect_identical(mmc_gsea_evidence_shown(ev30, 0.05), sprintf("PW%02d", 1:25))
})

# ---- display order of a pathway's ECs ------------------------------------------------

test_that("ECs are shown leading edge first, in the enrichment's direction, ties by id", {
  et <- data.frame(check.names = FALSE, stringsAsFactors = FALSE,
                   EmpiricalCompound = c("E5", "E1", "E3", "E2", "E4"),
                   "In leading edge" = c(TRUE, FALSE, TRUE, TRUE, FALSE),
                   "EC score" = c(2, 9, 5, 5, -1))
  shown <- function(es) et$EmpiricalCompound[mmc_gsea_evidence_ec_order(et, es)]
  # Positive enrichment: signed score descending (E2 and E3 tie at 5).
  expect_identical(shown(0.6), c("E2", "E3", "E5", "E1", "E4"))
  # Negative enrichment: signed score ascending.
  expect_identical(shown(-0.6), c("E5", "E2", "E3", "E4", "E1"))
  # No direction: EC id within each group, leading edge still first.
  expect_identical(shown(NA), c("E2", "E3", "E5", "E1", "E4"))
  expect_identical(shown(0), c("E2", "E3", "E5", "E1", "E4"))
  # Display only: the table itself is not reordered.
  expect_identical(et$EmpiricalCompound, c("E5", "E1", "E3", "E2", "E4"))
})

test_that("an empty leading edge lists every EC as a ranked member", {
  et <- data.frame(check.names = FALSE, EmpiricalCompound = c("E2", "E1"),
                   "In leading edge" = c(FALSE, FALSE), "EC score" = c(1, 3))
  expect_identical(et$EmpiricalCompound[mmc_gsea_evidence_ec_order(et, 0.4)],
                   c("E1", "E2"))
})

# ---- the overview's GSEA evidence column ---------------------------------------------

test_that("the overview points to the GSEA Evidence tab for exactly the pathways it shows", {
  tc <- ma_two_contrast_sections()
  a <- tc$sections[["HL_vs_LL"]]
  expect_false(is.null(a$gsea_evidence))
  expect_identical(gev_ov_row(a$overview, "TCA cycle")[["GSEA evidence"]], "See GSEA Evidence")
  expect_identical(gev_ov_row(a$overview, "Glycolysis")[["GSEA evidence"]], "See GSEA Evidence")
  expect_identical(gev_ov_row(a$overview, "Pyruvate metabolism")[["GSEA evidence"]],
                   "Not nominal: see Advanced / Downloads")
  shown <- mmc_gsea_evidence_shown(a$gsea_evidence, a$p_cutoff)
  expect_setequal(a$overview$Pathway[a$overview[["GSEA evidence"]] == "See GSEA Evidence"],
                  shown)
  # The compact HTML display carries the column too.
  disp <- mmc_overview_display(a$overview)
  expect_identical(disp[["GSEA evidence"]], a$overview[["GSEA evidence"]])
})

test_that("missing p-values, untested pathways and the 25-pathway limit are told apart", {
  tbl <- build_mummichog_pathway_table(
    ma_pathway_table(c("a", "b", "c"), c(2, 1, 1), c(5, 4, 4), c(0.01, 0.3, 0.4)))
  gsea <- data.frame(Pathway = c("a", "b"), P.Value = c(0.01, NA),
                     padj = c(0.02, NA), stringsAsFactors = FALSE)
  ev <- gev_synthetic(c(0.01, NA), c("a", "b"))
  ov <- build_mummichog_overview(tbl, gsea_table = gsea, gsea_evidence = ev,
                                 gsea_method = "fgsea")
  expect_identical(gev_ov_row(ov, "a")[["GSEA evidence"]], "See GSEA Evidence")
  expect_identical(gev_ov_row(ov, "b")[["GSEA evidence"]],
                   "No GSEA p-value: see Advanced / Downloads")
  expect_identical(gev_ov_row(ov, "c")[["GSEA evidence"]], "Not tested by GSEA")

  n <- 30
  pw <- sprintf("PW%02d", seq_len(n))
  p  <- seq(0.001, 0.03, length.out = n)
  tbl30 <- build_mummichog_pathway_table(
    ma_pathway_table(pw, rep(1, n), rep(4, n), rep(0.5, n)))
  gsea30 <- data.frame(Pathway = pw, P.Value = p, padj = pmin(1, 2 * p),
                       stringsAsFactors = FALSE)
  ov30 <- build_mummichog_overview(tbl30, gsea_table = gsea30,
                                   gsea_evidence = gev_synthetic(p, pw),
                                   gsea_method = "fgsea")
  v <- stats::setNames(ov30[["GSEA evidence"]], ov30$Pathway)
  expect_true(all(v[pw[1:25]] == "See GSEA Evidence"))
  expect_true(all(v[pw[26:30]] == "Beyond the 25 shown: see Advanced / Downloads"))
})

test_that("no GSEA, the legacy method and unbuilt evidence each say why there is none", {
  tbl <- build_mummichog_pathway_table(
    ma_pathway_table(c("a", "b"), c(2, 1), c(5, 4), c(0.01, 0.3)))
  gsea <- data.frame(Pathway = c("a", "b"), P.Value = c(0.01, 0.2),
                     padj = c(0.02, 0.2), stringsAsFactors = FALSE)
  none <- build_mummichog_overview(tbl)
  expect_true(all(none[["GSEA evidence"]] == "GSEA not run"))
  legacy <- build_mummichog_overview(tbl, gsea_table = gsea,
                                     gsea_evidence_note = "legacy reason",
                                     gsea_method = "metaboanalyst_legacy")
  expect_true(all(legacy[["GSEA evidence"]] == "Not built for the legacy GSEA method"))
  refused <- build_mummichog_overview(tbl, gsea_table = gsea,
                                      gsea_evidence_note = "refused",
                                      gsea_method = "fgsea")
  expect_true(all(refused[["GSEA evidence"]] ==
                    "Not available: GSEA Evidence not built (see GSEA Evidence)"))
  # Exports are named only when the evidence exists.
  expect_false(any(grepl("Advanced", c(none[["GSEA evidence"]], legacy[["GSEA evidence"]],
                                       refused[["GSEA evidence"]]))))

  # Through the sections: results without provenance.
  fx <- ma_evidence_fixture(provenance = FALSE)
  s <- suppressWarnings(suppressMessages(build_mummichog_report_sections(
    list(HL_vs_LL = fx$pathways), fx$config, files = fx$files,
    row_data = fx$row_data, de_res = fx$de_res, model = fx$model)))[["HL_vs_LL"]]
  expect_true(all(s$overview[["GSEA evidence"]] ==
                    "Not available: GSEA Evidence not built (see GSEA Evidence)"))
})

test_that("a pathway GSEA did not test reads 'Not tested', even when the evidence was not built", {
  # "c" is in the ORA table only: it could never have had GSEA Evidence, so it
  # must not read as legacy or unbuilt evidence.
  tbl <- build_mummichog_pathway_table(
    ma_pathway_table(c("a", "b", "c"), c(2, 1, 1), c(5, 4, 4), c(0.01, 0.3, 0.02)))
  gsea <- data.frame(Pathway = c("a", "b"), P.Value = c(0.01, 0.2),
                     padj = c(0.02, 0.2), stringsAsFactors = FALSE)
  for (case in list(
    list(method = "metaboanalyst_legacy", note = "legacy reason",
         want = "Not built for the legacy GSEA method"),
    list(method = "fgsea", note = "refused",
         want = "Not available: GSEA Evidence not built (see GSEA Evidence)"))) {
    ov <- build_mummichog_overview(tbl, gsea_table = gsea,
                                   gsea_evidence_note = case$note,
                                   gsea_method = case$method)
    expect_identical(gev_ov_row(ov, "a")[["GSEA evidence"]], case$want)
    expect_identical(gev_ov_row(ov, "b")[["GSEA evidence"]], case$want)
    expect_identical(gev_ov_row(ov, "c")[["GSEA evidence"]], "Not tested by GSEA")
  }
})

test_that("the GSEA evidence column changes no other overview column", {
  s <- ma_two_contrast_sections()$sections[["HL_vs_LL"]]
  args <- list(s$table, gsea_table = s$gsea$table, evidence = s$evidence,
               pathway_ids = NULL, p_cutoff = s$p_cutoff,
               evidence_note = s$evidence_note)
  with_gev <- do.call(build_mummichog_overview,
                      c(args, list(gsea_evidence = s$gsea_evidence, gsea_method = "fgsea")))
  without <- do.call(build_mummichog_overview, args)
  keep <- setdiff(names(with_gev), "GSEA evidence")
  expect_identical(with_gev[keep], without[keep])
  expect_identical(names(with_gev), .MMC_OVERVIEW_COLS)
  expect_identical(match("GSEA evidence", .MMC_OVERVIEW_COLS),
                   match("ORA evidence", .MMC_OVERVIEW_COLS) + 1L)
})
