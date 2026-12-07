# tests/testthat/test-mummichog-report-render.R
#
# Render smoke test for the metabolomics report's Mummichog section.
#
# The chunks are EXTRACTED FROM THE REAL TEMPLATE at test time (never copied
# here), so this cannot drift from what the pipeline actually renders. It checks
# that the section survives knitting in the shapes it can take:
#   * full      -- Summary, ORA plot, GSEA plot, ORA Evidence, Advanced
#   * ORA only  -- GSEA and evidence genuinely unavailable
#   * nothing   -- no mummichog results at all
#
# The per-contrast contract pinned below: Summary -> ORA plot -> GSEA plot ->
# ORA Evidence -> Advanced / Downloads, with the full tables under Advanced
# rather than as tabs of their own.
#
# Skipped when rmarkdown/pandoc are unavailable, like the report module itself.

METAB_ROOT <- normalizePath(if (dir.exists("R")) "." else "../..",
                            mustWork = FALSE)
METAB_TEMPLATE <- file.path(METAB_ROOT, "R", "pipeline", "metabolomics",
                            "templates", "report_metabolomics.Rmd")

# Pull one named chunk (```{r <label>...} ... ```) out of an Rmd, verbatim.
extract_chunk <- function(lines, label) {
  starts <- grep(sprintf("^```\\{r %s[,}]", label), lines)
  if (length(starts) != 1L) {
    stop("expected exactly one '", label, "' chunk, found ", length(starts))
  }
  ends <- grep("^```\\s*$", lines)
  end  <- ends[ends > starts[1]][1]
  lines[starts[1]:end]
}

# A synthetic section list shaped exactly like build_mummichog_report_sections()
# returns, so the harness exercises the template's rendering contract without
# needing fgsea or a mummichog run.
render_fixture_sections <- function(with_gsea = TRUE, with_evidence = TRUE,
                                    nominal = TRUE, gsea_only = FALSE,
                                    gsea_method = "fgsea",
                                    tie_sensitive = character(0),
                                    n_p_unavailable = 0L) {
  # The shape read_mummichog_ma_pathways() returns (FET as `p-value`).
  p_ora <- if (nominal) c(0.01, 0.30) else c(0.20, 0.30)
  pw <- data.frame(
    check.names = FALSE, stringsAsFactors = FALSE,
    ma_rank      = c(1, 2),
    pathway_id   = c("xx00071", "xx00010"),
    pathway      = c("Fatty acid degradation", "Glycolysis"),
    overlap_size = c(2, 1),
    pathway_size = c(2, 4),
    "p-value"    = p_ora,
    FET = p_ora, EASE = p_ora, Gamma = p_ora, Empirical = p_ora,
    Holm_adj_FET = pmin(1, 2 * p_ora), Holm_adj_EASE = pmin(1, 2 * p_ora),
    Holm_adj_Gamma = pmin(1, 2 * p_ora),
    ec_hits      = c("E196;E3", "E2")
  )

  gsea <- NULL
  gsea_plot <- NULL
  if (with_gsea) {
    gtab <- data.frame(
      check.names = FALSE, stringsAsFactors = FALSE,
      "Pathway"                         = c("Fatty acid degradation", "Glycolysis"),
      "Pathway size (model compounds)"  = c(2, 4),
      "Detected ECs"                    = c(2, 2),
      "Tested size"                     = c(2, 2),
      "ES"                              = c(0.8, -0.4),
      "NES"                             = c(1.9, -1.1),
      # gsea_only: Glycolysis becomes nominal in GSEA while its ORA p stays 0.30,
      # although an ORA evidence row exists for it.
      "P.Value"                         = if (!nominal) c(0.2, 0.4) else
                                            c(0.002, if (gsea_only) 0.010 else 0.400),
      "padj"                            = c(0.004, 0.400),
      "Leading-edge EmpiricalCompounds" = c("E196; E3", "E2"),
      "ES defaulted by reference implementation" = c(FALSE, FALSE),
      "ES fallback reason"                       = c(NA_character_, NA_character_)
    )
    # The fields mmc_ma_gsea() returns for the method that ran.
    legacy <- identical(gsea_method, "metaboanalyst_legacy")
    gsea <- list(
      table = gtab, n_ec = 24L, n_pathways = 2L,
      n_es_defaulted = 0L, es_fallback_reasons = character(0),
      metric = "t_statistic",
      metric_label = "signed t statistic (DE method 'limma', column 'statistic')",
      de_method = "limma",
      method = gsea_method,
      method_label = mmc_gsea_method_label(gsea_method, "1.36.2"),
      nes_note = mmc_gsea_nes_note(gsea_method),
      deviations = character(0),
      ties = if (legacy) NULL else list(
        n_ec = 24L, n_tied_ec = 6L, prop_tied_ec = 0.25, n_tie_groups = 3L,
        tie_sensitive_pathways = tie_sensitive),
      n_p_unavailable = n_p_unavailable,
      log2err_summary = if (legacy) NULL else list(max = 0.12,
                                                   n_unavailable = 1L),
      params = c(if (legacy) list(n_perm = 100L) else
                   list(nperm_simple = 10000L),
                 list(min_size = 1, max_size = Inf, gsea_param = 1,
                      seed = 123L)),
      reference = if (legacy) list(repo = "xia-lab/MetaboAnalystR",
                                   commit = .MMC_GSEA_REF_COMMIT) else
        list(method = "fgsea::fgsea (fgseaMultilevel)", package = "fgsea",
             version = "1.36.2"))
    gsea_plot <- plot_mummichog_gsea_scatter(gtab, title = "GSEA",
                                             p_cutoff = 0.05)
  }

  evidence <- NULL
  if (with_evidence) {
    evidence <- list(
      pathway_summary = data.frame(
        check.names = FALSE, stringsAsFactors = FALSE,
        "Pathway"               = c("Fatty acid degradation", "Glycolysis"),
        "Overlap"               = c(2, 1),
        "Detected pathway size" = c(2, 4),
        "Enrichment ratio"      = c(1, 0.25),
        "p.value"               = c(0.01, 0.30),
        "Supporting ECs"        = c(2, 1),
        "Supporting features"   = c(3, 1),
        "ECs Match"             = c(1, 1),
        "ECs Conflict"          = c(1, 0),
        "ECs Mixed"             = c(0, 0),
        "ECs Not assessed"      = c(0, 0),
        "feature-EC links Match"        = c(1, 1),
        "feature-EC links Conflict"     = c(1, 0),
        "feature-EC links Not assessed" = c(1, 0)),
      ec_table = data.frame(
        check.names = FALSE, stringsAsFactors = FALSE,
        "Pathway"                       = c("Fatty acid degradation",
                                            "Fatty acid degradation", "Glycolysis"),
        "EmpiricalCompound"             = c("E196", "E3", "E2"),
        "# Features"                    = c(2, 1, 1),
        "Pathway-matching candidate(s)" = c("C00020", "C00186", "C00031"),
        "Candidate name(s)"             = c("AMP", "(S)-Lactate", "D-Glucose"),
        "Candidate KEGG ID(s)"          = c("C00020", "C00186", "C00031"),
        "Original annotation"           = c("AMP", "D-Glucose", "D-glucose"),
        "Annotation confidence"         = c("Level 1", "Level 1", "Level 2"),
        "Agreement"                     = c("Match", "Conflict", "Match"),
        "n_match"                       = c(1, 0, 1),
        "n_conflict"                    = c(0, 1, 0),
        "n_not_assessed"                = c(1, 0, 0)),
      feature_table = data.frame(
        check.names = FALSE, stringsAsFactors = FALSE,
        "Pathway"               = c("Fatty acid degradation",
                                    "Fatty acid degradation",
                                    "Fatty acid degradation", "Glycolysis"),
        "EmpiricalCompound"     = c("E196", "E196", "E3", "E2"),
        "Feature"               = c("feat_1", "feat_2", "feat_4", "feat_3"),
        "m/z"                   = c(348.07, 370.05, 89.02, 181.07),
        "RT"                    = c(3.1, 3.1, 0.8, 1.2),
        "Adduct/ion"            = c("M+H[1+]", "M+Na[1+]", "M-H[-]", "M+H[1+]"),
        "Feature p-value"       = c(0.002, 0.010, 0.001, 0.030),
        "Feature statistic"     = c(4.1, 2.6, -5.5, -2.0),
        "Significant"           = c(TRUE, TRUE, TRUE, TRUE),
        "Original annotation"   = c("AMP", NA, "D-Glucose", "D-glucose"),
        "Annotation ID"         = c("C00020", NA, "C00031", NA),
        "Annotation confidence" = c("Level 1", NA, "Level 1", "Level 2"),
        "Agreement"             = c("Match", "Not assessed", "Conflict", "Match"))
    )
  }

  tbl <- build_mummichog_pathway_table(pw)
  summary <- build_mummichog_summary(
    tbl, gsea_table = gsea$table, evidence = evidence,
    pathway_ids = c("Fatty acid degradation" = "xx00071",
                    "Glycolysis" = "xx00010"),
    library_ids = c("xx00071", "xx00010"), p_cutoff = 0.05)

  list("HL_vs_LL" = list(
    title     = "Mummichog pathway analysis - test (test model)",
    subtitle  = "HL vs LL, all features",
    plot      = plot_mummichog_bubble(pw, title = "ORA", p_cutoff = 0.05),
    table     = tbl,
    gsea      = gsea,
    gsea_plot = gsea_plot,
    evidence  = evidence,
    summary   = summary,
    slug      = "HL_vs_LL"))
}

# Build and knit a harness Rmd made of the template's own setup + mummichog
# chunks. Returns the rendered HTML as a single string.
render_mummichog_section <- function(sections, dir, mummichog_cfg = list()) {
  tmpl <- readLines(METAB_TEMPLATE, warn = FALSE)
  chunks <- c(
    extract_chunk(tmpl, "setup"),
    "",
    # The template's own unpack chunk, so `mummi_sections` and `has_gsea` are
    # derived exactly as the real report derives them.
    extract_chunk(tmpl, "unpack-results"),
    "",
    "# Mummichog Pathway Analysis (m/z-based) {.tabset}",
    "",
    extract_chunk(tmpl, "mummichog-methodology"),
    "",
    extract_chunk(tmpl, "mummichog-per-contrast")
  )
  rmd <- c(
    "---", 'title: "mummichog render smoke test"',
    "output:", "  html_document:", "    self_contained: true",
    "params:", "  config: NULL", "  mummichog_sections: NULL",
    "  pre: NULL", "  qc_res: NULL", "  de_res: NULL", "  rf_res: NULL",
    "  plsda_res: NULL", "  enrichment_res: NULL", "  network_res: NULL",
    "  clustering_res: NULL", "  commentary_file: NULL", "---", "",
    chunks
  )
  path <- file.path(dir, "smoke.Rmd")
  writeLines(rmd, path)

  cfg <- list(
    project = list(name = "Test", analyst = "Tester", analysis_round = "A01"),
    modes = list(metabolomics = list(
      organism = "Coelastrella",
      enrichment = list(mummichog = utils::modifyList(list(
        enabled = TRUE, p_cutoff = 0.05, tolerance_ppm = 10,
        n_permutations = 100), mummichog_cfg))))
  )

  # Mirror the report module: render in a child of an environment holding the
  # pipeline's R functions, which is where `%||%` and the plot builders live.
  fns <- new.env(parent = globalenv())
  for (f in list.files(file.path(METAB_ROOT, "R"), pattern = "\\.[Rr]$",
                       recursive = TRUE, full.names = TRUE)) {
    try(sys.source(f, envir = fns), silent = TRUE)
  }

  out <- rmarkdown::render(
    input = path, output_file = "smoke.html", output_dir = dir,
    params = list(config = cfg, mummichog_sections = sections),
    envir = new.env(parent = fns), quiet = TRUE
  )
  # Collapse whitespace: pandoc hard-wraps prose, so a phrase we assert on can
  # otherwise straddle a line break.
  gsub("[[:space:]]+", " ", paste(readLines(out, warn = FALSE), collapse = " "))
}

skip_unless_renderable <- function() {
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("DT")
  skip_if_not(rmarkdown::pandoc_available(), "pandoc not available")
  skip_if_not(file.exists(METAB_TEMPLATE), "report template not found")
}

# Character offset of a pandoc section anchor, or NA when the tab is absent.
# Tab ORDER is part of this section's contract -- the Summary is what a reader
# meets first -- so the tests assert on positions, not just on presence.
anchor_at <- function(html, id) {
  m <- regexpr(sprintf('id="%s"', id), html, fixed = TRUE)
  if (m[[1]] == -1L) NA_integer_ else as.integer(m[[1]])
}

# The HTML between two anchors, i.e. one tab's own content. Lets a test assert
# what a tab does NOT contain, which is how "no ORA plot under a GSEA heading"
# is checked.
tab_body <- function(html, from, to) {
  a <- anchor_at(html, from)
  b <- anchor_at(html, to)
  expect_false(is.na(a), info = paste("missing tab:", from))
  expect_false(is.na(b), info = paste("missing tab:", to))
  substr(html, a, b)
}

# The data of the tables in one tab: the htmlwidget JSON payloads, without the
# tab's prose. The Summary legend defines every row label whether or not a row
# carries it, so a label assertion made on the whole tab cannot fail (or, negated,
# cannot pass); made on the payload it checks the rows.
tab_table_data <- function(tab) {
  m <- regmatches(tab, gregexpr(
    '<script[^>]*data-for="htmlwidget-[^"]*"[^>]*>.*?</script>', tab, perl = TRUE))[[1]]
  expect_gt(length(m), 0L, label = "number of table widgets in the tab")
  paste(m, collapse = " ")
}

# Real MetaboAnalyst-compatible sections, built by
# build_mummichog_report_sections() from the synthetic result files of
# ma_evidence_fixture() (helper-mummichog-ma.R). Defined here, before any test,
# because testthat runs a file top to bottom.
render_ma_sections <- function(model_sha = NULL, de_res = NULL) {
  fx <- ma_evidence_fixture()
  model <- fx$model
  if (!is.null(model_sha)) attr(model, "sha256") <- model_sha
  suppressWarnings(suppressMessages(build_mummichog_report_sections(
    list(HL_vs_LL = fx$pathways), fx$config, files = fx$files,
    row_data = fx$row_data, de_res = de_res %||% fx$de_res, model = model)))
}
MA_RENDER_CFG <- list(ionization_mode = "mixed",
                      polarity_column = "Reference Ion")


test_that("the mummichog section renders with GSEA and evidence", {
  skip_unless_renderable()

  html <- render_mummichog_section(render_fixture_sections(),
                                   withr::local_tempdir())

  # The five per-contrast tabs, matched on their section ids so prose that
  # merely mentions a tab name cannot stand in for the tab itself, in order.
  tabs <- c("summary", "ora-plot", "gsea-plot", "ora-evidence",
            "advanced-downloads")
  at <- vapply(tabs, function(id) anchor_at(html, id), integer(1))
  expect_false(anyNA(at), info = paste(tabs[is.na(at)], collapse = ", "))
  expect_true(all(diff(at) > 0))

  # The full tables are no longer tabs of their own.
  expect_false(grepl('id="gsea-results-table"', html, fixed = TRUE))
  expect_false(grepl('id="ora-results-table"', html, fixed = TRUE))
  expect_false(grepl('id="supporting-evidence"', html, fixed = TRUE))

  # The Summary: the top-ranked pathways with their compact cells and labels.
  summary_tab <- tab_body(html, "summary", "ora-plot")
  expect_match(summary_tab, "Top 20 Mummichog pathways for this contrast", fixed = TRUE)
  # pageLength 20 for this table only, so the whole top 20 fits one page.
  expect_match(summary_tab, '"pageLength":20', fixed = TRUE)
  summary_rows <- tab_table_data(summary_tab)
  expect_match(summary_tab, "Fatty acid degradation", fixed = TRUE)
  expect_match(summary_rows, "Mummichog-only candidate", fixed = TRUE)
  expect_match(summary_rows, "Not tested", fixed = TRUE)
  expect_match(summary_tab, "2 ECs / 3 features", fixed = TRUE)
  expect_match(summary_tab, "unadjusted Fisher exact test (FET) p-value", fixed = TRUE)
  # Ranked, but not nominal: listed, and never called a candidate.
  expect_match(summary_tab, "Glycolysis", fixed = TRUE)
  expect_match(summary_rows, "No nominal Mummichog signal", fixed = TRUE)

  # Each plot tab carries its own plot, legend and one-line count.
  ora_tab <- tab_body(html, "ora-plot", "gsea-plot")
  expect_match(ora_tab, "Each bubble is a pathway")
  expect_match(ora_tab, "One pathway reached nominal p &lt; 0.05 in Mummichog ORA",
               fixed = TRUE)
  gsea_tab <- tab_body(html, "gsea-plot", "ora-evidence")
  expect_match(gsea_tab, "Mummichog GSEA over the full ranked EmpiricalCompound list")
  expect_match(gsea_tab, "x = NES", fixed = TRUE)
  expect_match(gsea_tab, "-log10(raw GSEA p-value)", fixed = TRUE)
  expect_match(gsea_tab, "One pathway reached nominal p &lt; 0.05 in Mummichog GSEA; 1 remained significant after BH correction",
               fixed = TRUE)
  expect_false(grepl("Each bubble is a pathway", gsea_tab, fixed = TRUE))

  # ORA Evidence: Summary pathways only, Pathway -> EC -> features.
  ev_tab <- tab_body(html, "ora-evidence", "advanced-downloads")
  expect_match(ev_tab, "pathway-matching candidate", fixed = TRUE)
  expect_match(ev_tab, "<details>")
  expect_match(ev_tab, "E196 — Match", fixed = TRUE)
  expect_match(ev_tab, "Mummichog pathway candidate", fixed = TRUE)
  expect_match(ev_tab, "feat_1")
  expect_false(grepl("E2 — Match", ev_tab, fixed = TRUE))

  # Advanced keeps every full table, and names the exports that were written.
  expect_match(html, "`mummichog_gsea_table`|<code>mummichog_gsea_table</code>")
  expect_match(html, "<code>mummichog_evidence_features</code>", fixed = TRUE)
  expect_match(html, "Full Mummichog ORA table", fixed = TRUE)
  expect_match(html, "Full Mummichog GSEA table", fixed = TRUE)
  expect_match(html, "ORA evidence summary (all pathways)", fixed = TRUE)
  expect_match(html, "ORA feature-level evidence", fixed = TRUE)

  # Methodology: both analyses named, NES described conservatively.
  expect_match(html, "complete ranked EC list without a significance cutoff")
  expect_match(html, "A feature counts as significant at", fixed = TRUE)
  # The default method: standard fgsea, named as such, with its own NES note
  # and its tie statistics. It is not described as MetaboAnalyst's GSEA.
  expect_match(html, "fgsea::fgsea, adaptive multilevel", fixed = TRUE)
  expect_false(grepl("fgseaSimple", html, fixed = TRUE))
  # How the p-values were estimated is read from the result's own settings,
  # with fgsea's error estimate; no fixed permutation count is claimed.
  expect_match(html, "adaptive multilevel p-values, nPermSimple = 10000",
               fixed = TRUE)
  expect_false(grepl("gseaParam = 1, 100 permutations", html, fixed = TRUE))
  expect_match(html, "is at most 0.12 for these pathways", fixed = TRUE)
  expect_match(html, "1 pathway(s) with a p-value have no error estimate",
               fixed = TRUE)
  expect_match(html, "concentrated among the highest-scoring ECs", fixed = TRUE)
  expect_match(html, "not a per-metabolite direction of change", fixed = TRUE)
  expect_match(html, "6 of the 24 ranked EmpiricalCompounds (25.0%)", fixed = TRUE)
  # (asserted without its apostrophe: pandoc typesets quotes)
  expect_match(html, "enrichment score depends on that order", fixed = TRUE)
  expect_match(html, "permutations are drawn over ECs", fixed = TRUE)
  expect_false(grepl("retained to reproduce the pinned MetaboAnalystR result",
                     html, fixed = TRUE))
  expect_false(grepl("legacy MetaboAnalyst-compatible", html, fixed = TRUE))
  expect_false(grepl("have no GSEA p-value", html, fixed = TRUE))
  expect_false(grepl("toward one end", html, fixed = TRUE))

  # Provenance, in the collapsed panel: the GSEA method that ran, fgsea and
  # its version. (The engine's ORA itself is pinned to a MetaboAnalystR
  # commit, which the same panel names.)
  expect_match(html, "Parameters and reproducibility", fixed = TRUE)
  expect_match(html, "fgsea 1.36.2", fixed = TRUE)
})

test_that("a legacy-method GSEA is named as legacy, with its defects, in visible text", {
  skip_unless_renderable()

  html <- render_mummichog_section(
    render_fixture_sections(gsea_method = "metaboanalyst_legacy"),
    withr::local_tempdir())

  expect_match(html, "used the legacy MetaboAnalyst-compatible method", fixed = TRUE)
  expect_match(html, "known defects", fixed = TRUE)
  expect_match(html, "MetaboAnalystR/issues/381", fixed = TRUE)
  expect_match(html, "retained to reproduce the pinned MetaboAnalystR result",
               fixed = TRUE)
  expect_match(html, "should not be interpreted as biological up/down direction",
               fixed = TRUE)
  # The pinned upstream commit is the legacy method's provenance.
  expect_match(html, substr(.MMC_GSEA_REF_COMMIT, 1, 10), fixed = TRUE)
  # None of the default method's statements may appear for a legacy result.
  expect_false(grepl("concentrated among the highest-scoring ECs", html, fixed = TRUE))
  expect_false(grepl("ranked EmpiricalCompounds share", html, fixed = TRUE))
  expect_false(grepl("permutations are drawn over ECs", html, fixed = TRUE))
  # Its p-values come from its own fixed number of permutations, and it has
  # no fgsea error estimate.
  expect_match(html, "100 permutations, minimum set size", fixed = TRUE)
  expect_false(grepl("adaptive multilevel", html, fixed = TRUE))
  expect_false(grepl("P-value precision", html, fixed = TRUE))
})

test_that("tie-sensitive pathways and missing GSEA p-values are stated where they occur", {
  skip_unless_renderable()

  html <- render_mummichog_section(
    render_fixture_sections(tie_sensitive = "Glycolysis", n_p_unavailable = 1L),
    withr::local_tempdir())

  expect_match(html, "The enrichment score of 1 tested pathway(s) can depend on that order",
               fixed = TRUE)
  expect_match(html, "Pathways whose enrichment score can depend on the order of tied ECs (1):",
               fixed = TRUE)
  expect_match(html, "1 tested pathway(s) have no GSEA p-value", fixed = TRUE)
  expect_match(html, "they are not untested pathways", fixed = TRUE)
  # For a multilevel result the adjusted value is fgsea's own, and no family
  # size is claimed that fgsea may not have used.
  expect_match(html, "1 of the 2 tested pathways have no p-value and no adjusted value",
               fixed = TRUE)
  expect_false(grepl("adjustment over the 1 tested pathways", html, fixed = TRUE))
})

test_that("every EC's feature table shows annotation and agreement, not only Mixed ECs", {
  skip_unless_renderable()

  # The HTML of one EC's drill-down block: from its summary line to its end.
  ec_block <- function(html, summary_text) {
    at <- regexpr(summary_text, html, fixed = TRUE)
    expect_true(at > 0, label = summary_text)
    rest <- substr(html, at, nchar(html))
    substr(rest, 1L, regexpr("</details>", rest, fixed = TRUE))
  }

  # Synthetic sections: E196 is Match, E3 is Conflict.
  html <- render_mummichog_section(render_fixture_sections(), withr::local_tempdir())
  ev_tab <- tab_body(html, "ora-evidence", "advanced-downloads")
  # Column checks read the table widget only: the candidate block above the
  # table prints "Annotation confidence" itself.
  for (ec in c("E196 — Match", "E3 — Conflict")) {
    tbl <- tab_table_data(ec_block(ev_tab, ec))
    for (col in c("Original annotation", "Annotation confidence", "Agreement")) {
      expect_match(tbl, col, fixed = TRUE, label = paste(ec, col))
    }
  }
  # The Conflict EC's single feature carries its own annotation and verdict.
  e3 <- ec_block(ev_tab, "E3 — Conflict")
  e3_tbl <- tab_table_data(e3)
  expect_match(e3_tbl, "feat_4", fixed = TRUE)
  expect_match(e3_tbl, "D-Glucose", fixed = TRUE)
  expect_match(e3_tbl, "Conflict", fixed = TRUE)
  # The candidate block stays above the table.
  expect_lt(regexpr("Mummichog pathway candidate", e3, fixed = TRUE)[[1]],
            regexpr("feat_4", e3, fixed = TRUE)[[1]])

  # MetaboAnalyst-compatible engine: EC0003 (Conflict) and EC0002 (Match).
  # The fixture declares no confidence, so that column is left out everywhere.
  ma <- render_mummichog_section(render_ma_sections(), withr::local_tempdir(),
                                 MA_RENDER_CFG)
  ma_ev <- tab_body(ma, "ora-evidence", "gsea-evidence")
  for (ec in c("EC0003 — Conflict", "EC0002 — Match", "EC0001 — Mixed")) {
    tbl <- tab_table_data(ec_block(ma_ev, ec))
    expect_match(tbl, "Original annotation", fixed = TRUE, label = ec)
    expect_match(tbl, "Agreement", fixed = TRUE, label = ec)
    expect_false(grepl("Annotation confidence", tbl, fixed = TRUE), label = ec)
  }
})

test_that("the mummichog section renders without GSEA or evidence", {
  skip_unless_renderable()

  html <- render_mummichog_section(
    render_fixture_sections(with_gsea = FALSE, with_evidence = FALSE),
    withr::local_tempdir())

  # ORA is unaffected by GSEA's absence.
  expect_match(html, 'id="ora-plot"', fixed = TRUE)
  expect_match(html, "Each bubble is a pathway")

  # The GSEA plot tab is rendered even with nothing to plot, and what it
  # carries is the explanation, NOT the ORA bubble wearing a GSEA heading.
  gsea_tab <- tab_body(html, "gsea-plot", "advanced-downloads")
  expect_match(gsea_tab, "No GSEA results for this contrast")
  expect_false(grepl("Each bubble is a pathway", gsea_tab, fixed = TRUE))
  expect_false(grepl("x = NES", gsea_tab, fixed = TRUE))
  expect_match(gsea_tab, "ORA plot")

  # The Summary falls back to ORA and says GSEA did not run.
  expect_match(tab_body(html, "summary", "ora-plot"), "Not run", fixed = TRUE)

  # Evidence is simply absent, and the methodology says why GSEA is.
  expect_false(grepl('id="ora-evidence"', html, fixed = TRUE))
  # Advanced names only exports that exist for this contrast.
  expect_match(html, "<code>mummichog_summary</code>", fixed = TRUE)
  expect_false(grepl("mummichog_gsea_table", html, fixed = TRUE))
  expect_false(grepl("mummichog_evidence_", html, fixed = TRUE))
  expect_match(html, "has no results in this report")
  # It must NOT assert a cause: a NULL GSEA result means either that the
  # analysis could not run or that it ran and found nothing.
  expect_match(html, "no pathway passed its size filter")
})

test_that("a GSEA-only pathway shows no ORA evidence as its support", {
  skip_unless_renderable()

  html <- render_mummichog_section(render_fixture_sections(gsea_only = TRUE),
                                   withr::local_tempdir())
  # In the Summary, labelled as a GSEA-only signal ...
  summary_tab <- tab_body(html, "summary", "ora-plot")
  expect_match(summary_tab, "Glycolysis", fixed = TRUE)
  expect_match(summary_tab, "GSEA-only signal", fixed = TRUE)
  # ... and absent from the default ORA Evidence view, though its evidence
  # row still exists under Advanced.
  ev_tab <- tab_body(html, "ora-evidence", "advanced-downloads")
  expect_match(ev_tab, "Fatty acid degradation", fixed = TRUE)
  expect_false(grepl("Glycolysis", ev_tab, fixed = TRUE))
})

test_that("a contrast with no nominal pathway says so above its ranked rows", {
  skip_unless_renderable()

  html <- render_mummichog_section(render_fixture_sections(nominal = FALSE),
                                   withr::local_tempdir())
  # Pandoc escapes "<" in prose, so the message is matched in its HTML form.
  summary_tab <- tab_body(html, "summary", "ora-plot")
  expect_match(summary_tab,
               "No Mummichog pathway reached nominal p &lt; 0.05 in ORA or GSEA for this contrast.",
               fixed = TRUE)
  expect_match(summary_tab, "not significant results", fixed = TRUE)
  # The ranked rows are still listed, none as a candidate.
  summary_rows <- tab_table_data(summary_tab)
  expect_match(summary_tab, "Fatty acid degradation", fixed = TRUE)
  expect_match(summary_rows, "No nominal Mummichog signal", fixed = TRUE)
  expect_false(grepl("Mummichog-only candidate", summary_rows, fixed = TRUE))
  expect_match(tab_body(html, "ora-evidence", "advanced-downloads"),
               "No Summary pathway has a nominal ORA result with ORA-derived evidence",
               fixed = TRUE)
})

test_that("a contrast without GSEA says so when another contrast has it", {
  skip_unless_renderable()

  # Mixed outcome: the methodology block takes the has_gsea branch and promises
  # two analyses per contrast, so a contrast that returned NULL must say why
  # rather than just missing a tab.
  secs <- render_fixture_sections()
  absent <- render_fixture_sections(with_gsea = FALSE, with_evidence = FALSE)[[1]]
  absent$slug <- "XX_vs_YY"
  secs[["XX_vs_YY"]] <- absent

  html <- render_mummichog_section(secs, withr::local_tempdir())

  # The contrast that has it still renders its real GSEA section ...
  expect_match(html, "Mummichog GSEA over the full ranked EmpiricalCompound list")
  # ... and the one that does not is explained, without asserting a cause it
  # cannot know.
  expect_match(html, "No GSEA results for this contrast")
  expect_match(html, "no pathway passed its size filter")
})

# ---- MetaboAnalyst-compatible engine: ORA Evidence ---------------------------
# (render_ma_sections() and MA_RENDER_CFG are defined with the helpers above.)

test_that("an MA section renders its restored ORA Evidence", {
  skip_unless_renderable()

  html <- render_mummichog_section(render_ma_sections(), withr::local_tempdir(),
                                   MA_RENDER_CFG)
  tabs <- c("summary", "ora-plot", "gsea-plot", "ora-evidence", "gsea-evidence",
            "advanced-downloads")
  at <- vapply(tabs, function(id) anchor_at(html, id), integer(1))
  expect_false(anyNA(at), info = paste(tabs[is.na(at)], collapse = ", "))
  expect_true(all(diff(at) > 0))

  # The Summary shows the reader-facing overview: raw FET and Holm kept apart,
  # overlap ECs and the features in them as their own columns.
  summary_tab <- tab_body(html, "summary", "ora-plot")
  expect_match(summary_tab, "Features in overlap ECs", fixed = TRUE)
  expect_match(summary_tab, "FET p = 0.01", fixed = TRUE)
  expect_match(summary_tab, "Holm = 0.02", fixed = TRUE)
  expect_false(grepl("Confirms identified signal", summary_tab, fixed = TRUE))
  expect_match(summary_tab, "class=\"mmc-info\"", fixed = TRUE)
  ev_tab <- tab_body(html, "ora-evidence", "gsea-evidence")
  expect_match(ev_tab, "Glycolysis", fixed = TRUE)
  expect_match(ev_tab, "EC0001 — Mixed", fixed = TRUE)
  # The engine's own columns reach the drill-down table.
  expect_match(ev_tab, "Matched via pathway candidate", fixed = TRUE)
  expect_match(ev_tab, "Polarity", fixed = TRUE)
  expect_false(grepl("could not be built", ev_tab, fixed = TRUE))
  expect_match(html, "<code>mummichog_evidence_features</code>", fixed = TRUE)

  # Methodology: the engine's own evidence rules, and no claim it has none.
  expect_false(grepl("Not produced by this engine", html, fixed = TRUE))
  expect_match(html, "that feature itself matched", fixed = TRUE)
  expect_match(ev_tab, "the feature matched no pathway candidate itself", fixed = TRUE)
  expect_match(html, "Feature statistic (MetaboAnalyst input)", fixed = TRUE)
  expect_false(grepl("Feature log2FC (mummichog input)", html, fixed = TRUE))
})

test_that("the input line, table and methodology state the run's counts and cutoff", {
  skip_unless_renderable()

  # The run recorded p <= 0.01 while the config now says 0.05: every stated
  # cutoff must be the recorded one. Counts are the fixture's run record:
  # 6 DE features, 5 retained, 4 ORA-significant.
  fx <- ma_evidence_fixture(run_p_cutoff = 0.01)
  secs <- suppressWarnings(suppressMessages(build_mummichog_report_sections(
    list(HL_vs_LL = fx$pathways), fx$config, files = fx$files,
    row_data = fx$row_data, de_res = fx$de_res, model = fx$model)))
  html <- render_mummichog_section(secs, withr::local_tempdir(), MA_RENDER_CFG)

  summary_tab <- tab_body(html, "summary", "ora-plot")
  expect_match(summary_tab, "5 features retained for Mummichog analysis (out of 6 DE features, after input filtering)", fixed = TRUE)
  expect_match(summary_tab, "Of these, 4 have raw DE p ≤ 0.01 and form the ORA significant feature list", fixed = TRUE)
  expect_match(summary_tab, "GSEA does not use this cutoff; it ranks empirical compounds", fixed = TRUE)

  meth <- substr(html, anchor_at(html, "methodology"), anchor_at(html, "hl-vs-ll"))
  # Table headers and cells live in the widget's JSON, where "≤" may be
  # written as the escape \u2264.
  meth_tables <- tab_table_data(meth)
  le <- "(≤|\\\\u2264)"
  expect_match(meth_tables, "Features retained for Mummichog analysis", fixed = TRUE)
  expect_match(meth_tables, paste0("ORA significant features \\(raw DE p ", le, " cutoff\\)"))
  expect_match(meth_tables, "Significance rule", fixed = TRUE)
  expect_match(meth_tables, paste0("raw DE p ", le, " 0\\.01"))
  expect_false(grepl("Eligible input features|Significant input features", html))
  # The input panel, in words a biologist can follow.
  expect_match(meth, "features retained for Mummichog analysis", fixed = TRUE)
  expect_match(meth, "at or below the configured cutoff (p ≤ 0.01)", fixed = TRUE)
  expect_match(meth, "includes significant features that match no compound", fixed = TRUE)
  expect_match(meth, "drawn at random from all retained features", fixed = TRUE)
  expect_match(meth, "GSEA does not use this cutoff", fixed = TRUE)
  expect_match(meth, "raw DE p ≤ 0.01", fixed = TRUE)
  expect_false(grepl("raw DE p ≤ 0.05", meth, fixed = TRUE))
})

test_that("two MA contrasts render the Across contrasts tab first, with caveats", {
  skip_unless_renderable()

  secs <- ma_two_contrast_sections()$sections
  html <- render_mummichog_section(secs, withr::local_tempdir(), MA_RENDER_CFG)
  # Methodology, then Across contrasts, then the contrast tabs.
  at <- vapply(c("methodology", "across-contrasts", "hl-vs-ll", "ll-vs-dd"),
               function(id) anchor_at(html, id), integer(1))
  expect_false(anyNA(at), info = paste(names(at)[is.na(at)], collapse = ", "))
  expect_true(all(diff(at) > 0))
  across_tab <- tab_body(html, "across-contrasts", "hl-vs-ll")
  expect_match(across_tab, "Recurring is not replicating", fixed = TRUE)
  expect_match(across_tab, "<strong>GSEA Evidence</strong> for a GSEA signal", fixed = TRUE)
  expect_match(across_tab, "Glycolysis", fixed = TRUE)          # nominal in both
  # Listed through adjusted significance in one contrast only.
  expect_match(across_tab, "TCA cycle", fixed = TRUE)           # GSEA FDR in HL_vs_LL
  expect_match(across_tab, "Pyruvate metabolism", fixed = TRUE) # ORA Holm in LL_vs_DD
  expect_match(across_tab, "<strong>adjusted significance in at least one</strong>",
               fixed = TRUE)
  expect_match(across_tab, "ORA Holm", fixed = TRUE)

  # Methodology: essential caveats visible, detail in ⓘ panels.
  meth <- tab_body(html, "methodology", "across-contrasts")
  expect_match(meth, "not only the features passing the overall DE selection", fixed = TRUE)
  expect_match(meth, "raw DE p ≤ 0.05", fixed = TRUE)
  expect_match(meth, "pathways in the ORA table only", fixed = TRUE)
  expect_match(meth, "Counts are not additive", fixed = TRUE)
  expect_match(meth, "What entered Mummichog, per contrast", fixed = TRUE)
  expect_identical(lengths(regmatches(meth, gregexpr("class=\"mmc-info\"", meth, fixed = TRUE))), 5L)
  expect_match(meth, "Holm, not Benjamini", fixed = TRUE)
  expect_match(meth, "analysed jointly", fixed = TRUE)

  # The GSEA-only pathway with no significant EC is never "Not tested".
  # Asserted on the tables' data, not the legend prose (which names both).
  hl_rows <- tab_table_data(tab_body(html, "hl-vs-ll", "ll-vs-dd"))
  expect_match(hl_rows, "No significant EC overlap", fixed = TRUE)
  expect_match(hl_rows, "GSEA-only signal: no ORA evidence shown", fixed = TRUE)
  expect_false(grepl("\"Not tested\"", hl_rows, fixed = TRUE))
})

test_that("the report names the workbook only when the file is beside it", {
  skip_unless_renderable()

  # Where the exports target writes it, relative to the report's directory.
  wb_rel <- file.path("metabolomics", "mummichog_pinned", .MMC_WORKBOOK_FILE)
  count <- function(html, x) lengths(regmatches(html, gregexpr(x, html, fixed = TRUE)))

  # Absent (e.g. only the report target was built): no reference at all.
  absent <- render_mummichog_section(ma_two_contrast_sections()$sections,
                                     withr::local_tempdir(), MA_RENDER_CFG)
  expect_identical(count(absent, .MMC_WORKBOOK_FILE), 0L)

  # Present: every reference appears -- Methodology, Across contrasts, each
  # contrast's Summary panel and Advanced tab -- and each says the file comes
  # from the exports step, never that this run produced it.
  dir <- withr::local_tempdir()
  dir.create(file.path(dir, dirname(wb_rel)), recursive = TRUE)
  file.create(file.path(dir, wb_rel))
  present <- render_mummichog_section(ma_two_contrast_sections()$sections, dir,
                                      MA_RENDER_CFG)
  n_refs <- count(present, wb_rel)
  expect_identical(n_refs, 6L)
  expect_identical(count(present, "exports step, not by this report"), n_refs)
  expect_match(tab_body(present, "across-contrasts", "hl-vs-ll"), wb_rel, fixed = TRUE)
  expect_match(tab_body(present, "methodology", "across-contrasts"), wb_rel, fixed = TRUE)
  expect_false(grepl("is also in one workbook", present, fixed = TRUE))
})

test_that("an MA section with no matched DE table explains its empty log2FC", {
  skip_unless_renderable()

  de <- ma_evidence_fixture()$de
  secs <- render_ma_sections(de_res = list(de_tables = list(A_vs_B = de, C_vs_D = de)))
  html <- render_mummichog_section(secs, withr::local_tempdir(), MA_RENDER_CFG)
  ev_tab <- tab_body(html, "ora-evidence", "gsea-evidence")
  expect_match(ev_tab, "Feature log2FC (DE) is incomplete for this contrast", fixed = TRUE)
  expect_match(ev_tab, "could be matched to contrast", fixed = TRUE)
  # Said again where the full feature table sits.
  adv <- substr(html, anchor_at(html, "advanced-downloads"), nchar(html))
  expect_match(adv, "Feature log2FC (DE) is incomplete for this contrast", fixed = TRUE)
})

test_that("an MA section with complete log2FC shows no incompleteness note", {
  skip_unless_renderable()

  html <- render_mummichog_section(render_ma_sections(), withr::local_tempdir(),
                                   MA_RENDER_CFG)
  expect_false(grepl("is incomplete for this contrast", html, fixed = TRUE))
})

test_that("an MA section whose evidence was refused keeps the tab and says why", {
  skip_unless_renderable()

  secs <- render_ma_sections(model_sha = strrep("b", 64))
  expect_null(secs[["HL_vs_LL"]]$evidence)
  html <- render_mummichog_section(secs, withr::local_tempdir(), MA_RENDER_CFG)

  ev_tab <- tab_body(html, "ora-evidence", "gsea-evidence")
  expect_match(ev_tab, "ORA evidence could not be built for this contrast",
               fixed = TRUE)
  expect_match(ev_tab, "not the model this contrast was analysed with", fixed = TRUE)
  expect_match(ev_tab, "ORA and GSEA results above are unaffected", fixed = TRUE)
  expect_match(tab_body(html, "summary", "ora-plot"),
               "ORA evidence is not available for this contrast", fixed = TRUE)
  # ORA and GSEA still render.
  expect_match(html, "Each bubble is a pathway")
  expect_match(html, "x = NES", fixed = TRUE)
  expect_false(grepl("mummichog_evidence_", html, fixed = TRUE))
})

test_that("the mummichog section renders with no results at all", {
  skip_unless_renderable()

  html <- render_mummichog_section(list(), withr::local_tempdir())
  expect_true(nzchar(html))
  expect_false(grepl('id="summary"', html, fixed = TRUE))
  expect_false(grepl('id="gsea-plot"', html, fixed = TRUE))
  expect_false(grepl('id="ora-plot"', html, fixed = TRUE))
  expect_false(grepl('id="ora-evidence"', html, fixed = TRUE))
  expect_false(grepl('id="gsea-evidence"', html, fixed = TRUE))
})


# ---- mixed polarity (ionization_mode: mixed) ----------------------------------

test_that("a mixed run renders one tab per contrast and describes the joint analysis", {
  skip_unless_renderable()

  # The fixture's run record says ionization_mode: mixed.
  html <- render_mummichog_section(render_ma_sections(), withr::local_tempdir(),
                                   MA_RENDER_CFG)
  expect_match(html, "Mixed-polarity data, analysed jointly", fixed = TRUE)
  expect_match(html, "Reference Ion", fixed = TRUE)
  # One analysis per contrast: no per-polarity tabs or their wording.
  expect_false(grepl("positive ions", html, fixed = TRUE))
  expect_false(grepl("This tab covers", html, fixed = TRUE))
  expect_false(grepl("never combined across polarities", html, fixed = TRUE))
})

test_that("a single-polarity run renders no mixed-polarity text", {
  skip_unless_renderable()

  html <- render_mummichog_section(render_fixture_sections(with_gsea = FALSE,
                                                           with_evidence = FALSE),
                                   withr::local_tempdir())
  expect_false(grepl("Mixed-polarity data", html, fixed = TRUE))
  expect_false(grepl("This tab covers", html, fixed = TRUE))
})


# ---- MetaboAnalyst-compatible engine: GSEA Evidence --------------------------------
# render_ma_sections() builds real GSEA Evidence from ma_evidence_fixture():
# Glycolysis (GSEA p 0.03, ES 0.7; leading edge EC0001 and EC0002, not EC0003)
# is nominal, Pyruvate metabolism (p 0.6) is not.

# The section's GSEA Evidence with one pathway's summary row edited.
edit_gev_row <- function(secs, pathway, ...) {
  gev <- secs[["HL_vs_LL"]]$gsea_evidence
  at <- gev$pathway_summary$Pathway == pathway
  vals <- list(...)
  for (cl in names(vals)) gev$pathway_summary[[cl]][at] <- vals[[cl]]
  secs[["HL_vs_LL"]]$gsea_evidence <- gev
  secs
}

test_that("an MA section renders its GSEA Evidence after the ORA Evidence", {
  skip_unless_renderable()

  html <- render_mummichog_section(render_ma_sections(), withr::local_tempdir(),
                                   MA_RENDER_CFG)
  tabs <- c("ora-evidence", "gsea-evidence", "advanced-downloads")
  at <- vapply(tabs, function(id) anchor_at(html, id), integer(1))
  expect_false(anyNA(at))
  expect_true(all(diff(at) > 0))
  g <- tab_body(html, "gsea-evidence", "advanced-downloads")
  # Nominal pathways only.
  expect_match(g, "Glycolysis", fixed = TRUE)
  expect_false(grepl("Pyruvate metabolism", g, fixed = TRUE))
  # The three facts, named, and the leading edge set apart from the other members.
  expect_match(g, "Three facts are kept apart", fixed = TRUE)
  # Six significant digits are a display convention; the flag is authoritative.
  expect_match(g, "This is a display convention: two different values can look the same",
               fixed = TRUE)
  expect_match(g, "Leading-edge ECs", fixed = TRUE)
  expect_match(g, "Other ranked ECs of the pathway (outside the leading edge)", fixed = TRUE)
  # Leading edge first, by EC score descending for a positive enrichment.
  pos <- function(x) regexpr(x, g, fixed = TRUE)[[1]]
  e1 <- pos("EC0001 — <strong>leading edge</strong> · EC score 4")
  e2 <- pos("EC0002 — <strong>leading edge</strong> · EC score 3.2")
  e3 <- pos("EC0003 — ranked member, outside the leading edge · EC score 4")
  expect_true(all(c(e1, e2, e3) > 0))
  expect_true(e1 < e2 && e2 < e3)
  tbl <- tab_table_data(g)
  for (col in c("Feature statistic (MetaboAnalyst input)", "EC score",
                "In leading edge", "Determines EC score")) {
    expect_match(tbl, col, fixed = TRUE, label = col)
  }
  # The ORA Evidence tab shows none of it.
  ora <- tab_body(html, "ora-evidence", "gsea-evidence")
  expect_false(grepl("Determines EC score", ora, fixed = TRUE))
  # The Summary points to it.
  expect_match(tab_table_data(tab_body(html, "summary", "ora-plot")),
               "See GSEA Evidence", fixed = TRUE)
  # Advanced: every tested pathway, and only the exports produced.
  adv <- substr(html, anchor_at(html, "advanced-downloads"), nchar(html))
  expect_match(adv, "GSEA Evidence: pathways (every tested pathway)", fixed = TRUE)
  expect_match(adv, "GSEA Evidence: ranked EmpiricalCompounds (every tested pathway)",
               fixed = TRUE)
  expect_match(adv, "GSEA Evidence: features", fixed = TRUE)
  expect_match(adv, "Pyruvate metabolism", fixed = TRUE)
  expect_match(adv, "<code>mummichog_gsea_evidence_pathways</code>", fixed = TRUE)
  expect_match(adv, "<code>mummichog_gsea_evidence_features</code>", fixed = TRUE)
})

test_that("a negative enrichment lists its ECs by EC score ascending", {
  skip_unless_renderable()

  secs <- edit_gev_row(render_ma_sections(), "Glycolysis", ES = -0.7, NES = -1.6)
  html <- render_mummichog_section(secs, withr::local_tempdir(), MA_RENDER_CFG)
  g <- tab_body(html, "gsea-evidence", "advanced-downloads")
  pos <- function(x) regexpr(x, g, fixed = TRUE)[[1]]
  e1 <- pos("EC0001 — <strong>leading edge</strong>")
  e2 <- pos("EC0002 — <strong>leading edge</strong>")
  expect_true(e1 > 0 && e2 > 0)
  expect_true(e2 < e1)
})

test_that("the tab shows at most 25 nominal pathways and counts those without a p-value", {
  skip_unless_renderable()

  secs <- render_ma_sections()
  gev <- secs[["HL_vs_LL"]]$gsea_evidence
  one <- function(tbl) tbl[tbl$Pathway == "Glycolysis", , drop = FALSE]
  n <- 30
  pw <- sprintf("GPW %02d", seq_len(n))
  copy <- function(tbl) do.call(rbind, lapply(pw, function(p) {
    x <- one(tbl); x$Pathway <- rep(p, nrow(x)); x
  }))
  ps <- copy(gev$pathway_summary)
  ps[["GSEA raw p"]] <- seq(0.001, 0.03, length.out = n)
  ps[["GSEA raw p"]][n] <- NA
  ps[["GSEA p-value available"]][n] <- FALSE
  rownames(ps) <- NULL
  secs[["HL_vs_LL"]]$gsea_evidence <- list(pathway_summary = ps,
                                           ec_table = copy(gev$ec_table),
                                           feature_table = copy(gev$feature_table))
  html <- render_mummichog_section(secs, withr::local_tempdir(), MA_RENDER_CFG)
  g <- tab_body(html, "gsea-evidence", "advanced-downloads")
  expect_match(g, "Showing the 25 most significant of 29 nominal pathways.", fixed = TRUE)
  expect_match(g, "1 tested pathway(s) have no GSEA p-value", fixed = TRUE)
  expect_match(g, "<strong>GPW 25</strong>", fixed = TRUE)
  expect_false(grepl("<strong>GPW 26</strong>", g, fixed = TRUE))
  expect_false(grepl("<strong>GPW 30</strong>", g, fixed = TRUE))
  # Every tested pathway is under Advanced.
  adv <- substr(html, anchor_at(html, "advanced-downloads"), nchar(html))
  expect_match(adv, "GPW 30", fixed = TRUE)
})

test_that("tie-sensitive pathways and empty leading edges are flagged", {
  skip_unless_renderable()

  secs <- render_ma_sections()
  secs <- edit_gev_row(secs, "Glycolysis", "Leading edge tie-sensitive" = TRUE)
  # Pyruvate metabolism made nominal, with an empty leading edge.
  secs <- edit_gev_row(secs, "Pyruvate metabolism", "GSEA raw p" = 0.01,
                       "Leading-edge ECs" = 0, "Leading-edge features" = 0,
                       "Leading-edge feature-EC links" = 0,
                       "Score-determining leading-edge features" = 0)
  gev <- secs[["HL_vs_LL"]]$gsea_evidence
  pyr <- gev$ec_table$Pathway == "Pyruvate metabolism"
  gev$ec_table[["In leading edge"]][pyr] <- FALSE
  secs[["HL_vs_LL"]]$gsea_evidence <- gev
  html <- render_mummichog_section(secs, withr::local_tempdir(), MA_RENDER_CFG)
  g <- tab_body(html, "gsea-evidence", "advanced-downloads")
  block <- function(pathway) {
    at <- regexpr(sprintf("<strong>%s</strong>", pathway), g, fixed = TRUE)[[1]]
    expect_true(at > 0, label = pathway)
    rest <- substr(g, at, nchar(g))
    substr(rest, 1L, regexpr("</summary>", rest, fixed = TRUE))
  }
  expect_match(block("Glycolysis"), "Tie-sensitive", fixed = TRUE)
  expect_false(grepl("Empty leading edge", block("Glycolysis"), fixed = TRUE))
  expect_match(block("Pyruvate metabolism"), "Empty leading edge", fixed = TRUE)
  expect_false(grepl("Tie-sensitive", block("Pyruvate metabolism"), fixed = TRUE))
})

test_that("GSEA Evidence that was not built keeps its tab and says why", {
  skip_unless_renderable()

  # Results written before the EC score provenance existed.
  fx <- ma_evidence_fixture(provenance = FALSE)
  secs <- suppressWarnings(suppressMessages(build_mummichog_report_sections(
    list(HL_vs_LL = fx$pathways), fx$config, files = fx$files,
    row_data = fx$row_data, de_res = fx$de_res, model = fx$model)))
  html <- render_mummichog_section(secs, withr::local_tempdir(), MA_RENDER_CFG)
  g <- tab_body(html, "gsea-evidence", "advanced-downloads")
  expect_match(g, "GSEA Evidence was not built for this contrast", fixed = TRUE)
  expect_match(g, "Re-run the mummichog stage", fixed = TRUE)
  # The ORA Evidence is still there, and no GSEA Evidence export is named.
  expect_match(tab_body(html, "ora-evidence", "gsea-evidence"), "EC0001 — Mixed",
               fixed = TRUE)
  adv <- substr(html, anchor_at(html, "advanced-downloads"), nchar(html))
  expect_false(grepl("mummichog_gsea_evidence_pathways", adv, fixed = TRUE))
  expect_false(grepl("GSEA Evidence: features", adv, fixed = TRUE))
  expect_match(tab_table_data(tab_body(html, "summary", "ora-plot")),
               "Not available: GSEA Evidence not built", fixed = TRUE)

  # The legacy method: the reason, from the section.
  legacy <- render_ma_sections()
  legacy[["HL_vs_LL"]]$gsea_evidence <- NULL
  legacy[["HL_vs_LL"]]$gsea_evidence_note <- .mmc_gsea_evidence_legacy_note()
  html <- render_mummichog_section(legacy, withr::local_tempdir(), MA_RENDER_CFG)
  g <- tab_body(html, "gsea-evidence", "advanced-downloads")
  expect_match(g, "metaboanalyst_legacy", fixed = TRUE)
})
