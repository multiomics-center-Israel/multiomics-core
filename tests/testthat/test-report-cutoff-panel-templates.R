# tests/testthat/test-report-cutoff-panel-templates.R
#
# The metabolomics and lipidomics reports and the interactive cutoff panel
# (#521). Their pass.<contrast> flag is only the configured cutoffs
# (build_de_summary(): p strictly below the cutoff, |log2FC| at least the
# cutoff), so the reports let the panel recompute calls instead of gating it
# with the flag, which froze the plots at the pipeline's call whatever the
# controls said. What these protect:
#   - no registration sends a passFlag, and each is built from the exact DE
#     table (cutoff_points_from_de_table()), not the rounded summary;
#   - the panel opens on the configured p-value type and uses p < cutoff;
#   - before any interaction the plots show the pipeline's own calls
#     (Direction from the pass flag), and the Executive Summary is static:
#     only the interactive plots and the count beside Reset follow the
#     controls.
# That build_de_summary() is strict at the p-value cutoff and inclusive at the
# fold-change cutoff is pinned in test-lipidomics-de-summary.R ("counts follow
# the pass flags at the exact boundaries"); the browser check in
# tests/browser/ shows the panel's default state reproduces those flags.

report_rmd <- function(omic) {
  file <- switch(omic,
                 metabolomics = "report_metabolomics.Rmd",
                 lipidomics   = "report_lipidomics.Rmd")
  readLines(testthat::test_path("..", "..", "R", "pipeline", omic, "templates", file),
            warn = FALSE)
}

# The lines of one named chunk of a report template, comments dropped.
chunk_code <- function(rmd, label) {
  start <- grep(paste0("^```\\{r ", label, "[,}]"), rmd)
  expect_length(start, 1)
  end <- start + which(grepl("^```\\s*$", rmd[(start + 1):length(rmd)]))[1]
  code <- rmd[(start + 1):(end - 1)]
  code[!grepl("^\\s*#", code)]
}

for (omic in c("metabolomics", "lipidomics")) {

  test_that(paste(omic, "registrations send no passFlag and use the exact DE table"), {
    rmd  <- report_rmd(omic)
    code <- rmd[!grepl("^\\s*#", rmd)]
    expect_false(any(grepl("passFlag", code)))

    sections <- paste(chunk_code(rmd, "de-sections"), collapse = "\n")
    # Two registrations (volcano, MA), each fed by the exact table.
    expect_identical(lengths(regmatches(sections, gregexpr("cutoff_register_plot(", sections,
                                                            fixed = TRUE))), 2L)
    expect_identical(lengths(regmatches(sections, gregexpr("cutoff_points_from_de_table(",
                                                            sections, fixed = TRUE))), 2L)
    expect_true(grepl("de_tbl_exact <- de_res$de_tables[[ctr_label]]", sections, fixed = TRUE))
    expect_identical(lengths(regmatches(sections, gregexpr(
      "exists(\"cutoff_register_plot\") && !is.null(de_tbl_exact)", sections, fixed = TRUE))), 2L)
    # The rounded summary statistics no longer reach the panel.
    expect_false(grepl("logFC = ctr_tbl$logFC", sections, fixed = TRUE))
  })

  test_that(paste(omic, "panel opens on the configured rule, with p < cutoff"), {
    panel <- paste(chunk_code(report_rmd(omic), "cutoff-panel"), collapse = " ")
    expect_match(panel, "p_strict = TRUE", fixed = TRUE)
    expect_match(panel, "default_ptype = if (", fixed = TRUE)
    # Its own note: the controls reach the plots of the section and the count
    # beside Reset, nothing that would say a feature cannot be added.
    expect_match(panel, "note = ", fixed = TRUE)
    expect_match(panel, "the count shown beside", fixed = TRUE)
    expect_no_match(panel, "live counts above|stays unflagged")
  })

  test_that(paste(omic, "report shows the pipeline's calls before any interaction"), {
    rmd <- report_rmd(omic)
    sections <- chunk_code(rmd, "de-sections")
    # The whole Direction statement, continuation lines included, up to the
    # line that turns it into a factor.
    first <- grep("ctr_tbl\\$Direction <-", sections)[1]
    last  <- grep("ctr_tbl\\$Direction <- factor", sections)[1]
    expect_false(is.na(first) || is.na(last))
    direction <- gsub("<-", "", paste(sections[first:(last - 1)], collapse = " "), fixed = TRUE)
    # From the pass flag, never a comparison made in the report.
    expect_no_match(direction, "ifelse|<=|>=|<|>|P\\.Value|adj\\.P\\.Val|padj_cut|logFC")
    expect_match(direction, "de_direction_from_pass\\(|lipid_de_direction\\(")
    # No live summary span anywhere: the panel would rewrite it.
    expect_false(any(grepl("cutoff_summary_span(", rmd, fixed = TRUE)))
  })
}

test_that("the metabolomics Executive Summary is static and decides nothing", {
  exec <- chunk_code(report_rmd("metabolomics"), "executive-summary")
  expect_false(any(grepl("cutoff_summary_span|cutoff-de-count|cutoff_register", exec)))
  # No comparison of a p-value or a fold change against a cutoff.
  expect_false(any(grepl("P\\.Value|adj\\.P\\.Val|logFC|p_cutoff|<=|>=", exec)))
  # The counts are the pipeline's flags, through the helper that writes
  # de_summary_counts.tsv, without the "any" row.
  expect_true(any(grepl("build_de_summary_counts_metabolomics(", exec, fixed = TRUE)))
  expect_true(any(grepl("setdiff(colnames(de_res$summary_df), \"pass_any_contrast\")", exec,
                        fixed = TRUE)))
})

test_that("the metabolomics Executive Summary counts are the pass flags", {
  # Synthetic contrast through the pipeline's own summary builder: boundary
  # cases a count rebuilt in the report used to get wrong.
  cut <- log2(1.5)
  tbl <- data.frame(
    feature_id = paste0("F", 1:6),
    #             F1     F2     F3     F4     F5      F6
    logFC     = c(1,     -1,    1,     cut,   0.5849, 2),
    AveExpr   = 10,
    P.Value   = c(0.001, 0.001, 0.001, 0.001, 0.001,  0.001),
    adj.P.Val = c(0.01,  0.01,  0.05,  0.01,  0.01,   NA),
    stringsAsFactors = FALSE)
  # F3: adjusted p on the cutoff does not pass; F4: |log2FC| on the cutoff
  # passes; F5: under the cutoff although its rounded linearFC is 1.5;
  # F6: no adjusted p-value.
  sdf <- build_de_summary(list(A_vs_B = tbl), 0.05, cut, use_adjusted_pval = TRUE)
  expect_identical(sdf$pass.A_vs_B, c(1L, 1L, 0L, 1L, 0L, 0L))

  counts <- build_de_summary_counts_metabolomics(
    sdf[setdiff(colnames(sdf), "pass_any_contrast")], "A_vs_B")
  expect_identical(counts$contrast, "A_vs_B")
  expect_identical(as.integer(unlist(counts[1, c("up", "down", "total")])), c(2L, 1L, 3L))

  # The Direction column the report shows agrees with the counts.
  dir <- de_direction_from_pass(sdf$pass.A_vs_B, sdf$linearFC.A_vs_B)
  expect_identical(dir, c("Up", "Down", "NS", "Up", "NS", "NS"))
})
