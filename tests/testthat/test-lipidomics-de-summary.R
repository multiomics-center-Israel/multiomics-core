# tests/testthat/test-lipidomics-de-summary.R
#
# The significance rule of a lipidomics run and the counts the report shows.
# All data here is synthetic.
#
# What these protect:
#   - lipid_de_thresholds() is the one resolver of the `de` block, and returns
#     what run_lipidomics_de() resolved inline before it existed;
#   - lipid_de_counts() reads the pipeline's pass flags and compares nothing
#     itself, so the report's counts cannot differ from the result tables at a
#     boundary, under either p-value type, or because linearFC is rounded;
#   - the Executive Summary is static: nothing in it is tied to the
#     interactive cutoff panel;
#   - the tested count is per contrast and counts p-values, not table rows,
#     and the pipeline summary stores that count (#547);
#   - the Top DE heatmaps show exactly the flagged lipids
#     (lipid_de_heatmap_features()), ranked by the configured p-value type.

# A per-contrast DE table as the DE engines return it.
de_table <- function(logFC, p, padj) {
  data.frame(feature_id = paste0("F", seq_along(logFC)), logFC = logFC,
             AveExpr = 10, P.Value = p, adj.P.Val = padj, stringsAsFactors = FALSE)
}

# summary_df and de_tables, built the way run_lipidomics_de() builds them.
de_result <- function(de_tables, de_cfg = list()) {
  thr <- lipid_de_thresholds(de_cfg)
  list(de_tables = de_tables,
       summary_df = build_de_summary(de_tables, thr$p_cutoff, thr$log2fc_cutoff,
                                     use_adjusted_pval = thr$use_adjusted_p))
}

# up, down and total of a single-contrast result.
counts_of <- function(counts) {
  as.integer(unlist(counts$per_contrast[1, c("up", "down", "total")], use.names = FALSE))
}

lipid_report_rmd <- function() {
  readLines(testthat::test_path("..", "..", "R", "pipeline", "lipidomics", "templates",
                                "report_lipidomics.Rmd"), warn = FALSE)
}

# The lines of one named chunk of the report template.
template_chunk <- function(rmd, label) {
  start <- grep(paste0("^```\\{r ", label, "[,}]"), rmd)
  expect_length(start, 1)
  end <- start + which(grepl("^```\\s*$", rmd[(start + 1):length(rmd)]))[1]
  rmd[(start + 1):(end - 1)]
}

test_that("thresholds resolve as the DE step resolved them before", {
  # The inline code lipid_de_thresholds() replaced in run_lipidomics_de().
  legacy <- function(de_cfg) {
    padj_cutoff <- de_cfg$p_cutoff %||% 0.05
    if (!is.null(de_cfg$logfc_cutoff)) {
      log2fc_cut <- de_cfg$logfc_cutoff
    } else {
      log2fc_cut <- log2(de_cfg$linear_fc_cutoff %||% 1.5)
    }
    list(p = padj_cutoff, lfc = log2fc_cut, adj = de_uses_adjusted_p(de_cfg, "lipidomics"))
  }
  cases <- list(
    list(),
    list(p_cutoff = 0.01),
    list(linear_fc_cutoff = 2),
    list(logfc_cutoff = 0.8),
    list(logfc_cutoff = 0.8, linear_fc_cutoff = 4),
    list(logfc_cutoff = 0),
    list(use_adjusted_pval = FALSE),
    list(p_cutoff = 0.1, linear_fc_cutoff = 1, use_adjusted_pval = TRUE))
  for (de_cfg in cases) {
    thr <- lipid_de_thresholds(de_cfg)
    old <- legacy(de_cfg)
    expect_identical(thr$p_cutoff, old$p)
    expect_identical(thr$log2fc_cutoff, old$lfc)
    expect_identical(thr$use_adjusted_p, old$adj)
    expect_equal(thr$linear_fc_cutoff, 2^old$lfc)
  }
  expect_identical(lipid_de_thresholds(NULL), lipid_de_thresholds(list()))
})

test_that("the two fold-change keys resolve to one threshold", {
  # Defaults: adjusted p-value below 0.05, fold change of at least 1.5.
  def <- lipid_de_thresholds(list())
  expect_identical(def$p_cutoff, 0.05)
  expect_equal(def$log2fc_cutoff, log2(1.5))
  expect_true(def$use_adjusted_p)

  expect_equal(lipid_de_thresholds(list(linear_fc_cutoff = 2))$log2fc_cutoff, 1)
  expect_equal(lipid_de_thresholds(list(logfc_cutoff = 1))$linear_fc_cutoff, 2)
  # logfc_cutoff wins when both are set.
  expect_identical(lipid_de_thresholds(list(logfc_cutoff = 0.5, linear_fc_cutoff = 8))$log2fc_cutoff,
                   0.5)
})

test_that("the rule label names the p-value type and both forms of the cutoff", {
  adj <- lipid_de_rule_label(lipid_de_thresholds(list()))
  expect_identical(adj, paste("Benjamini-Hochberg adjusted p-value < 0.05 and",
                              "|log2 fold change| >= 0.585 (fold change >= 1.5)"))
  raw <- lipid_de_rule_label(
    lipid_de_thresholds(list(use_adjusted_pval = FALSE, p_cutoff = 0.01, logfc_cutoff = 1)),
    html = TRUE)
  expect_identical(raw, paste("raw p-value &lt; 0.01 and",
                              "|log2 fold change| &ge; 1 (fold change &ge; 2)"))
})

test_that("the DE step is the only reader of the threshold keys in the lipidomics layer", {
  root  <- testthat::test_path("..", "..", "R")
  files <- c(list.files(file.path(root, "domain", "lipidomics"), full.names = TRUE),
             list.files(file.path(root, "modules", "lipidomics"), full.names = TRUE),
             file.path(root, "pipeline", "lipidomics", "templates", "report_lipidomics.Rmd"))
  reads <- unlist(lapply(files, function(f) {
    hit <- grep("\\$(p_cutoff|linear_fc_cutoff|logfc_cutoff|use_adjusted_pval)\\b",
                readLines(f, warn = FALSE), value = TRUE)
    # Reading the resolver's own result is the point.
    hit <- hit[!grepl("(thr|thresholds|de_thr|de_thresholds|methods)\\$", hit)]
    if (length(hit)) paste(basename(f), trimws(hit), sep = ": ")
  }))
  resolver <- grepl("^03_differential\\.R: ", reads)
  expect_identical(reads[!resolver], character(0))
  expect_gt(sum(resolver), 0)
})

test_that("counts follow the pass flags at the exact boundaries (adjusted p)", {
  cut <- log2(1.5)
  tbl <- de_table(
    #        F1    F2     F3    F4          F5     F6    F7    F8
    logFC = c(1,   -1,    1,    cut,        0.5849, 1,   NA,   -cut),
    p     = c(.001, .001, .001, .001,       .001,  .001, .001, .001),
    padj  = c(.01,  .01,  .05,  .049999,    .01,   NA,   .01,  .01))
  # F3: adjusted p equal to the cutoff does not pass (strictly below).
  # F4, F8: |log2FC| equal to the cutoff passes (at least).
  # F5: just under the fold-change cutoff. Its linearFC rounds to 1.5, so a
  #     count rebuilt from the rounded column would wrongly include it.
  # F6, F7: a missing p-value or fold change never passes.
  res <- de_result(list(A_vs_B = tbl))
  expect_identical(signif(2^0.5849, 3), 1.5)
  expect_identical(res$summary_df$pass.A_vs_B, c(1L, 1L, 0L, 1L, 0L, 0L, NA, 1L))

  counts <- lipid_de_counts(res)
  expect_identical(counts$per_contrast$contrast, "A_vs_B")
  expect_identical(as.integer(counts$per_contrast$up), 2L)     # F1, F4
  expect_identical(as.integer(counts$per_contrast$down), 2L)   # F2, F8
  expect_identical(as.integer(counts$per_contrast$total), 4L)
  expect_identical(counts$n_unique, 4L)
  # Every feature has a p-value here, so every one was tested.
  expect_identical(counts$per_contrast$tested, 8L)
  expect_null(counts$n_tested)
  # The counts are the flags, nothing else.
  expect_identical(as.integer(counts$per_contrast$total),
                   sum(res$summary_df$pass.A_vs_B == 1, na.rm = TRUE))
  expect_identical(counts$n_unique, sum(res$summary_df$pass_any_contrast == 1, na.rm = TRUE))
})

test_that("counts follow the configured p-value type", {
  tbl <- de_table(logFC = c(2, -2, 2, 2),
                  p     = c(.001, .04, .05, .2),
                  padj  = c(.01,  .2,  .2,  .2))
  # Adjusted: only F1. Raw: F1 and F2; F3 sits on the cutoff and does not pass.
  adjusted <- lipid_de_counts(de_result(list(A_vs_B = tbl)))
  expect_identical(adjusted$n_unique, 1L)
  expect_identical(counts_of(adjusted), c(1L, 0L, 1L))

  raw <- lipid_de_counts(de_result(list(A_vs_B = tbl), list(use_adjusted_pval = FALSE)))
  expect_identical(raw$n_unique, 2L)
  expect_identical(counts_of(raw), c(1L, 1L, 2L))
})

test_that("counts follow either fold-change key", {
  tbl <- de_table(logFC = c(0.7, 1.2, -2.5), p = rep(.001, 3), padj = rep(.01, 3))
  n <- function(de_cfg) lipid_de_counts(de_result(list(A_vs_B = tbl), de_cfg))$n_unique
  expect_identical(n(list()), 3L)                       # default: log2(1.5)
  expect_identical(n(list(linear_fc_cutoff = 2)), 2L)   # |log2FC| >= 1
  expect_identical(n(list(logfc_cutoff = 2)), 1L)
  expect_identical(n(list(logfc_cutoff = 2, linear_fc_cutoff = 1.1)), 1L)
})

test_that("unique features and per-contrast counts are told apart", {
  # F1 passes in both contrasts, in opposite directions; F2 in the first only;
  # F3 in the second only; F4 in neither.
  first  <- de_table(logFC = c(2, 2, 0.1, 0.1),  p = rep(.001, 4), padj = c(.01, .01, .01, .9))
  second <- de_table(logFC = c(-2, 0.1, -2, 0.1), p = rep(.001, 4), padj = c(.01, .01, .01, .9))
  counts <- lipid_de_counts(de_result(list(A_vs_C = first, B_vs_C = second)))

  expect_identical(counts$per_contrast$contrast, c("A_vs_C", "B_vs_C"))
  expect_identical(as.integer(counts$per_contrast$up),    c(2L, 0L))
  expect_identical(as.integer(counts$per_contrast$down),  c(0L, 2L))
  expect_identical(as.integer(counts$per_contrast$total), c(2L, 2L))
  # Three features, not the four the per-contrast totals add up to.
  expect_identical(counts$n_unique, 3L)
  expect_lt(counts$n_unique, sum(counts$per_contrast$total))
})

test_that("direction is the sign of the signed linearFC, in the table and in the counts", {
  # A zero fold-change cutoff lets tiny fold changes be flagged. Their linearFC
  # rounds to +1 or -1, and a logFC rebuilt from that column is zero for all of
  # them: reading direction off the rebuilt logFC loses the sign.
  tbl <- de_table(logFC = c(0, 0.0003, -0.0003, 2, -2, 1),
                  p     = rep(.001, 6),
                  padj  = c(.01, .01, .01, .01, .01, .9))
  res <- de_result(list(A_vs_B = tbl), list(logfc_cutoff = 0))
  sdf <- res$summary_df
  expect_identical(sdf$pass.A_vs_B, c(1L, 1L, 1L, 1L, 1L, 0L))
  expect_identical(sdf$linearFC.A_vs_B[1:3], c(1, 1, -1))
  rebuilt <- extract_contrast_table(sdf, "A_vs_B")$logFC
  expect_true(all(rebuilt[1:3] == 0))

  # The convention: positive signed linearFC is Up, negative is Down; an exact
  # zero log fold change is stored as +1 and so is Up. Unflagged is NS.
  direction <- lipid_de_direction(sdf, "A_vs_B")
  expect_identical(direction, c("Up", "Up", "Down", "Up", "Down", "NS"))

  # The table's Direction column and the per-contrast counts cannot disagree.
  counts <- lipid_de_counts(res)
  expect_identical(counts_of(counts),
                   c(sum(direction == "Up"), sum(direction == "Down"), sum(direction != "NS")))
  expect_identical(counts_of(counts), c(3L, 2L, 5L))

  expect_error(lipid_de_direction(sdf, "no_such_contrast"), "no column")
})

test_that("direction never marks an unflagged or incomplete feature", {
  sdf <- data.frame(feature_id = paste0("F", 1:5),
                    linearFC.A_vs_B = c(4, -4, 4, NA, 4),
                    pass.A_vs_B = c(1L, 1L, 0L, 1L, NA))
  expect_identical(lipid_de_direction(sdf, "A_vs_B"), c("Up", "Down", "NS", "NS", "NS"))
})

test_that("the cutoff panel keeps its note unless a report gives its own", {
  shared <- "Adjusting the controls here only affects the interactive Volcano / MA plots and the live counts above."
  expect_match(cutoff_panel_html(1, 0.05), shared, fixed = TRUE)
  expect_match(cutoff_panel_html(1, 0.05, default_ptype = "pval"), shared, fixed = TRUE)

  own <- cutoff_panel_html(1, 0.05, note = "Only the plots of this section & the count here.")
  expect_no_match(own, "live counts above", fixed = TRUE)
  expect_match(own, "<p class=\"cp-note\">Only the plots of this section &amp; the count here.</p>",
               fixed = TRUE)
  # Nothing else of the panel depends on the note.
  strip_note <- function(html) sub("<p class=\"cp-note\">[^<]*</p>", "", html)
  expect_identical(strip_note(own), strip_note(cutoff_panel_html(1, 0.05)))
})

test_that("zero significant features is a count; DE not run is not", {
  none <- lipid_de_counts(de_result(list(
    A_vs_B = de_table(logFC = c(2, -2), p = c(.5, .6), padj = c(.9, .9)))))
  expect_type(none, "list")
  expect_identical(none$n_unique, 0L)
  expect_identical(counts_of(none), c(0L, 0L, 0L))
  expect_identical(none$per_contrast$tested, 2L)

  # What mod_lipidomics_de() returns when differential analysis is disabled.
  expect_null(lipid_de_counts(list(summary_df = NULL, method = NULL)))
  expect_null(lipid_de_counts(NULL))
})

test_that("the Executive Summary is static and decides nothing", {
  rmd  <- lipid_report_rmd()
  exec <- template_chunk(rmd, "executive-summary")
  code <- exec[!grepl("^\\s*#", exec)]

  # Not tied to the interactive cutoff panel: the panel rewrites every
  # cutoff_summary_span() it finds, wherever it sits.
  expect_false(any(grepl("cutoff_summary_span|cutoff-de-count|cutoff_register", code)))
  # No comparison of a p-value or a fold change; no pathway card.
  expect_false(any(grepl("P\\.Value|adj\\.P\\.Val|padj|logFC|linearFC|pvalue\\.", code)))
  expect_false(any(grepl("pathway", code, ignore.case = TRUE)))
  # It shows what lipid_de_counts() and lipid_de_thresholds() returned.
  expect_true(any(grepl("de_counts$n_unique", code, fixed = TRUE)))
  expect_true(any(grepl("de_rule", code, fixed = TRUE)))
  expect_true(any(grepl("is.null(de_counts)", code, fixed = TRUE)))

  # Nothing else in the template leaves a live summary span behind either.
  expect_false(any(grepl("cutoff_summary_span(", rmd, fixed = TRUE)))
})

test_that("the report takes its rule and its flags from the pipeline", {
  rmd <- lipid_report_rmd()
  # The cutoff panel opens on the configured p-value type.
  panel <- paste(template_chunk(rmd, "cutoff-panel"), collapse = " ")
  expect_match(panel, "default_ptype = if (de_thr$use_adjusted_p) \"padj\" else \"pval\"",
               fixed = TRUE)
  # Its note does not point at counts the static summary no longer has.
  expect_match(panel, "note = ", fixed = TRUE)
  expect_no_match(panel, "live counts above", fixed = TRUE)
  # The Direction column of the DE tables is lipid_de_direction(): the pass
  # flag and the sign of the signed linearFC, never a comparison made here.
  sections <- template_chunk(rmd, "de-sections")
  direction <- grep("ctr_tbl\\$Direction <-", sections, value = TRUE)
  expect_true(any(grepl("lipid_de_direction(de_res$summary_df, ctr_label)", direction, fixed = TRUE)))
  expect_false(any(grepl("ifelse|logFC|adj\\.P\\.Val|padj", direction)))
  # Methods states the resolved rule, not a fixed one.
  methods <- paste(c(template_chunk(rmd, "methods-text"), template_chunk(rmd, "methods-stats")),
                   collapse = " ")
  expect_match(methods, "de_rule", fixed = TRUE)
  expect_no_match(methods, "adjusted p-value <=|adjusted p <=|leq")
  expect_no_match(methods, "Reactome|v1\\.0")
})


# ---- tested lipids per contrast (#547) ---------------------------------------

test_that("a lipid without a p-value is not counted as tested", {
  counts <- lipid_de_counts(de_result(list(A_vs_B = de_table(
    logFC = c(2,   -2,   1,  1),
    p     = c(.001, .001, NA, .2),
    padj  = c(.01,  .01,  NA, .4)))))
  expect_identical(counts$per_contrast$tested, 3L)
  # The flags are unchanged: the untested lipid is never flagged.
  expect_identical(counts_of(counts), c(1L, 1L, 2L))
})

test_that("tested lipids are counted separately for each contrast", {
  counts <- lipid_de_counts(de_result(list(
    A_vs_C = de_table(logFC = c(2, 2, 2, 2), p = c(.001, NA, .001, .5),
                      padj = c(.01, NA, .01, .9)),
    B_vs_C = de_table(logFC = c(2, 2, 2, 2), p = c(NA, NA, .001, .5),
                      padj = c(NA, NA, .01, .9)),
    D_vs_C = de_table(logFC = c(2, 2, 2, 2), p = rep(NA_real_, 4),
                      padj = rep(NA_real_, 4)))))
  expect_identical(counts$per_contrast$contrast, c("A_vs_C", "B_vs_C", "D_vs_C"))
  expect_identical(counts$per_contrast$tested, c(3L, 2L, 0L))
  # Zero tested is a count, not "not run".
  expect_identical(as.integer(counts$per_contrast$total), c(2L, 1L, 0L))
})

test_that("zero significant lipids still report the lipids tested", {
  counts <- lipid_de_counts(de_result(list(A_vs_B = de_table(
    logFC = c(2, -2, 2), p = c(.5, NA, .6), padj = c(.9, NA, .9)))))
  expect_identical(counts$n_unique, 0L)
  expect_identical(counts_of(counts), c(0L, 0L, 0L))
  expect_identical(counts$per_contrast$tested, 2L)
})

test_that("the pipeline summary stores each contrast's own tested count", {
  config <- list(project = list(name = "synthetic"),
                 modes = list(lipidomics = list(de = list())))
  pre <- list(meta = data.frame(sample_type = c("A", "B", "C"), stringsAsFactors = FALSE))
  res <- de_result(list(
    A_vs_C = de_table(logFC = c(2, 2, 2), p = c(.001, NA, .5), padj = c(.01, NA, .9)),
    B_vs_C = de_table(logFC = c(2, 2, 2), p = c(.001, .001, .5), padj = c(.01, .01, .9))))
  stats <- suppressMessages(collect_lipid_pipeline_stats(config, pre, res, NULL, NULL))
  expect_true(stats$de$ran)
  expect_identical(stats$de$contrasts$A_vs_C$tested, 2L)
  expect_identical(stats$de$contrasts$B_vs_C$tested, 3L)

  # DE not run: no contrast and no tested count, rather than a zero.
  not_run <- suppressMessages(collect_lipid_pipeline_stats(
    config, pre, list(summary_df = NULL, method = NULL), NULL, NULL))
  expect_false(not_run$de$ran)
  expect_length(not_run$de$contrasts, 0)
})


# ---- Top DE heatmaps (#520) --------------------------------------------------

# The flagged lipids of a result, as the pipeline flagged them.
flagged_ids <- function(res) {
  sdf <- res$summary_df
  sdf$feature_id[sdf$pass_any_contrast == 1]
}

test_that("heatmap lipids follow the configured p-value type, in set and in order", {
  # Fold changes all pass; only the p-values decide.
  tables <- list(A_vs_B = de_table(
    logFC = c(1,    1,    -1,   1),
    p     = c(.001, .010, .002, .30),
    padj  = c(.200, .030, .040, .60)))

  adj <- de_result(tables)
  expect_identical(lipid_de_heatmap_features(adj$summary_df, use_adjusted_p = TRUE),
                   c("F2", "F3"))
  expect_setequal(lipid_de_heatmap_features(adj$summary_df, TRUE), flagged_ids(adj))

  raw <- de_result(tables, list(use_adjusted_pval = FALSE))
  expect_identical(lipid_de_heatmap_features(raw$summary_df, use_adjusted_p = FALSE),
                   c("F1", "F3", "F2"))
  expect_setequal(lipid_de_heatmap_features(raw$summary_df, FALSE), flagged_ids(raw))
})

test_that("heatmap lipids respect the fold-change cutoff and the strict p-value boundary", {
  res <- de_result(list(A_vs_B = de_table(
    #        F1: smallest p, fold change below the cutoff
    #               F2         F3: |logFC| exactly at the cutoff
    #                                      F4: padj exactly at the cutoff
    logFC = c(0.1,    -1,    log2(1.5), 2),
    p     = c(.00001, .005,  .01,       .02),
    padj  = c(.0001,  .020,  .03,       .05))))
  feats <- lipid_de_heatmap_features(res$summary_df, use_adjusted_p = TRUE)
  expect_identical(feats, c("F2", "F3"))
  expect_setequal(feats, flagged_ids(res))
})

test_that("heatmap lipids combine contrasts and rank by the contrasts that flagged them", {
  res <- de_result(list(
    A_vs_B = de_table(logFC = c(1,    0.1,   1,  1),
                      p     = c(.02,  .00005, .25, .005),
                      padj  = c(.04,  .0001,  .5,  .01)),
    C_vs_D = de_table(logFC = c(0.1,  1,     -1,   1),
                      p     = c(.0005, .015, .01,  .25),
                      padj  = c(.001,  .03,  .02,  .5))))
  feats <- lipid_de_heatmap_features(res$summary_df, use_adjusted_p = TRUE)
  # F1 and F2 have their smallest p-value in a contrast that did not flag
  # them; that p-value does not move them up.
  expect_identical(feats, c("F4", "F3", "F2", "F1"))
  expect_setequal(feats, flagged_ids(res))
})

test_that("zero flagged lipids give an empty heatmap selection, not an error", {
  res <- de_result(list(A_vs_B = de_table(logFC = c(2, -2), p = c(.01, .02), padj = c(.9, .9))))
  expect_identical(lipid_de_heatmap_features(res$summary_df, use_adjusted_p = TRUE), character(0))
  # The same lipids pass on raw p-values: the selection follows the flags.
  raw <- de_result(res$de_tables, list(use_adjusted_pval = FALSE))
  expect_identical(lipid_de_heatmap_features(raw$summary_df, use_adjusted_p = FALSE),
                   c("F1", "F2"))
  expect_error(lipid_de_heatmap_features(data.frame(feature_id = "F1"), TRUE),
               "pass_any_contrast")
})

test_that("the Top DE heatmaps take their lipids from the pass flags and say so", {
  rmd <- lipid_report_rmd()
  chunk <- template_chunk(rmd, "de-heatmaps")
  code  <- chunk[!grepl("^\\s*#", chunk)]
  expect_true(any(grepl("de_feats <- lipid_de_heatmap_features(de_res$summary_df, de_thr$use_adjusted_p)",
                        code, fixed = TRUE)))
  # No significance is decided in the report.
  expect_false(any(grepl("padj_cut_de|p_cutoff|log2_lfc_de|pvalue\\.|padj\\.", code)))
  # Titles and the zero case.
  expect_true(any(grepl("Top %d DE Lipids (z-score)", code, fixed = TRUE)))
  expect_true(any(grepl("All %d DE Lipids (z-score)", code, fixed = TRUE)))
  expect_true(any(grepl("No lipid was", code, fixed = TRUE)))

  # The section lead and the explanation box describe the flagged set.
  lead <- rmd[grep("^# Top DE Heatmaps", rmd) + 2]
  expect_match(lead, "flagged by differential analysis", fixed = TRUE)
  expect_no_match(lead, "at or below", fixed = TRUE)
  box_raw <- lipid_report_explanation("de_heatmaps",
    list(thresholds = lipid_de_thresholds(list(use_adjusted_pval = FALSE))))
  expect_match(box_raw, "flagged when its raw p-value", fixed = TRUE)
  expect_no_match(box_raw, "broader", fixed = TRUE)
  box_adj <- lipid_report_explanation("de_heatmaps", list(thresholds = lipid_de_thresholds(list())))
  expect_match(box_adj, "Benjamini-Hochberg adjusted p-value", fixed = TRUE)
})
