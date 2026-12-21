# tests/browser/make_cutoff_panel_fixture.R
#
# Writes the synthetic HTML pages that check_cutoff_panel.js drives in a
# headless browser. Every page is built with the pipeline's own functions:
# the panel and its registrations (R/core/17_cutoff_panel.R) and, for the
# expected calls, build_de_summary() and de_direction_from_pass(). No real
# data: the DE table below is made up to sit on and around the cutoffs.
#
# Usage, from the repository root:
#   Rscript tests/browser/make_cutoff_panel_fixture.R <out_dir>
#
# Plotly is replaced by a stub that records the traces the panel draws, so the
# pages need no network and the check reads the panel's calls directly.

args    <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else file.path(tempdir(), "cutoff-panel-fixture")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(x, y) if (is.null(x)) y else x
source(file.path("R", "core", "17_cutoff_panel.R"))
source(file.path("R", "core", "de_summary_counts.R"))
source(file.path("R", "domain", "metabolomics", "03_differential.R"))

P_CUT   <- 0.05
LFC_CUT <- log2(1.5)

# One contrast, one row per case the panel must get right.
de_table <- data.frame(
  feature_id = sprintf("F%02d", 1:12),
  logFC      = c(1, -1, 1, LFC_CUT, 0.5849, 2, 2, -2, 0.3, 3, NA, 0),
  AveExpr    = c(8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19),
  P.Value    = c(0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 0.03, 0.05, 0.0001, 0.0501, NA, 0.001),
  adj.P.Val  = c(0.01, 0.01, 0.05, 0.01, 0.01, NA, 0.2, 0.3, 0.001, 0.4, NA, 0.01),
  stringsAsFactors = FALSE
)
# F01/F02  clear up / down calls
# F03      adjusted p exactly on the cutoff: not significant (p < cutoff)
# F04      |log2FC| exactly log2(1.5): significant (|log2FC| >= cutoff)
# F05      just under the fold-change cutoff (its 3-digit linear FC is 1.5)
# F06      no adjusted p-value: never significant on the adjusted rule
# F07      significant on raw p only
# F08      raw p exactly on the cutoff: not significant
# F09      tiny fold change, tiny p: significant once the FC cutoff drops
# F10      significant only with a looser p cutoff
# F11      not tested (no statistics)
# F12      log fold change exactly 0: "Up" once the FC cutoff is 0, as the
#          pipeline stores it (signed linear FC +1)

# The pipeline's calls, by its own functions.
pipeline_calls <- function(use_adjusted) {
  sdf <- build_de_summary(list(A_vs_B = de_table), P_CUT, LFC_CUT,
                          use_adjusted_pval = use_adjusted)
  stats::setNames(as.list(de_direction_from_pass(sdf$pass.A_vs_B, sdf$linearFC.A_vs_B)),
                  sdf$feature_id)
}

plotly_stub <- paste(
  "window.Plotly = { react: function(el, traces, layout) {",
  "  el.data = traces; el.layout = layout;",
  "  el.__reactCalls = (el.__reactCalls || 0) + 1; } };",
  sep = "\n")

write_page <- function(file, panel, body, fixture) {
  html <- paste0(
    "<!DOCTYPE html>\n<html><head><meta charset=\"utf-8\"><title>", file, "</title>\n",
    "<script>\n", plotly_stub, "\n</script></head><body>\n",
    panel, "\n",
    "<script>window.__fixture = ", jsonlite::toJSON(fixture, auto_unbox = TRUE), ";</script>\n",
    body, "\n</body></html>\n")
  writeLines(html, file.path(out_dir, file))
}

points     <- cutoff_points_from_de_table(de_table)
points_avg <- cutoff_points_from_de_table(de_table, include_avg = TRUE)
note <- "Synthetic fixture: only the interactive plots and the count beside Reset follow the controls."

# Static parts of a report the controls must not touch.
static_parts <- paste(
  "<img id=\"static-volcano\" alt=\"static volcano\" src=\"data:image/gif;base64,R0lGODlhAQABAAAAACw=\">",
  "<ul id=\"exec-summary\"><li><strong>A_vs_B</strong>: 3 DE metabolites (2 up, 1 down)</li></ul>",
  "<div id=\"unregistered-plot\">not registered with the panel</div>",
  sep = "\n")

# 1. Metabolomics-style report, adjusted p configured. Plot divs wrap the
#    widget, as in report_metabolomics.Rmd.
write_page(
  "recompute_adjusted.html",
  cutoff_panel_html(LFC_CUT, P_CUT, default_ptype = "padj", note = note, p_strict = TRUE),
  paste(
    static_parts,
    "<div id=\"volcano_plot_AvsB\"><div class=\"js-plotly-plot\"></div></div>",
    cutoff_register_plot("volcano_plot_AvsB", points, "volcano", "Metabolite", "A_vs_B"),
    "<div id=\"ma_plot_AvsB\"><div class=\"js-plotly-plot\"></div></div>",
    cutoff_register_plot("ma_plot_AvsB", points_avg, "ma", "Metabolite", "A_vs_B"),
    sep = "\n"),
  list(expected_adj = pipeline_calls(TRUE), expected_raw = pipeline_calls(FALSE)))

# 2. Lipidomics-style report, raw p configured. The widget itself carries the id.
write_page(
  "recompute_raw.html",
  cutoff_panel_html(LFC_CUT, P_CUT, default_ptype = "pval", note = note, p_strict = TRUE),
  paste(
    "<div id=\"volcano_plot_A_vs_B\" class=\"js-plotly-plot\"></div>",
    cutoff_register_plot("volcano_plot_A_vs_B", points, "volcano", "Lipid", "A_vs_B"),
    sep = "\n"),
  list(expected_raw = pipeline_calls(FALSE)))

# 3. Proteomics-style consensus gate: the flag is a criterion the panel cannot
#    recompute, so it still gates every setting. Comparison p <= cutoff.
gate <- data.frame(
  name     = c("G1", "G2", "G3", "G4", "G5"),
  logFC    = c(2, 2, 2, 2, 2),
  pval     = c(0.001, 0.0001, 0.0001, 0.01, 0.01),
  adjPval  = c(0.01, 0.001, 0.001, 0.2, 0.05),
  passFlag = c(1, NA, 0, 1, 1),
  stringsAsFactors = FALSE)
write_page(
  "consensus_gate.html",
  cutoff_panel_html(LFC_CUT, P_CUT, default_ptype = "padj"),
  paste(
    "<div id=\"volcano_plot_gate\" class=\"js-plotly-plot\"></div>",
    cutoff_register_plot("volcano_plot_gate", gate, "volcano", "Protein", "A_vs_B"),
    sep = "\n"),
  list(note = "consensus gate"))

# 3b. Proteomics multiple imputation (consensus_gate = TRUE). The fold-change
#     cutoff was applied within each run, so a consensus call can show a
#     pooled log2FC under the cutoff (C1: log2(1.4)); Reset must still call it.
consensus <- data.frame(
  name     = c("C1", "C2", "C3", "C4"),
  logFC    = c(log2(1.4), -2, 2, 1),
  avgExpr  = c(20, 21, 22, 23),
  pval     = c(0.001, 0.005, 0.0001, 0.01),
  adjPval  = c(0.01, 0.02, 0.001, 0.05),
  passFlag = c(1, 1, NA, 1),
  stringsAsFactors = FALSE)
# C1  consensus call, pooled fold change under the cutoff
# C2  consensus call, down
# C3  failed the consensus: never significant, whatever the controls say
# C4  consensus call, adjusted p exactly on the cutoff (p <= cutoff here)
write_page(
  "consensus_reset.html",
  cutoff_panel_html(LFC_CUT, P_CUT, default_ptype = "padj", consensus_gate = TRUE),
  paste(
    "<div id=\"volcano_plot_cons\" class=\"js-plotly-plot\"></div>",
    cutoff_register_plot("volcano_plot_cons", consensus[, c("name", "logFC", "pval", "adjPval",
                                                           "passFlag")],
                         "volcano", "Protein", "A_vs_B"),
    "<div id=\"ma_plot_cons\" class=\"js-plotly-plot\"></div>",
    cutoff_register_plot("ma_plot_cons", consensus, "ma", "Protein", "A_vs_B"),
    sep = "\n"),
  list(expected = list(C1 = "Up", C2 = "Down", C3 = "NS", C4 = "Up")))

# 4. No adjusted p-values and a raw-p run: the adjusted option is disabled.
write_page(
  "no_adjusted.html",
  cutoff_panel_html(LFC_CUT, P_CUT, default_ptype = "pval", note = note, p_strict = TRUE),
  paste(
    "<div id=\"volcano_plot_noadj\" class=\"js-plotly-plot\"></div>",
    cutoff_register_plot("volcano_plot_noadj",
                         cutoff_points_from_de_table(de_table[, c("feature_id", "logFC", "P.Value")]),
                         "volcano", "Metabolite", "A_vs_B"),
    sep = "\n"),
  list(expected_raw = pipeline_calls(FALSE)))

# 5. An adjusted-p run on an imported table whose adjusted column is all
#    missing (load_precomputed_metabolomics_de() keeps such a column). The
#    pipeline flags nothing; the panel must open on, and Reset to, that result.
all_missing <- de_table
all_missing$adj.P.Val <- NA_real_
sdf_missing <- build_de_summary(list(A_vs_B = all_missing), P_CUT, LFC_CUT,
                                use_adjusted_pval = TRUE)
write_page(
  "adjusted_all_missing.html",
  cutoff_panel_html(LFC_CUT, P_CUT, default_ptype = "padj", note = note, p_strict = TRUE),
  paste(
    "<div id=\"volcano_plot_padjna\" class=\"js-plotly-plot\"></div>",
    cutoff_register_plot("volcano_plot_padjna", cutoff_points_from_de_table(all_missing),
                         "volcano", "Metabolite", "A_vs_B"),
    sep = "\n"),
  list(expected_adj = stats::setNames(
         as.list(de_direction_from_pass(sdf_missing$pass.A_vs_B, sdf_missing$linearFC.A_vs_B)),
         sdf_missing$feature_id),
       expected_raw = pipeline_calls(FALSE)))

message("Wrote the cutoff-panel fixture to ", normalizePath(out_dir))
