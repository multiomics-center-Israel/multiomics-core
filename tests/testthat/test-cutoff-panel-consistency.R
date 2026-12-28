# The interactive cutoff panel overwrites the up/down/total counts printed above
# the volcano tabs, so its client-side rule has to agree with the pipeline's own
# significance call. Two defects made it disagree by one feature:
#
#   1. p-values were serialised at jsonlite's default 4 decimals, so an adjusted
#      p of 0.05004524 reached the browser as 0.0500 and satisfied "<= 0.05".
#   2. classify() skipped its pass-flag gate when the flag was null. A null
#      element is a real NA from the pipeline and means "did not pass", not
#      "no flag supplied".
#
# Reproduced on a real run where the static table said 222 and the panel said 223.

test_that("p-values are serialised at full precision, not rounded to 4 decimals", {
    df <- data.frame(
        name     = c("Lrp1", "Ipo7", "Pfkm"),
        logFC    = c(-1.5705, -1.5410, 0.9900),
        pval     = c(0.0027485658957283657, 0.0104, 0.0011),
        adjPval  = c(0.05004524, 0.05029277, 0.04957949),
        passFlag = c(NA, NA, 1),
        stringsAsFactors = FALSE
    )
    js <- cutoff_register_plot("volcano_test", df, plot_type = "volcano",
                               entity_label = "Protein", contrast = "A_vs_B")

    # The value that caused the off-by-one must survive verbatim.
    expect_true(grepl("0.05004524", js, fixed = TRUE))
    expect_true(grepl("0.05029277", js, fixed = TRUE))

    # And must not appear pre-rounded onto the cutoff.
    expect_false(grepl("[0.05,", js, fixed = TRUE))
    expect_false(grepl(",0.05,", js, fixed = TRUE))
})

test_that("logFC is serialised at full precision too", {
    df <- data.frame(
        name    = "F1",
        logFC   = 0.5849625007211562,  # exactly log2(1.5), the default cutoff
        pval    = 0.01,
        adjPval = 0.02,
        stringsAsFactors = FALSE
    )
    js <- cutoff_register_plot("volcano_lfc", df)
    expect_true(grepl("0.58496250072", js, fixed = TRUE))
})

test_that("the emitted classify() treats a null pass flag as not significant", {
    panel <- cutoff_panel_html(default_lfc = log2(1.5), default_p = 0.05)

    # The old guard let null through; the fixed guard must not mention null.
    expect_false(grepl("passFlag !== null", panel, fixed = TRUE))
    expect_true(grepl("passFlag !== undefined && passFlag !== 1", panel, fixed = TRUE))
})

test_that("a missing pass-flag column still leaves the gate open", {
    # Pipelines without an imputation-consensus vote supply no flag at all.
    # Those features must stay classifiable on p-value and fold change alone.
    df <- data.frame(
        name    = "F1",
        logFC   = 2,
        pval    = 0.001,
        adjPval = 0.002,
        stringsAsFactors = FALSE
    )
    js <- cutoff_register_plot("volcano_noflag", df)
    expect_true(grepl("passFlag: null", js, fixed = TRUE))

    panel <- cutoff_panel_html()
    # The call site must pass undefined only when the whole array is absent.
    expect_true(grepl("data.passFlag ? data.passFlag[i] : undefined", panel, fixed = TRUE))
})

test_that("NA pass flags are serialised as null, not dropped or coerced to 0", {
    df <- data.frame(
        name     = c("F1", "F2", "F3"),
        logFC    = c(1, -1, 2),
        pval     = c(0.01, 0.02, 0.03),
        adjPval  = c(0.01, 0.02, 0.03),
        passFlag = c(1, NA, 0),
        stringsAsFactors = FALSE
    )
    js <- cutoff_register_plot("volcano_flags", df)
    expect_true(grepl("passFlag: [1,null,0]", js, fixed = TRUE))
})


# ---- recomputing threshold-only calls (metabolomics, lipidomics; #521) ------
#
# Reports whose pass flag is only the configured cutoffs send no passFlag and
# let the panel recompute calls. Its default state must then reproduce the
# pipeline exactly, so it needs the exact cutoffs, the pipeline's comparison
# (p < cutoff for build_de_summary()) and the exact statistics, and it must
# never colour a point by its raw p-value when the adjusted one is selected.
# Values below are synthetic.

# The number a `var NAME = <value>;` line of the panel's script carries.
panel_js_number <- function(panel, name) {
    hit <- regmatches(panel, regexpr(paste0("var ", name, " += [^;]+;"), panel))
    expect_length(hit, 1L)
    as.numeric(sub(".*= *", "", sub(";$", "", hit)))
}

test_that("the panel classifies with the exact cutoffs, not the rounded ones it shows", {
    panel <- cutoff_panel_html(default_lfc = log2(1.5), default_p = 0.05)
    expect_identical(panel_js_number(panel, "DEFAULT_LFC"), log2(1.5))
    expect_identical(panel_js_number(panel, "DEFAULT_PVAL"), 0.05)
    # The boxes keep their readable values.
    expect_true(grepl('id="cp-lfc-num" min="0" max="10" step="0.1" value="0.585"', panel, fixed = TRUE))
    expect_identical(panel_js_number(panel, "DEFAULT_LFC_SHOWN"), 0.585)
    # Reset shows the rounded values without changing the exact state.
    expect_true(grepl("lfcNum.value  = DEFAULT_LFC_SHOWN;", panel, fixed = TRUE))
    expect_false(grepl("lfcNum.value  = currentLfc;", panel, fixed = TRUE))
})

test_that("cutoff_js_number writes numbers that parse back to the same double", {
    for (x in c(0.05, log2(1.5), 0.1 + 0.2, 1e-300, 1 / 3, 2, 0, -log2(1.5))) {
        expect_identical(as.numeric(cutoff_js_number(x)), x)
    }
    expect_identical(cutoff_js_number(0.05), "0.05")
    # jsonlite's digits = NA would write 15 digits, which loses this one.
    expect_false(as.numeric(sprintf("%.15g", 0.1 + 0.2)) == 0.1 + 0.2)
    expect_identical(cutoff_js_numbers(c(1, NA, Inf, NaN)), c("1", "null", "null", "null"))
    expect_identical(cutoff_js_numbers(numeric(0)), character(0))
    expect_error(cutoff_js_number(NA_real_), "one finite number")
    expect_error(cutoff_js_number(c(1, 2)), "one finite number")
})

test_that("p_strict sets the comparison and the label the summary line shows", {
    strict <- cutoff_panel_html(p_strict = TRUE)
    loose  <- cutoff_panel_html()
    expect_true(grepl("var P_STRICT      = true;", strict, fixed = TRUE))
    expect_true(grepl("var P_STRICT      = false;", loose, fixed = TRUE))
    for (panel in list(strict, loose)) {
        expect_true(grepl("return P_STRICT ? pval < pCut : pval <= pCut;", panel, fixed = TRUE))
        expect_true(grepl('var pSign = P_STRICT ? " &lt; " : " &le; ";', panel, fixed = TRUE))
        # classify() goes through the one comparison helper.
        expect_true(grepl("passesP(pval, pCut)", panel, fixed = TRUE))
        expect_false(grepl("pval <= pCut &&", panel, fixed = TRUE))
    }
    # Nothing else of the panel depends on the comparison.
    expect_identical(sub("var P_STRICT      = true;", "var P_STRICT      = false;",
                         strict, fixed = TRUE), loose)
})

test_that("consensus_gate changes one line, and only flagged points below the default", {
    off <- cutoff_panel_html(default_lfc = log2(1.5))
    on  <- cutoff_panel_html(default_lfc = log2(1.5), consensus_gate = TRUE)
    expect_true(grepl("var CONSENSUS_GATE = false;", off, fixed = TRUE))
    expect_true(grepl("var CONSENSUS_GATE = true;", on, fixed = TRUE))
    # Reports that do not opt in (RNA-seq, metabolomics, lipidomics, one-run and
    # precomputed proteomics) get the panel they had, byte for byte.
    expect_identical(sub("var CONSENSUS_GATE = true;", "var CONSENSUS_GATE = false;",
                         on, fixed = TRUE), off)
    # The exemption needs the flag, and stops above the default cutoff; the
    # gate before it still returns NS for every unflagged point.
    expect_true(grepl(paste0("var lfcOk = Math.abs(logFC) >= lfcCut ||\n",
                             "      (CONSENSUS_GATE && passFlag === 1 && lfcCut <= DEFAULT_LFC);"),
                      on, fixed = TRUE))
    expect_true(grepl("passesP(pval, pCut) && lfcOk", on, fixed = TRUE))
    expect_true(grepl("if (passFlag !== undefined && passFlag !== 1) return \"NS\";", on,
                      fixed = TRUE))
})

test_that("a missing adjusted p-value is never replaced by the raw one", {
    panel <- cutoff_panel_html()
    expect_true(grepl("return data.adjPval ? data.adjPval[idx] : null;", panel, fixed = TRUE))
    expect_false(grepl("Fall back to raw pval", panel, fixed = TRUE))
    expect_false(grepl("data.adjPval[idx] !== null) {", panel, fixed = TRUE))
})

test_that("without adjusted p-values the option is disabled unless it is the configured rule", {
    panel <- cutoff_panel_html()
    expect_true(grepl('id="cp-ptype-note" hidden>', panel, fixed = TRUE))
    expect_true(grepl("if (!adjustedAvailable()) {", panel, fixed = TRUE))
    expect_true(grepl('if (DEFAULT_PTYPE === "pval") {', panel, fixed = TRUE))
    expect_true(grepl('radios[k].disabled = (radios[k].value === "padj");', panel, fixed = TRUE))
    # The configured rule is never swapped for raw p: Reset must show the
    # pipeline's result, which on adjusted p without adjusted values is none.
    expect_false(grepl('DEFAULT_PTYPE = "pval"', panel, fixed = TRUE))
    expect_false(grepl('currentPtype  = "pval"', panel, fixed = TRUE))
    expect_true(grepl("no feature is significant", panel, fixed = TRUE))
})

test_that("serialised statistics parse back to the exact doubles", {
    # Values a 15-digit rendering would not reproduce, next to cutoffs.
    x <- c(0.1 + 0.2, log2(1.5) - 1e-12, 0.05 * (1 + .Machine$double.eps), 1 / 3)
    df <- data.frame(name = paste0("F", seq_along(x)), logFC = x, pval = x, adjPval = x)
    js <- cutoff_register_plot("volcano_exact", df)
    for (field in c("logFC", "pval", "adjPval")) {
        arr <- regmatches(js, regexpr(paste0(field, ": \\[[^]]*\\]"), js))
        expect_length(arr, 1L)
        expect_identical(jsonlite::fromJSON(sub("^[^:]+: ", "", arr)), x)
    }
})

test_that("registration points come from the exact DE table", {
    cut <- log2(1.5)
    # F1 sits just under the fold-change cutoff; its 3-digit linearFC rounds to
    # 1.5, and a logFC rebuilt from that would sit on the cutoff.
    tbl <- data.frame(feature_id = c("F1", "F2", "F3"), logFC = c(0.5849, -2, 1),
                      AveExpr = c(10, 11, 12), P.Value = c(0.001, 0.02, 0.2),
                      adj.P.Val = c(0.01, NA, 0.3), stringsAsFactors = FALSE)
    expect_gte(log2(signif(2^0.5849, 3)), cut)

    pts <- cutoff_points_from_de_table(tbl, labels = c("A", "B", "C"))
    expect_identical(colnames(pts), c("name", "logFC", "pval", "adjPval"))
    expect_identical(pts$name, c("A", "B", "C"))
    expect_identical(pts$logFC, tbl$logFC)
    expect_lt(abs(pts$logFC[1]), cut)
    expect_identical(pts$pval, tbl$P.Value)
    # A missing adjusted p-value stays missing; it reaches the browser as null.
    expect_identical(pts$adjPval, tbl$adj.P.Val)
    expect_true(grepl("adjPval: [0.01,null,0.3]",
                      cutoff_register_plot("v", pts), fixed = TRUE))

    ma <- cutoff_points_from_de_table(tbl, include_avg = TRUE)
    expect_identical(ma$name, tbl$feature_id)
    expect_identical(ma$avgExpr, tbl$AveExpr)
})

test_that("a DE table without adjusted p-values registers none", {
    tbl <- data.frame(feature_id = "F1", logFC = 1, P.Value = 0.01)
    pts <- cutoff_points_from_de_table(tbl, include_avg = TRUE)
    expect_false("adjPval" %in% colnames(pts))
    expect_identical(pts$avgExpr, NA_real_)
    expect_true(grepl("adjPval: null", cutoff_register_plot("v", pts), fixed = TRUE))
})

test_that("cutoff_points_from_de_table refuses a summary table or mismatched labels", {
    summary_like <- data.frame(feature_id = "F1", linearFC.A_vs_B = 1.5, pvalue.A_vs_B = 0.01)
    expect_error(cutoff_points_from_de_table(summary_like), "no column logFC, P.Value")
    tbl <- data.frame(feature_id = c("F1", "F2"), logFC = c(1, 2), P.Value = c(0.1, 0.2))
    expect_error(cutoff_points_from_de_table(tbl, labels = "only one"), "1 labels for 2")
})
