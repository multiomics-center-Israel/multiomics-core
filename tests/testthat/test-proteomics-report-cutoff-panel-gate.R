# tests/testthat/test-proteomics-report-cutoff-panel-gate.R
#
# The proteomics report and the interactive cutoff panel (#521, stage 2).
# The panel treats passFlag as a hard gate, so a protein without it stays NS at
# any p-value type or cutoff. The report therefore sends pass.imputs.<contrast>
# only when it holds a vote across imputation runs:
#   - one imputation run: the flag is that run's cutoffs, which the panel
#     recomputes, so no gate;
#   - precomputed DE: the flag is adj. p < cutoff and |log2FC|, so no gate
#     either, whatever the imputation settings say (Codex P2 on #470);
#   - several imputation runs: the gate stays, and the panel's note says the
#     controls can only narrow the pipeline's calls.
# Before any interaction the plots show the pipeline's calls (Direction from
# the pass flag). The panel's default state must reproduce them; the tests
# below mirror its classify() in R. Values are synthetic.

PROT_ROOT <- normalizePath(if (dir.exists("R")) "." else "../..", mustWork = FALSE)
PROT_TEMPLATE <- file.path(PROT_ROOT, "R", "domain", "proteomics",
                           "report_template_proteomics.Rmd")

prot_rmd <- function() readLines(PROT_TEMPLATE, warn = FALSE)

# The lines of one named chunk of the template, comments dropped.
prot_chunk <- function(label) {
    rmd <- prot_rmd()
    start <- grep(paste0("^```\\{r ", label, "[,}]"), rmd)
    expect_length(start, 1)
    end <- start + which(grepl("^```\\s*$", rmd[(start + 1):length(rmd)]))[1]
    code <- rmd[(start + 1):(end - 1)]
    code[!grepl("^\\s*#", code)]
}

count_fixed <- function(text, pattern) {
    lengths(regmatches(text, gregexpr(pattern, text, fixed = TRUE)))
}

# R mirror of the panel's classify() without a pass flag, as cutoff_panel_html()
# emits it: NS without a p-value, the p comparison set by p_strict, |log2FC| >=
# cutoff, and an exact zero fold change is "Up".
panel_call <- function(logFC, p, lfc_cut, p_cut, p_strict) {
    passes_p <- !is.na(p) & (if (p_strict) p < p_cut else p <= p_cut)
    sig <- passes_p & !is.na(logFC) & abs(logFC) >= lfc_cut
    ifelse(sig, ifelse(logFC >= 0, "Up", "Down"), "NS")
}

# ---- resolver ---------------------------------------------------------------

test_that("proteomics_imputation_runs follows multi_imputation and no_repetitions", {
    expect_identical(proteomics_imputation_runs(list(multi_imputation = FALSE,
                                                     no_repetitions = 10)), 1L)
    expect_identical(proteomics_imputation_runs(list(multi_imputation = TRUE,
                                                     no_repetitions = 10)), 10L)
    # multi_imputation defaults to TRUE, as in make_imputations_proteomics()
    expect_identical(proteomics_imputation_runs(list(no_repetitions = 3)), 3L)
    expect_identical(proteomics_imputation_runs(list(no_repetitions = 1)), 1L)
    expect_error(proteomics_imputation_runs(list(multi_imputation = TRUE)),
                 "no_repetitions")
    expect_error(proteomics_imputation_runs(list(no_repetitions = 0)), "no_repetitions")
})

test_that("make_imputations_proteomics draws as many matrices as the resolver says", {
    m <- matrix(c(20, NA, 21, 22, 19, NA, 23, 20, 21, 22, 20, 19), nrow = 3,
                dimnames = list(paste0("P", 1:3), paste0("S", 1:4)))
    cfg <- function(multi, n) list(params = list(seed = 1), modes = list(proteomics = list(
        imputation = list(method = "perseus_like", multi_imputation = multi,
                          no_repetitions = n, min_no_passed = 1))))
    n_draws <- function(x) if (is.list(x)) length(x) else 1L
    for (case in list(c(FALSE, 5), c(TRUE, 3), c(TRUE, 1))) {
        c_cfg <- cfg(as.logical(case[1]), case[2])
        expect_identical(n_draws(make_imputations_proteomics(m, c_cfg)),
                         proteomics_imputation_runs(c_cfg$modes$proteomics$imputation))
    }
})

# ---- the pipeline's calls the panel must reproduce ---------------------------

test_that("one imputation run: the adjusted rule, <=, reproduces pass.imputs", {
    cut_lfc <- log2(1.5)
    tbl <- data.frame(
        FeatureID = paste0("P", 1:7),
        #             P1    P2     P3       P4     P5     P6     P7
        logFC     = c(1,    2,     cut_lfc, -1,    1,     0.2,   1),
        P.Value   = c(0.01, 0.001, 0.001,   0.001, 0.001, 0.001, NA),
        adj.P.Val = c(0.05, 0.2,   0.01,    0.01,  NA,    0.01,  NA),
        stringsAsFactors = FALSE)
    # P1: adjusted p on the cutoff passes; P2: raw p passes, adjusted p does
    # not; P3: |log2FC| on the cutoff passes; P4: down; P5, P7: no adjusted p;
    # P6: fold change under the cutoff.
    for (use_adj in c(TRUE, FALSE)) {
        cfg <- list(modes = list(proteomics = list(
            de = list(use_adj_for_pass1 = use_adj, p_cutoff = 0.05, linear_fc_cutoff = 1.5),
            imputation = list(multi_imputation = FALSE, no_repetitions = 10, min_no_passed = 8),
            de_table = list(id_col = "FeatureID"))))
        sdf <- summarize_limma_mult_imputation(list(list(A_vs_B = tbl)), cfg)

        pipeline <- de_direction_from_pass(sdf$pass.imputs.A_vs_B, sdf$linearFC.imputs.A_vs_B)
        expect_identical(pipeline, c("Up", "NS", "Up", "Down", "NS", "NS", "NS"))
        # The columns the report registers, at the panel's defaults.
        expect_identical(panel_call(resolve_log2fc(sdf, "A_vs_B"), sdf$padj.imputs.A_vs_B,
                                    cut_lfc, 0.05, p_strict = FALSE), pipeline)
        # Raw p would call P2, which the pipeline does not, even when the
        # per-run rule reads raw p: hence default_ptype = "padj" in the report.
        expect_false(identical(panel_call(resolve_log2fc(sdf, "A_vs_B"),
                                          sdf$pvalue.imputs.A_vs_B, cut_lfc, 0.05,
                                          p_strict = FALSE), pipeline))
    }
})

test_that("precomputed DE: the adjusted rule, <, reproduces pass.imputs", {
    dir <- withr::local_tempdir()
    utils::write.table(
        data.frame(Protein.Group = paste0("p", 1:5),
                   log2FC.imputs.S_vs_NS = c(1, 1, -2, 0.2, 1),
                   pvalue.imputs.S_vs_NS = c(0.001, 0.001, 0.001, 0.001, 0.001),
                   padj.imputs.S_vs_NS   = c(0.05, 0.01, 0.01, 0.01, 0.2)),
        file.path(dir, "prot_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
    cfg <- list(project = list(dir = dir), paths = list(raw = "."),
                modes = list(proteomics = list(
                    de = list(p_cutoff = 0.05, linear_fc_cutoff = 1.5),
                    # A multi-imputation setting the loader never uses.
                    imputation = list(multi_imputation = TRUE, no_repetitions = 10),
                    files = list(de_table = "prot_summary.tsv"))))
    res <- suppressMessages(load_precomputed_proteomics_de(
        cfg, contrasts_df = data.frame(Contrast_name = "S_vs_NS", stringsAsFactors = FALSE)))
    sdf <- res$summary_df

    pipeline <- de_direction_from_pass(sdf$pass.imputs.S_vs_NS, sdf$linearFC.imputs.S_vs_NS)
    # p1: adjusted p on the cutoff does not pass here (strict).
    expect_identical(pipeline, c("NS", "Up", "Down", "NS", "NS"))
    expect_identical(panel_call(resolve_log2fc(sdf, "S_vs_NS"), sdf$padj.imputs.S_vs_NS,
                                log2(1.5), 0.05, p_strict = TRUE), pipeline)
})

test_that("multiple imputation: a consensus call can have a pooled log2FC under the cutoff", {
    # Why the report opts in to consensus_gate. The fold-change cutoff is
    # applied within each run; the plots show the pooled log2FC
    # (log2 of the mean linear ratio). P1 passes in 2 of 3 runs at 1.6-fold
    # and is flat in the third: pooled ratio 1.4, under the 1.5 cutoff, yet
    # the pipeline calls it. P2 passes in 1 run only.
    cut_lfc <- log2(1.5)
    run <- function(lfc1, lfc2) list(A_vs_B = data.frame(
        FeatureID = c("P1", "P2"), logFC = c(lfc1, lfc2),
        P.Value = c(0.001, 0.001), adj.P.Val = c(0.01, 0.01), stringsAsFactors = FALSE))
    runs <- list(run(log2(1.6), 2), run(log2(1.6), 0), run(0, 0))
    cfg <- list(modes = list(proteomics = list(
        de = list(use_adj_for_pass1 = TRUE, p_cutoff = 0.05, linear_fc_cutoff = 1.5),
        imputation = list(multi_imputation = TRUE, no_repetitions = 3, min_no_passed = 2),
        de_table = list(id_col = "FeatureID"))))
    sdf <- summarize_limma_mult_imputation(runs, cfg)

    expect_identical(de_direction_from_pass(sdf$pass.imputs.A_vs_B, sdf$linearFC.imputs.A_vs_B),
                     c("Up", "NS"))
    pooled <- resolve_log2fc(sdf, "A_vs_B")
    expect_lt(abs(pooled[1]), cut_lfc)
    # Without the exemption the gated panel would drop P1 at Reset.
    expect_identical(panel_call(pooled, sdf$padj.imputs.A_vs_B, cut_lfc, 0.05,
                                p_strict = FALSE)[1], "NS")
})

# ---- the template -----------------------------------------------------------

test_that("the gate is decided once: not for precomputed DE, not for one run", {
    code <- prot_rmd()
    code <- paste(code[!grepl("^\\s*#", code)], collapse = "\n")
    # The condition mod_proteomics_de() selects precomputed DE with.
    expect_identical(count_fixed(code, "de_is_precomputed <- local({"), 1L)
    expect_true(grepl("!is.null(f) && length(f) > 0 && all(nzchar(unlist(f)))", code,
                      fixed = TRUE))
    expect_identical(count_fixed(code, "pass_flag_is_consensus <- "), 1L)
    expect_true(grepl(paste0("pass_flag_is_consensus <- !de_is_precomputed && tryCatch(\n",
                             "    proteomics_imputation_runs("), code, fixed = TRUE))
})

test_that("both registrations send passFlag only under a consensus", {
    code <- paste(prot_rmd()[!grepl("^\\s*#", prot_rmd())], collapse = "\n")
    expect_identical(count_fixed(code, "cutoff_register_plot("), 2L)
    expect_identical(count_fixed(code, "pass_flag <- if (pass_flag_is_consensus) "), 2L)
    expect_identical(count_fixed(code, "pass_flag <- "), 2L)
    expect_identical(count_fixed(code, "reg_df$passFlag <- pass_flag"), 2L)
})

test_that("the plots open on the pipeline's calls", {
    for (label in c("volcano-interactive-setup", "ma-interactive-setup")) {
        code <- paste(prot_chunk(label), collapse = "\n")
        expect_identical(count_fixed(
            code, "plot_df$Direction <- de_direction_from_pass(df[[pass_col]], df[[lfc_col]])"), 1L)
        # No comparison redone in the report.
        expect_false(grepl("padj <= padj_cut", code, fixed = TRUE))
    }
})

test_that("the panel opens on the adjusted rule, strict only for precomputed DE", {
    panel <- paste(prot_chunk("cutoff-panel"), collapse = " ")
    expect_match(panel, 'default_ptype = "padj"', fixed = TRUE)
    expect_match(panel, "p_strict = de_is_precomputed", fixed = TRUE)
    # Only a consensus run replaces the default note, with the restriction.
    expect_match(panel, ".consensus_note <- if (pass_flag_is_consensus) paste(", fixed = TRUE)
    expect_match(panel, "note = .consensus_note", fixed = TRUE)
    expect_match(panel, "therefore only narrow the pipeline's calls", fixed = TRUE)
    # Reset reproduces consensus calls whose pooled fold change is under the
    # cutoff (see the multi-imputation test above); off for the other modes.
    expect_match(panel, "consensus_gate = pass_flag_is_consensus", fixed = TRUE)
})

test_that("the Executive Summary is static", {
    exec <- prot_chunk("executive-summary")
    expect_false(any(grepl("cutoff_summary_span|cutoff-de-count|cutoff_register", exec)))
})

test_that("without passFlag the panel registration carries no gate", {
    df <- data.frame(name = c("P1", "P2"), logFC = c(1, -1), pval = c(0.01, 0.2),
                     adjPval = c(0.2, 0.4))
    html <- cutoff_register_plot("v1", df)
    expect_true(grepl("passFlag: null", html, fixed = TRUE))
    html_flag <- cutoff_register_plot("v2", transform(df, passFlag = c(1, NA)))
    expect_false(grepl("passFlag: null", html_flag, fixed = TRUE))
})
