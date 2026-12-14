# Tests for the Cutoffs sheet and the workbook zip written by
# R/core/05_export_excel.R.
#
#   testthat::test_file("tests/testthat/test-export-excel-cutoffs.R")
#
# Test map:
#   C1 de_uses_adjusted_p resolves all three config spellings + per-mode default
#   C2 a saved workbook has no relationship or [Content_Types] Override
#      pointing at a part the archive does not contain
#   C3 the FDR cutoff cell is populated and NUMERIC for mode "rna"
#   C4 the manual_cutoffs formulas reference FDR_CO (not PVAL_CO) for "rna"
#   C5 the pruning is inert: a workbook holding a real image keeps its drawing
#   C6 a vsn proteomics run adds a note under the cutoffs; the cells are unchanged
#   C7 de_fc_cutoff resolves linear-only, log-only, both and neither, per mode,
#      exactly as the DE steps and the old Excel/plot code did (#525)
#   C8 the Cutoffs sheet's LFC_CO cell follows the resolver: unchanged without
#      logfc_cutoff, the DE threshold with it
#
# All fixtures are synthetic (g1/g2/g3, S1..S4) — no project data.

`%||%` <- function(a, b) if (is.null(a)) b else a

find_repo_file <- function(rel) {
    dir <- normalizePath(".", mustWork = FALSE)
    for (i in 1:8) {
        cand <- file.path(dir, rel)
        if (file.exists(cand)) return(cand)
        dir <- dirname(dir)
    }
    stop("Could not locate ", rel, " from working dir ", getwd())
}

source(find_repo_file("R/core/05_export_excel.R"))

# ---- helpers ---------------------------------------------------------------

unpack_xlsx <- function(path) {
    dir <- tempfile("unpacked_")
    dir.create(dir)
    utils::unzip(path, exdir = dir)
    dir
}

read_part <- function(dir, ...) paste(readLines(file.path(dir, ...), warn = FALSE), collapse = "")

#' Targets referenced by worksheet rels that are absent from the archive
dangling_rel_targets <- function(dir) {
    rels_dir <- file.path(dir, "xl", "worksheets", "_rels")
    if (!dir.exists(rels_dir)) return(character(0))
    out <- character(0)
    for (rf in list.files(rels_dir, pattern = "\\.rels$", full.names = TRUE)) {
        one <- paste(readLines(rf, warn = FALSE), collapse = "")
        rels <- regmatches(one, gregexpr("<Relationship\\b[^>]*/>", one, perl = TRUE))[[1]]
        if (length(rels) == 0L) next
        targets <- sub('.*Target="([^"]*)".*', "\\1", rels)
        # OPC: a rel target is relative to the part's own directory
        # (xl/worksheets/), not to the _rels/ folder holding the .rels file.
        resolved <- normalizePath(file.path(dirname(rels_dir), targets), mustWork = FALSE)
        out <- c(out, targets[!file.exists(resolved)])
    }
    out
}

#' [Content_Types] Overrides naming parts that are absent from the archive
dangling_overrides <- function(dir) {
    ct <- read_part(dir, "[Content_Types].xml")
    ovs <- regmatches(ct, gregexpr("<Override\\b[^>]*/>", ct, perl = TRUE))[[1]]
    parts <- sub('.*PartName="([^"]*)".*', "\\1", ovs)
    parts[!file.exists(file.path(dir, sub("^/", "", parts)))]
}

sheet_xml_path <- function(dir, sheet_name) {
    wbx <- read_part(dir, "xl", "workbook.xml")
    sheets <- regmatches(wbx, gregexpr("<sheet\\b[^>]*/>", wbx, perl = TRUE))[[1]]
    nms <- sub('.*name="([^"]*)".*', "\\1", sheets)
    rid <- sub('.*r:id="([^"]*)".*', "\\1", sheets)[match(sheet_name, nms)]
    rl <- read_part(dir, "xl", "_rels", "workbook.xml.rels")
    r <- regmatches(rl, gregexpr("<Relationship\\b[^>]*/>", rl, perl = TRUE))[[1]]
    tgt <- sub('.*Target="([^"]*)".*', "\\1", r)[match(rid, sub('.*Id="([^"]*)".*', "\\1", r))]
    file.path(dir, "xl", sub("^/", "", tgt))
}

cell_xml <- function(sheet_path, ref) {
    s <- paste(readLines(sheet_path, warn = FALSE), collapse = "")
    pat <- sprintf('<c r="%s"[^>]*/>|<c r="%s"[^>]*>.*?</c>', ref, ref)
    m <- regmatches(s, gregexpr(pat, s, perl = TRUE))[[1]]
    if (length(m) == 0L) NA_character_ else m[[1]]
}

synthetic_rna_results <- function() {
    data.frame(
        Gene                      = c("g1", "g2", "g3"),
        S1                        = c(100, 200, 300),
        S2                        = c(110, 190, 320),
        S3                        = c(150, 100, 310),
        S4                        = c(160, 105, 300),
        "log2FC.B_vs_A"           = c(0.60, -1.00, 0.01),
        "linearFC.B_vs_A"         = c(1.52, -2.00, 1.01),
        "pvalue.B_vs_A"           = c(0.001, 0.002, 0.900),
        "padj.B_vs_A"             = c(0.010, 0.020, 0.950),
        "upDown.B_vs_A"           = c("up", "down", ""),
        "manual_cutoffs.B_vs_A"   = NA,
        pass_any_contrast         = c(1, 1, NA),
        check.names               = FALSE,
        stringsAsFactors          = FALSE
    )
}

rna_config <- function(...) {
    list(modes = list(rna = list(de = c(
        list(p_cutoff = 0.05, linear_fc_cutoff = 1.5), list(...)
    ))))
}

# ---- C1 --------------------------------------------------------------------

test_that("de_uses_adjusted_p reads every mode's spelling of the switch", {
    expect_true(de_uses_adjusted_p(list(use_adj_for_pass1 = TRUE), "proteomics"))
    expect_false(de_uses_adjusted_p(list(use_adj_for_pass1 = FALSE), "proteomics"))
    expect_true(de_uses_adjusted_p(list(use_adj = TRUE), "rna"))
    expect_true(de_uses_adjusted_p(list(use_adjusted_pval = TRUE), "metabolomics"))
    expect_false(de_uses_adjusted_p(list(use_adjusted_pval = FALSE), "metabolomics"))
})

test_that("de_uses_adjusted_p falls back to what each DE step actually does", {
    # RNA gates on padj unconditionally; metabolomics defaults use_adjusted_pval
    # to TRUE; proteomics treats a missing use_adj_for_pass1 as FALSE.
    expect_true(de_uses_adjusted_p(list(p_cutoff = 0.05), "rna"))
    expect_true(de_uses_adjusted_p(list(p_cutoff = 0.05), "metabolomics"))
    expect_true(de_uses_adjusted_p(list(p_cutoff = 0.05), "lipidomics"))
    expect_false(de_uses_adjusted_p(list(p_cutoff = 0.05), "proteomics"))
    expect_false(de_uses_adjusted_p(NULL, "proteomics"))
})

test_that("de_uses_adjusted_p warns rather than misreport RNA as raw-p gated", {
    expect_warning(res <- de_uses_adjusted_p(list(use_adj = FALSE), "rna"),
                   "gates on padj")
    expect_true(res)
})

# ---- C2-C4: one real export, several assertions ----------------------------

rna_export <- function(config) {
    out_dir <- tempfile("xlsx_out_")
    dir.create(out_dir)
    files <- write_final_results_excels_legacy_generic(
        final_results = synthetic_rna_results(),
        config        = config,
        out_dir       = out_dir,
        mode          = "rna",
        id_col        = "Gene",
        expr_for_de   = NULL,
        with_cutoffs  = TRUE
    )
    files
}

test_that("saved workbooks reference no missing parts", {
    skip_if_not_installed("openxlsx")
    files <- rna_export(rna_config(use_adj = TRUE))
    expect_length(files, 2L)

    for (f in files) {
        dir <- unpack_xlsx(f)
        expect_equal(dangling_rel_targets(dir), character(0),
                     info = paste("dangling worksheet rels in", basename(f)))
        expect_equal(dangling_overrides(dir), character(0),
                     info = paste("dangling Content_Types Overrides in", basename(f)))
    }
})

test_that("the FDR cutoff cell is populated and numeric for mode 'rna'", {
    skip_if_not_installed("openxlsx")
    f_all <- rna_export(rna_config(use_adj = TRUE))[[1]]
    dir <- unpack_xlsx(f_all)
    cutoffs <- sheet_xml_path(dir, "Cutoffs")

    fdr_cell <- cell_xml(cutoffs, "C5")   # FDR_CO
    lfc_cell <- cell_xml(cutoffs, "C6")   # LFC_CO
    expect_false(is.na(fdr_cell))
    expect_true(grepl("<v>", fdr_cell, fixed = TRUE))
    # t="s" would make it a shared string, and Excel sorts every number below
    # every string, so p<=FDR_CO would be true for every row.
    expect_false(grepl('t="s"', fdr_cell, fixed = TRUE))
    expect_false(grepl('t="str"', fdr_cell, fixed = TRUE))
    expect_false(grepl('t="s"', lfc_cell, fixed = TRUE))
})

test_that("manual_cutoffs formulas gate on FDR_CO for mode 'rna'", {
    skip_if_not_installed("openxlsx")
    f_all <- rna_export(rna_config(use_adj = TRUE))[[1]]
    dir <- unpack_xlsx(f_all)
    results <- paste(readLines(sheet_xml_path(dir, "Results"), warn = FALSE), collapse = "")
    expect_true(grepl("FDR_CO", results, fixed = TRUE))
    expect_false(grepl("PVAL_CO", results, fixed = TRUE))
})

test_that("a raw-p mode still gates on PVAL_CO", {
    skip_if_not_installed("openxlsx")
    cfg <- list(modes = list(proteomics = list(de = list(
        p_cutoff = 0.05, linear_fc_cutoff = 1.5, use_adj_for_pass1 = FALSE
    ))))
    res <- synthetic_rna_results()
    # proteomics column naming: the DE stats carry the .imputs. infix
    names(res) <- sub("^(log2FC|linearFC|pvalue|padj|upDown)\\.", "\\1.imputs.", names(res))
    out_dir <- tempfile("xlsx_prot_"); dir.create(out_dir)
    f_all <- write_final_results_excels_legacy_generic(
        final_results = res, config = cfg, out_dir = out_dir, mode = "proteomics",
        id_col = "Gene", expr_for_de = NULL, with_cutoffs = TRUE
    )[[1]]

    dir <- unpack_xlsx(f_all)
    results <- paste(readLines(sheet_xml_path(dir, "Results"), warn = FALSE), collapse = "")
    expect_true(grepl("PVAL_CO", results, fixed = TRUE))
    expect_false(grepl("FDR_CO", results, fixed = TRUE))
    expect_false(grepl('t="s"', cell_xml(sheet_xml_path(dir, "Cutoffs"), "C4"), fixed = TRUE))
    expect_equal(dangling_rel_targets(dir), character(0))
})

# ---- C6 --------------------------------------------------------------------

test_that("a vsn run adds a note under the cutoffs and leaves the cutoff cells alone", {
    # The sheet labels the cutoff "linear Fold Change (linearFC)". In a vsn run
    # that column is 2 raised to a generalized-log2 difference, so the sheet
    # says so -- below the three cells, which are named regions the
    # manual_cutoffs formulas compare against and must stay numeric in place.
    skip_if_not_installed("openxlsx")
    cfg <- list(modes = list(proteomics = list(de = list(
        p_cutoff = 0.05, linear_fc_cutoff = 1.5, use_adj_for_pass1 = FALSE
    ))))
    res <- synthetic_rna_results()
    names(res) <- sub("^(log2FC|linearFC|pvalue|padj|upDown)\\.", "\\1.imputs.", names(res))
    cutoffs_of <- function(...) {
        out_dir <- tempfile("xlsx_prot_"); dir.create(out_dir)
        f <- write_final_results_excels_legacy_generic(
            final_results = res, config = cfg, out_dir = out_dir, mode = "proteomics",
            id_col = "Gene", expr_for_de = NULL, with_cutoffs = TRUE, ...
        )[[1]]
        dir <- unpack_xlsx(f)
        list(dir = dir, sheet = sheet_xml_path(dir, "Cutoffs"))
    }

    plain <- cutoffs_of()
    expect_true(is.na(cell_xml(plain$sheet, "B8")))

    vsn <- cutoffs_of(vsn = TRUE)
    expect_false(is.na(cell_xml(vsn$sheet, "B8")))
    strings <- read_part(vsn$dir, "xl", "sharedStrings.xml")
    expect_true(grepl("normalized with vsn", strings, fixed = TRUE))
    # linearFC is signed, so it is not 2^log2FC for a negative effect, and the
    # formula compares its absolute value. The note speaks of the formula only
    # where the column exists, and not of how the pipeline made its call.
    expect_true(grepl("2 raised to its size, negative when log2FC.imputs is", strings, fixed = TRUE))
    expect_true(grepl("Where the Results sheet has a manual_cutoffs column", strings, fixed = TRUE))
    expect_true(grepl("absolute value of that linearFC", strings, fixed = TRUE))

    # The scale of imported fold changes is not known here: no note.
    imported <- cutoffs_of(vsn = TRUE, precomputed_de = TRUE)
    expect_true(is.na(cell_xml(imported$sheet, "B8")))
    # Same cutoff cells, still numbers, in both workbooks.
    for (ref in c("C4", "C6")) {
        expect_identical(cell_xml(vsn$sheet, ref), cell_xml(plain$sheet, ref), info = ref)
        expect_false(grepl('t="s"', cell_xml(vsn$sheet, ref), fixed = TRUE), info = ref)
    }
})

# ---- C5 --------------------------------------------------------------------

test_that("pruning is inert when the sheet really holds a drawing", {
    skip_if_not_installed("openxlsx")
    skip_if_not(isTRUE(capabilities("png")), "no png device")

    img <- tempfile(fileext = ".png")
    grDevices::png(img, width = 200, height = 200)
    graphics::par(mar = c(0, 0, 0, 0))
    graphics::plot.new()
    grDevices::dev.off()

    wb <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(wb, "WithImage")
    openxlsx::addWorksheet(wb, "Plain")
    openxlsx::writeData(wb, "Plain", data.frame(a = 1:2))
    openxlsx::insertImage(wb, "WithImage", file = img, width = 1, height = 1)

    drop_dangling_drawing_rels(wb)
    expect_true(any(grepl("/relationships/drawing\"", wb$worksheets_rels[[1]], fixed = TRUE)))
    expect_true(any(grepl("/xl/drawings/drawing1.xml", wb$Content_Types, fixed = TRUE)))
    # the untouched sheet is still pruned
    expect_false(any(grepl("/relationships/drawing\"", wb$worksheets_rels[[2]], fixed = TRUE)))

    out <- tempfile(fileext = ".xlsx")
    openxlsx::saveWorkbook(wb, out, overwrite = TRUE)
    dir <- unpack_xlsx(out)
    expect_true(file.exists(file.path(dir, "xl", "drawings", "drawing1.xml")))
    expect_equal(dangling_rel_targets(dir), character(0))
    expect_equal(dangling_overrides(dir), character(0))
})


# ---- C7: one fold-change resolver (#525) ------------------------------------

# What the code resolved before de_fc_cutoff(): the metabolomics/lipidomics DE
# steps honoured logfc_cutoff first; the Cutoffs sheet and the static plots
# read linear_fc_cutoff only.
legacy_de_log2fc <- function(de_cfg) {
    if (!is.null(de_cfg$logfc_cutoff)) de_cfg$logfc_cutoff else log2(de_cfg$linear_fc_cutoff %||% 1.5)
}
legacy_linear_only <- function(de_cfg) de_cfg$linear_fc_cutoff %||% 1.5

fc_cases <- list(
    linear_only = list(linear_fc_cutoff = 1.2),
    log_only    = list(logfc_cutoff = 0.8),
    both        = list(linear_fc_cutoff = 1.5, logfc_cutoff = 1),
    neither     = list(p_cutoff = 0.05)
)

test_that("de_fc_cutoff resolves the four key combinations as the DE steps did", {
    for (mode in c("metabolomics", "lipidomics")) {
        for (nm in names(fc_cases)) {
            cfg <- fc_cases[[nm]]
            fc  <- de_fc_cutoff(cfg, mode)
            info <- paste(mode, nm)
            expect_identical(fc$log2fc_cutoff, legacy_de_log2fc(cfg), info = info)
            expect_equal(fc$linear_fc_cutoff, 2^fc$log2fc_cutoff, info = info)
        }
        # logfc_cutoff wins when both are set; neither gives 1.5.
        expect_identical(de_fc_cutoff(fc_cases$both, mode)$log2fc_cutoff, 1)
        expect_identical(de_fc_cutoff(fc_cases$neither, mode)$linear_fc_cutoff, 1.5)
        expect_identical(de_fc_cutoff(NULL, mode), de_fc_cutoff(list(), mode))
    }
})

test_that("a configured linear_fc_cutoff comes back exactly, not through 2^log2()", {
    for (mode in list("metabolomics", "lipidomics", "rna", "proteomics", NULL)) {
        fc <- de_fc_cutoff(list(linear_fc_cutoff = 1.2), mode)
        expect_identical(fc$linear_fc_cutoff, 1.2)
        expect_identical(fc$log2fc_cutoff, log2(1.2))
    }
})

test_that("modes whose DE step never reads logfc_cutoff keep the linear cutoff", {
    # RNA and proteomics DE gate on log2(linear_fc_cutoff) only; a stray
    # logfc_cutoff must not move their Cutoffs sheet or plots.
    for (mode in list("rna", "proteomics", NULL)) {
        for (nm in names(fc_cases)) {
            cfg <- fc_cases[[nm]]
            fc  <- de_fc_cutoff(cfg, mode)
            expect_identical(fc$linear_fc_cutoff, legacy_linear_only(cfg), info = nm)
            expect_identical(fc$log2fc_cutoff, log2(legacy_linear_only(cfg)), info = nm)
        }
    }
})

# ---- C8: the Cutoffs sheet --------------------------------------------------

lfc_co_value <- function(mode, de_cfg) {
    wb <- openxlsx::createWorkbook()
    cfg <- list(modes = stats::setNames(list(list(de = de_cfg)), mode))
    add_cutoffs_sheet_legacy(wb, cfg, mode = mode)
    f <- tempfile(fileext = ".xlsx")
    openxlsx::saveWorkbook(wb, f)
    openxlsx::read.xlsx(f, sheet = "Cutoffs", rows = 6, cols = 3, colNames = FALSE)[[1]]
}

test_that("LFC_CO is unchanged for configurations without logfc_cutoff", {
    skip_if_not_installed("openxlsx")
    for (mode in c("metabolomics", "lipidomics", "rna", "proteomics")) {
        for (nm in c("linear_only", "neither")) {
            cfg <- fc_cases[[nm]]
            expect_identical(lfc_co_value(mode, cfg), legacy_linear_only(cfg),
                             info = paste(mode, nm))
        }
    }
})

test_that("with logfc_cutoff, LFC_CO is the threshold the pass flags use", {
    skip_if_not_installed("openxlsx")
    # The manual_cutoffs formulas compare ABS(linearFC) with LFC_CO, and
    # linearFC is the signed 2^logFC, so 2^logfc_cutoff is the same threshold.
    # (linearFC is rounded and the formulas compare p with <=, so a feature on
    # a cutoff can still be called differently there: a known boundary issue.)
    for (mode in c("metabolomics", "lipidomics")) {
        expect_equal(lfc_co_value(mode, fc_cases$log_only), 2^0.8, info = mode)
        expect_equal(lfc_co_value(mode, fc_cases$both), 2, info = mode)
    }
    # RNA does not read logfc_cutoff: its sheet keeps the linear cutoff.
    expect_identical(lfc_co_value("rna", fc_cases$both), 1.5)
})
