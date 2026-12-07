# tests/testthat/test-mummichog-compare-script.R
#
# Regression tests for the before/after check of the python-engine removal
# (fixtures/mummichog_ma_parity/compare_engine_removal.R).
#
# The script is a check, so the failures that matter are the ones where it
# passes without having looked. Each case below was a way for two runs that
# lack the same required output to PASS, found by review and fixed:
#   - a Shiny payload entry or report section that is present by name but NULL;
#   - a run record or failure marker whose JSON is `null` (it vanished from the
#     snapshot);
#   - a stale export whose slug merely ends in a live one (it was read in as
#     that contrast's export);
#   - a run with no contrast at all (building the export names crashed).
# A complete, valid run must PASS, so the cases cannot all fail for one shared
# reason.
#
# The script is run the way it is used: `Rscript ... snapshot`, then
# `Rscript ... compare`, on synthetic run folders and a {targets} store built
# here. Exit status and printed lines are what is checked. All data synthetic.

compare_script <- normalizePath(test_path("fixtures", "mummichog_ma_parity",
                                          "compare_engine_removal.R"))

# Run the script in a fresh R with this session's library, so it sees exactly
# the packages the tests do (--vanilla: no profile, so renv does not re-resolve).
run_compare_script <- function(...) {
  args <- c("--vanilla", shQuote(compare_script), vapply(c(...), shQuote, ""))
  out <- withr::with_envvar(
    c(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep)),
    suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), args,
                             stdout = TRUE, stderr = TRUE)))
  list(status = attr(out, "status") %||% 0L, output = out)
}

.tsv <- function(x, path) {
  utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

# One synthetic run folder and its targets store, complete unless told otherwise.
#   contrasts  named vector: DE contrast label -> contrast dir (also its slug)
#   null_entry the label whose payload entry and report section are NULL
#   run_info   text of every ma_run_info.json
#   failed     text of an ma_failed.json in every contrast dir, or NULL
#   stray      named list: file name under mummichog_pinned/ -> data frame
#   input_rows labels with a row in the workbook's input table
#   n_input    the input count written in that table
#   python_v2  also leave a python v2/ tree beside each metaboanalyst/
#   plot       give each section a real ggplot bubble plot (and its PNG/PDF)
#   drop       export file names to leave out
#   label_rows the ORA rows the plot labels, through a layer with its own data
#              (as plot_mummichog_bubble() labels its top pathways)
#   annotation an `Original annotation` column for the pathway-table export,
#              written as the pipeline writes it (TSV unquoted, CSV quoted)
make_run <- function(root, contrasts = c("A vs B" = "A_vs_B"), null_entry = NULL,
                     run_info = '{"gsea": {"ran": false}}', failed = NULL,
                     stray = list(), input_rows = names(contrasts), n_input = 2L,
                     python_v2 = FALSE, plot = FALSE, drop = character(0),
                     annotation = NULL, label_rows = 1L) {
  run <- file.path(root, "run")
  mm <- file.path(run, "metabolomics", "mummichog_pinned")
  dir.create(mm, recursive = TRUE)
  labels <- names(contrasts) %||% character(0)   # names(character(0)) is NULL
  .tsv(data.frame(dir = unname(contrasts), contrast = labels),
       file.path(mm, "contrasts.tsv"))

  ora <- data.frame(pathway = c("P1", "P2"), hits = c(3L, 1L), FET = c(0.01, 0.4))
  # A real ggplot (S7 in ggplot2 >= 4), as the pipeline stores: reading its
  # data needs ggplot2's methods in the script's own R process.
  bubble <- if (plot) ggplot2::ggplot(ora, ggplot2::aes(x = hits, y = pathway)) +
    ggplot2::geom_point() +
    ggplot2::geom_text(data = ora[label_rows, , drop = FALSE],
                       ggplot2::aes(label = pathway))
  entry <- function(slug) list(slug = slug, title = "Synthetic pathways",
                               table = ora, plot = bubble, evidence = NULL,
                               gsea = NULL)
  # Each export the pipeline writes: tables as TSV + CSV, plots as PNG + PDF.
  export <- function(df, stem, slug) {
    for (ext in c("tsv", "csv")) {
      f <- paste0(stem, "_", slug, ".", ext)
      if (!f %in% drop) {
        if (ext == "tsv") .tsv(df, file.path(mm, f))
        else utils::write.csv(df, file.path(mm, f), row.names = FALSE)
      }
    }
  }
  sections <- list()
  for (lab in labels) {
    slug <- contrasts[[lab]]
    ma <- file.path(mm, slug, "metaboanalyst")
    dir.create(ma, recursive = TRUE)
    .tsv(ora, file.path(ma, "ma_pathway_results.tsv"))
    utils::write.csv(ora, file.path(ma, "mummichog_pathway_enrichment_mummichog.csv"),
                     row.names = FALSE)
    .tsv(data.frame(feature_id = c("f1", "f2"), ec = c("EC1", "EC2")),
         file.path(ma, "ma_matched_features.tsv"))
    .tsv(data.frame(m.z = c(100.5, 200.5), p.value = c(0.01, 0.2)),
         file.path(ma, "ma_input.tsv"))
    writeLines(run_info, file.path(ma, "ma_run_info.json"))
    if (!is.null(failed)) writeLines(failed, file.path(ma, "ma_failed.json"))
    if (python_v2) {
      v2 <- file.path(mm, slug, "v2", "1.run", "tables")
      dir.create(v2, recursive = TRUE)
      .tsv(ora, file.path(v2, paste0("mcg_pathwayanalysis_", slug, ".tsv")))
    }
    export(if (is.null(annotation)) ora else
             cbind(ora, `Original annotation` = annotation, stringsAsFactors = FALSE),
           "mummichog_pathway_table", slug)
    export(data.frame(n_pathways = 2L), "mummichog_summary", slug)
    if (plot) {
      for (f in paste0("mummichog_pathway_bubble_", slug, c(".png", ".pdf"))) {
        if (!f %in% drop) writeLines("synthetic image", file.path(mm, f))
      }
    }
    sections[lab] <- list(if (identical(lab, null_entry)) NULL else entry(slug))
  }
  for (f in names(stray)) .tsv(stray[[f]], file.path(mm, f))

  # README as 06v writes it: the guide, a gap, the marker line, the input table.
  wb <- openxlsx::createWorkbook()
  guide <- data.frame(Sheet = c("ORA Results", "EC Evidence"),
                      Explanation = c("Synthetic guide text.", "More guide text."))
  openxlsx::addWorksheet(wb, "README")
  openxlsx::writeData(wb, "README", guide)
  if (length(input_rows)) {   # as 06v: the block only when it has rows
    at <- nrow(guide) + 3L
    openxlsx::writeData(wb, "README", "What entered Mummichog, per contrast", startRow = at)
    openxlsx::writeData(wb, "README", startRow = at + 1L, data.frame(
      Contrast = input_rows, `Features in DE table` = rep(n_input, length(input_rows)),
      check.names = FALSE))
  }
  for (s in c("Across Contrasts", "Pathway Overview", "ORA Results",
              "GSEA Results", "EC Evidence", "Feature Evidence")) {
    openxlsx::addWorksheet(wb, s)
    openxlsx::writeData(wb, s, data.frame(col = c("x", "y")))
  }
  openxlsx::saveWorkbook(wb, file.path(mm, "mummichog_results_all_contrasts.xlsx"))

  writeLines(c("<html><body><h2>Mummichog Pathway Analysis</h2>",
               "<p>Synthetic report text.</p></body></html>"),
             file.path(run, "report_metabolomics.html"))
  saveRDS(list(expr_norm = NULL, mummichog = sections),
          file.path(run, "metabolomics", "shiny_payload_metabolomics_synthetic.rds"))

  # The store holds metab_mummichog_sections, the one target the script reads.
  sec_rds <- file.path(root, "sections.rds")
  saveRDS(sections, sec_rds)
  script <- file.path(root, "_targets.R")
  store <- file.path(root, "_targets")
  writeLines(sprintf("list(targets::tar_target(metab_mummichog_sections, readRDS(%s)))",
                     deparse(sec_rds)), script)
  withr::with_dir(root, suppressMessages(targets::tar_make(
    script = script, store = store, callr_function = NULL, reporter = "silent")))
  list(run = run, store = store)
}

# A snapshot never fails on a missing output (it lists it); it must not crash.
snapshot_run <- function(r, out, contrasts = NULL) {
  s <- run_compare_script("snapshot", "--run", r$run, "--store", r$store, "--out", out,
                          if (!is.null(contrasts)) c("--contrasts", contrasts))
  expect_identical(s$status, 0L, info = paste(s$output, collapse = "\n"))
  s
}

# The script's verdict, not just its exit status: a crash also exits with 1.
expect_script_pass <- function(cmp) {
  out <- paste(cmp$output, collapse = "\n")
  expect_identical(cmp$status, 0L, info = out)
  expect_true(any(startsWith(cmp$output, "PASS:")), info = out)
}
expect_script_fail <- function(cmp) {
  out <- paste(cmp$output, collapse = "\n")
  expect_identical(cmp$status, 1L, info = out)
  expect_true(any(startsWith(cmp$output, "FAIL:")), info = out)
  expect_false(any(startsWith(cmp$output, "PASS:")))
}

skip_unless_compare_script_can_run <- function() {
  for (p in c("targets", "openxlsx", "readr", "jsonlite", "ggplot2")) skip_if_not_installed(p)
}

# ---- positive control -----------------------------------------------------------

test_that("two complete, identical runs PASS", {
  skip_unless_compare_script_can_run()
  root <- withr::local_tempdir()
  r <- make_run(file.path(root, "x"), plot = TRUE)
  snap <- file.path(root, "snap.rds")

  s <- snapshot_run(r, snap, contrasts = "A vs B")
  expect_true(any(grepl("all required outputs present", s$output, fixed = TRUE)),
              info = paste(s$output, collapse = "\n"))

  # Both exports were attributed to the contrast; nothing is left over.
  sn <- readRDS(snap)
  # Each export is compared through its CSV, its TSV by bytes only.
  expect_setequal(names(sn$exports), c("mummichog_pathway_table_A_vs_B.csv",
                                       "mummichog_summary_A_vs_B.csv"))
  expect_setequal(names(sn$export_tsv_md5), c("mummichog_pathway_table_A_vs_B.tsv",
                                              "mummichog_summary_A_vs_B.tsv"))
  expect_length(sn$parse_problems, 0L)
  expect_length(sn$unattributed, 0L)
  # The input table is split out of the README sheet and compared on its own.
  expect_identical(sn$workbook[["README_input"]]$Contrast, "A vs B")
  expect_false("What entered Mummichog, per contrast" %in% sn$workbook[["README"]][[1]])
  # The stored ggplot was read in the script's own R process, down to its data.
  for (src in c("sections", "payload")) {
    p <- sn[[src]][["A vs B"]]$plot
    expect_s3_class(p$plot_data, "data.frame")
    expect_named(p$plot_layers, c("layer1", "layer2"))   # points, labels
    expect_identical(nrow(p$plot_layers$layer2), 1L)
  }

  cmp <- run_compare_script("compare", "--before", snap, "--after", snap,
                            "--contrasts", "A vs B")
  expect_script_pass(cmp)
  expect_false(any(grepl("^\\[(required|contract|scientific|provenance)", cmp$output)))
})

# ---- Codex finding 1: NULL payload entry / report section ------------------------

test_that("a payload entry and a report section that are NULL in both runs FAIL", {
  skip_unless_compare_script_can_run()
  root <- withr::local_tempdir()
  r <- make_run(file.path(root, "x"), null_entry = "A vs B")
  snap <- file.path(root, "snap.rds")
  snapshot_run(r, snap)

  # The entry is there by name: a name check alone would have accepted it.
  expect_identical(readRDS(snap)$payload_contract$entries, "A vs B")

  cmp <- run_compare_script("compare", "--before", snap, "--after", snap)
  out <- paste(cmp$output, collapse = "\n")
  expect_script_fail(cmp)
  expect_match(out, "[A vs B] no entry in the Shiny payload, or an empty one", fixed = TRUE)
  expect_match(out, "[A vs B] no report section, or an empty one", fixed = TRUE)
})

# ---- Codex finding 2: JSON `null` run record / failure marker --------------------

test_that("a `null` run record and a `null` failure marker are not lost", {
  skip_unless_compare_script_can_run()
  root <- withr::local_tempdir()
  r <- make_run(file.path(root, "x"), run_info = "null", failed = "null")
  snap <- file.path(root, "snap.rds")
  snapshot_run(r, snap)

  e <- readRDS(snap)$engine[["A_vs_B"]]
  expect_true("ma_run_info.json" %in% names(e))   # kept, as NULL
  expect_null(e[["ma_run_info.json"]])

  cmp <- run_compare_script("compare", "--before", snap, "--after", snap)
  out <- paste(cmp$output, collapse = "\n")
  expect_script_fail(cmp)
  expect_match(out, "[A vs B] ma_run_info.json holds no run record", fixed = TRUE)
  expect_match(out, "[A vs B] the engine recorded the contrast as failed", fixed = TRUE)
})

test_that("an empty run record `{}` is reported as missing too", {
  skip_unless_compare_script_can_run()
  root <- withr::local_tempdir()
  r <- make_run(file.path(root, "x"), run_info = "{}")
  snap <- file.path(root, "snap.rds")
  snapshot_run(r, snap)
  cmp <- run_compare_script("compare", "--before", snap, "--after", snap)
  expect_script_fail(cmp)
  expect_match(paste(cmp$output, collapse = "\n"),
               "[A vs B] ma_run_info.json holds no run record", fixed = TRUE)
})

# ---- Codex finding 3: exports matched by exact name ------------------------------

test_that("a stale export whose slug ends in a live slug stays unattributed", {
  skip_unless_compare_script_can_run()
  root <- withr::local_tempdir()
  stale <- "mummichog_summary_A_B.tsv"   # ends in "_B.tsv"; live slug is "B"
  # The stale file differs between the runs: read in as contrast B's export it
  # would be a scientific difference and FAIL; unattributed it is metadata.
  rb <- make_run(file.path(root, "before"), contrasts = c(B = "B"),
                 stray = stats::setNames(list(data.frame(n = 1L)), stale))
  ra <- make_run(file.path(root, "after"), contrasts = c(B = "B"),
                 stray = stats::setNames(list(data.frame(n = 2L)), stale))
  sb <- file.path(root, "before.rds")
  sa <- file.path(root, "after.rds")
  snapshot_run(rb, sb)
  snapshot_run(ra, sa)

  snap <- readRDS(sb)
  expect_setequal(names(snap$exports), c("mummichog_pathway_table_B.csv",
                                         "mummichog_summary_B.csv"))
  expect_identical(snap$unattributed, stale)

  cmp <- run_compare_script("compare", "--before", sb, "--after", sa)
  out <- paste(cmp$output, collapse = "\n")
  expect_script_pass(cmp)
  expect_match(out, paste0("[metadata  ] mummichog_pinned/", stale,
                           ": not R-engine output of any contrast (both)"),
               fixed = TRUE)
  expect_false(grepl("[scientific]", out, fixed = TRUE))
})

# ---- the contrast map is required -----------------------------------------------

test_that("a missing contrasts.tsv, or a missing row in it, FAILS", {
  skip_unless_compare_script_can_run()
  root <- withr::local_tempdir()
  # Label "B" equals its dir "B", so the fallback to the dir name would hide
  # the lost row: only the map check can see it.
  cases <- list(
    gone = list(edit = function(map) unlink(map),
                msg = "contrasts.tsv missing, or without its dir and contrast columns"),
    row  = list(edit = function(map) writeLines("dir\tcontrast", map),
                msg = "contrasts.tsv has no single, non-empty row for 'B'"))
  for (nm in names(cases)) {
    r <- make_run(file.path(root, nm), contrasts = c(B = "B"))
    cases[[nm]]$edit(file.path(r$run, "metabolomics", "mummichog_pinned", "contrasts.tsv"))
    snap <- file.path(root, paste0(nm, ".rds"))
    snapshot_run(r, snap)
    cmp <- run_compare_script("compare", "--before", snap, "--after", snap)
    expect_script_fail(cmp)
    expect_match(paste(cmp$output, collapse = "\n"), cases[[nm]]$msg, fixed = TRUE)
  }
})

# ---- plots: each layer's data ---------------------------------------------------

test_that("a plot differing only in a layer's own data FAILS", {
  skip_unless_compare_script_can_run()
  root <- withr::local_tempdir()
  # Same plot-level data, a different labelled pathway: only the label layer
  # (data = its own subset) differs.
  sb <- file.path(root, "before.rds")
  sa <- file.path(root, "after.rds")
  snapshot_run(make_run(file.path(root, "before"), plot = TRUE, label_rows = 1L), sb)
  snapshot_run(make_run(file.path(root, "after"), plot = TRUE, label_rows = 2L), sa)
  cmp <- run_compare_script("compare", "--before", sb, "--after", sa)
  out <- paste(cmp$output, collapse = "\n")
  expect_script_fail(cmp)
  expect_match(out, "[scientific] sections[A vs B]$plot$plot_layers$layer2:", fixed = TRUE)
  expect_false(grepl("$plot$plot_data", out, fixed = TRUE))
})

# ---- malformed tables (#305) ----------------------------------------------------

test_that("an export TSV split by a line break is compared by bytes, its CSV parsed", {
  skip_unless_compare_script_can_run()
  root <- withr::local_tempdir()
  note <- c("line one\nline two", "plain")   # unquoted in the TSV, as the pipeline writes it
  sb <- file.path(root, "before.rds")
  sa <- file.path(root, "after.rds")
  snapshot_run(make_run(file.path(root, "before"), annotation = note), sb)
  snapshot_run(make_run(file.path(root, "after"), annotation = note), sa)

  snap <- readRDS(sb)
  tbl <- snap$exports[["mummichog_pathway_table_A_vs_B.csv"]]
  expect_identical(nrow(tbl), 2L)                       # one row per record
  expect_identical(tbl[["Original annotation"]], note)  # the line break intact
  expect_length(snap$parse_problems, 0L)                # the broken TSV is never parsed
  expect_true("mummichog_pathway_table_A_vs_B.tsv" %in% names(snap$export_tsv_md5))

  expect_script_pass(run_compare_script("compare", "--before", sb, "--after", sa))

  # A TSV whose bytes changed FAILS, though its CSV twin is unchanged.
  tsv <- file.path(root, "after", "run", "metabolomics", "mummichog_pinned",
                   "mummichog_pathway_table_A_vs_B.tsv")
  cat("trailing line\n", file = tsv, append = TRUE)
  snapshot_run(list(run = file.path(root, "after", "run"),
                    store = file.path(root, "after", "_targets")), sa)
  cmp <- run_compare_script("compare", "--before", sb, "--after", sa)
  expect_script_fail(cmp)
  expect_match(paste(cmp$output, collapse = "\n"),
               "[scientific] export TSV bytes$mummichog_pathway_table_A_vs_B.tsv: value differs",
               fixed = TRUE)
})

test_that("a table with parsing problems FAILS, though both copies match", {
  skip_unless_compare_script_can_run()
  root <- withr::local_tempdir()
  # A ragged row: identical in both runs, so a lenient read would compare
  # two equal misparses and PASS.
  for (f in c("A_vs_B/metaboanalyst/ma_pathway_results.tsv",
              "mummichog_summary_A_vs_B.csv")) {
    r <- make_run(file.path(root, basename(f)))
    path <- file.path(r$run, "metabolomics", "mummichog_pinned", f)
    sep <- if (grepl("\\.csv$", f)) "," else "\t"
    cat(paste("x", "y", "z", "w", sep = sep), "\n", file = path, append = TRUE, sep = "")
    snap <- file.path(root, paste0(basename(f), ".rds"))
    snapshot_run(r, snap)
    cmp <- run_compare_script("compare", "--before", snap, "--after", snap)
    expect_script_fail(cmp)
    out <- paste(cmp$output, collapse = "\n")
    expect_match(out, paste0("] before: ", f, ": "), fixed = TRUE)
    expect_match(out, "parsing problem(s) -- a malformed table is never compared", fixed = TRUE)
  }
})

# ---- every export format is required --------------------------------------------

test_that("a missing CSV twin or plot file FAILS, though the TSVs match", {
  skip_unless_compare_script_can_run()
  root <- withr::local_tempdir()
  gone <- c("mummichog_summary_A_vs_B.csv", "mummichog_pathway_bubble_A_vs_B.pdf")
  r <- make_run(file.path(root, "x"), plot = TRUE, drop = gone)
  snap <- file.path(root, "snap.rds")
  snapshot_run(r, snap)
  cmp <- run_compare_script("compare", "--before", snap, "--after", snap)
  expect_script_fail(cmp)
  expect_match(paste(cmp$output, collapse = "\n"),
               paste0("[A vs B] export(s) missing: ", paste(sort(gone), collapse = ", ")),
               fixed = TRUE)
})

# ---- workbook input table (06v README_input, inside the README sheet) -----------

test_that("the workbook's input table is required, with a row per contrast", {
  skip_unless_compare_script_can_run()
  root <- withr::local_tempdir()
  for (case in list(list(rows = "Other contrast",
                         msg = "workbook input table has no row for: A vs B"),
                    list(rows = character(0),
                         msg = "workbook README has no per-contrast input table"))) {
    r <- make_run(file.path(root, length(case$rows)), input_rows = case$rows)
    snap <- file.path(root, paste0(length(case$rows), ".rds"))
    snapshot_run(r, snap)
    cmp <- run_compare_script("compare", "--before", snap, "--after", snap)
    expect_script_fail(cmp)
    expect_match(paste(cmp$output, collapse = "\n"), case$msg, fixed = TRUE)
  }
})

test_that("a changed input count is a scientific difference, not wording", {
  skip_unless_compare_script_can_run()
  root <- withr::local_tempdir()
  sb <- file.path(root, "before.rds")
  sa <- file.path(root, "after.rds")
  snapshot_run(make_run(file.path(root, "before"), n_input = 2L), sb)
  snapshot_run(make_run(file.path(root, "after"), n_input = 3L), sa)
  cmp <- run_compare_script("compare", "--before", sb, "--after", sa)
  out <- paste(cmp$output, collapse = "\n")
  expect_script_fail(cmp)
  expect_match(out, "[scientific] workbook[README_input]: 'Features in DE table': 1 cell(s)",
               fixed = TRUE)
  expect_false(grepl("[wording   ] workbook[README]", out, fixed = TRUE))
})

# ---- python v2/ tree beside metaboanalyst/ ---------------------------------------

test_that("a python v2/ tree inside a contrast folder is reported, not hidden", {
  skip_unless_compare_script_can_run()
  root <- withr::local_tempdir()
  sb <- file.path(root, "before.rds")
  sa <- file.path(root, "after.rds")
  snapshot_run(make_run(file.path(root, "before"), python_v2 = TRUE), sb)
  snapshot_run(make_run(file.path(root, "after")), sa)
  expect_identical(readRDS(sb)$unattributed, "A_vs_B/v2/")

  # It is not R-engine output, so it is metadata: the R results still PASS.
  cmp <- run_compare_script("compare", "--before", sb, "--after", sa)
  expect_script_pass(cmp)
  expect_match(paste(cmp$output, collapse = "\n"),
               "[metadata  ] mummichog_pinned/A_vs_B/v2/: not R-engine output of any contrast (before only)",
               fixed = TRUE)
})

# ---- zero contrasts -------------------------------------------------------------

test_that("a run with no contrast is snapshotted and FAILS, it does not crash", {
  skip_unless_compare_script_can_run()
  root <- withr::local_tempdir()
  r <- make_run(file.path(root, "x"), contrasts = character(0),
                stray = list("mummichog_summary_old.tsv" = data.frame(n = 1L)))
  snap <- file.path(root, "snap.rds")
  s <- snapshot_run(r, snap)
  out_s <- paste(s$output, collapse = "\n")
  expect_match(out_s, "(0 contrast(s) with engine results)", fixed = TRUE)
  expect_match(out_s, "no contrast has R-engine results", fixed = TRUE)
  expect_identical(readRDS(snap)$unattributed, "mummichog_summary_old.tsv")

  cmp <- run_compare_script("compare", "--before", snap, "--after", snap)
  out <- paste(cmp$output, collapse = "\n")
  expect_script_fail(cmp)
  expect_match(out, "no contrast has R-engine results under mummichog_pinned/", fixed = TRUE)
})
