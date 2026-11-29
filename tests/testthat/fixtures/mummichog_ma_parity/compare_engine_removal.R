# tests/testthat/fixtures/mummichog_ma_parity/compare_engine_removal.R
#
# Before/after check for the removal of the python mummichog engine: the
# MetaboAnalyst-compatible engine's results must not change. Run it on a real
# run of the R engine, once with the code before the removal and once after.
#
#   1. On the commit before the removal, run the pipeline, then snapshot:
#        Rscript tests/testthat/fixtures/mummichog_ma_parity/compare_engine_removal.R \
#            snapshot --run /path/Results_<project>_<round> --out before.rds \
#            [--store /path/to/targets/store]
#   2. On the removal branch, run the pipeline again on the same config and
#      output directory (the stage reruns), then snapshot to after.rds.
#   3. Compare:
#        Rscript tests/testthat/fixtures/mummichog_ma_parity/compare_engine_removal.R \
#            compare --before before.rds --after after.rds --diff report_text_diff.txt
#
# The snapshot reads only the run's own files (and, with --store, the report
# sections from the {targets} store) with base R, readr, jsonlite, openxlsx and
# targets -- no pipeline function -- so the same script reads both runs the
# same way.
#
# What is compared, and as what:
#   scientific  every engine result file per contrast (ORA table, MetaboAnalyst's
#               own CSV, GSEA table, matched features = EC membership, input
#               peak list), every TSV export (Summary, ORA and GSEA tables,
#               evidence at three grains), every data sheet of the workbook,
#               and every table of the Shiny payload's mummichog entries and of
#               the report sections, plus the data behind each plot;
#   provenance  the run record (ma_run_info.json) and the GSEA result's own
#               fields (method, label, settings, deviations, ties, log2err);
#   metadata    titles, slugs, notes, plot labels, the fields a section holds,
#               the engine record mummichog_engine.json;
#   wording     the workbook README and the HTML report's text.
# Tables are compared cell by cell as text, so a value is either identical or
# reported different; a difference is described by its columns and the number
# of cells, never by its values, so the printed result holds no data.
#
# Expected, intentional differences (not regressions):
#   * metadata: report sections no longer carry `engine` and `polarity`;
#     mummichog_engine.json is no longer written, and the stage removes one
#     that names the R engine;
#   * wording: the HTML Methods sentence names the R reimplementation instead of
#     "the version-pinned engine".
# Any scientific or provenance difference is a regression: the script exits 1.
#
# --diff writes the report text lines found in only one run to a local file for
# you to read. It can hold numbers from the report, so it is written to disk,
# never printed.

suppressPackageStartupMessages({
  library(readr)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  i <- match(paste0("--", name), args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}
mode <- if (length(args)) args[[1]] else ""

read_chr_tsv <- function(f) {
  as.data.frame(readr::read_tsv(f, col_types = readr::cols(.default = "c"),
                                na = character(), progress = FALSE),
                check.names = FALSE, stringsAsFactors = FALSE)
}

# A ggplot is kept as what defines it: its data and labels.
strip_plot <- function(x) {
  if (!inherits(x, "ggplot")) return(x)
  list(plot_data = if (is.data.frame(x$data)) as.data.frame(x$data) else NULL,
       plot_labels = x$labels)
}
strip_plots <- function(entry) lapply(entry, strip_plot)

report_text <- function(html_file) {
  html <- paste(readLines(html_file, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  html <- gsub("(?s)<script.*?</script>|<style.*?</style>", " ", html, perl = TRUE)
  html <- gsub("(?i)</?(p|div|h[1-6]|li|tr|br|summary|details|table)[^>]*>", "\n", html, perl = TRUE)
  txt <- gsub("<[^>]+>", " ", html)
  txt <- gsub("[ \t]+", " ", unlist(strsplit(txt, "\n", fixed = TRUE)))
  txt <- trimws(txt)
  txt[nzchar(txt)]
}

snapshot <- function(run, out, store = NULL) {
  mm_dir <- file.path(run, "metabolomics", "mummichog_pinned")
  if (!dir.exists(mm_dir)) stop("no mummichog output under ", mm_dir)
  snap <- list(engine = list(), exports = list(), workbook = NULL,
               engine_record = NULL, payload = NULL, sections = NULL,
               report_text = NULL)

  for (d in list.dirs(mm_dir, recursive = FALSE)) {
    ma <- file.path(d, "metaboanalyst")
    if (!dir.exists(ma)) next
    f <- function(name) file.path(ma, name)
    e <- list()
    for (name in c("ma_pathway_results.tsv", "ma_gsea_results.tsv",
                   "ma_matched_features.tsv", "ma_input.tsv")) {
      if (file.exists(f(name))) e[[name]] <- read_chr_tsv(f(name))
    }
    csv <- f("mummichog_pathway_enrichment_mummichog.csv")
    if (file.exists(csv)) {
      e$upstream_csv <- utils::read.csv(csv, colClasses = "character",
                                        check.names = FALSE)
    }
    for (name in c("ma_run_info.json", "ma_failed.json")) {
      if (file.exists(f(name))) {
        e[[name]] <- jsonlite::fromJSON(f(name), simplifyVector = FALSE)
      }
    }
    snap$engine[[basename(d)]] <- e
  }

  for (tsv in list.files(mm_dir, pattern = "\\.tsv$", full.names = TRUE)) {
    snap$exports[[basename(tsv)]] <- read_chr_tsv(tsv)
  }
  rec <- file.path(mm_dir, "mummichog_engine.json")
  if (file.exists(rec)) snap$engine_record <- jsonlite::fromJSON(rec, simplifyVector = FALSE)

  wb <- file.path(mm_dir, "mummichog_results_all_contrasts.xlsx")
  if (file.exists(wb) && requireNamespace("openxlsx", quietly = TRUE)) {
    sheets <- openxlsx::getSheetNames(wb)
    snap$workbook <- stats::setNames(lapply(sheets, function(s) {
      x <- openxlsx::read.xlsx(wb, sheet = s, colNames = FALSE)
      if (is.null(x)) data.frame() else as.data.frame(lapply(x, as.character),
                                                        stringsAsFactors = FALSE)
    }), sheets)
  }

  pl <- Sys.glob(file.path(run, "metabolomics", "shiny_payload_metabolomics_*.rds"))
  if (length(pl) == 1L) {
    payload <- readRDS(pl)
    snap$payload <- lapply(payload$mummichog, strip_plots)
  } else if (length(pl) > 1L) {
    stop("more than one Shiny payload under ", file.path(run, "metabolomics"))
  }

  if (!is.null(store)) {
    secs <- targets::tar_read(metab_mummichog_sections, store = store)
    snap$sections <- lapply(secs, strip_plots)
  }

  html <- file.path(run, "report_metabolomics.html")
  if (file.exists(html)) snap$report_text <- report_text(html)

  saveRDS(snap, out)
  cat(sprintf("snapshot written: %s (%d contrast(s), %d export table(s)%s%s%s)\n", out,
              length(snap$engine), length(snap$exports),
              if (!is.null(snap$workbook)) ", workbook" else "",
              if (!is.null(snap$payload)) ", Shiny payload" else "",
              if (!is.null(snap$sections)) ", sections" else ""))
}

# ---- comparison --------------------------------------------------------------

# One string per cell, formatted cell by cell (no shared padding), so two
# columns compare equal exactly when their values do.
as_text <- function(v) {
  if (is.list(v)) return(vapply(v, function(x) paste(as.character(unlist(x)),
                                                      collapse = "|"), character(1)))
  if (is.numeric(v)) return(formatC(v, digits = 15, format = "g"))
  as.character(v)
}

describe_df <- function(a, b) {
  if (identical(a, b)) return(NULL)
  bits <- character(0)
  if (nrow(a) != nrow(b)) bits <- c(bits, sprintf("rows %d -> %d", nrow(a), nrow(b)))
  only_a <- setdiff(names(a), names(b))
  only_b <- setdiff(names(b), names(a))
  if (length(only_a)) bits <- c(bits, paste0("columns only before: ", paste(only_a, collapse = ", ")))
  if (length(only_b)) bits <- c(bits, paste0("columns only after: ", paste(only_b, collapse = ", ")))
  if (!identical(intersect(names(a), names(b)), intersect(names(b), names(a)))) {
    bits <- c(bits, "column order differs")
  }
  if (nrow(a) == nrow(b)) {
    for (cl in intersect(names(a), names(b))) {
      n <- sum(as_text(a[[cl]]) != as_text(b[[cl]]), na.rm = TRUE) +
        sum(xor(is.na(a[[cl]]), is.na(b[[cl]])))
      if (n > 0) bits <- c(bits, sprintf("'%s': %d cell(s)", cl, n))
      else if (!identical(class(a[[cl]]), class(b[[cl]]))) {
        bits <- c(bits, sprintf("'%s': type %s -> %s", cl, class(a[[cl]])[1],
                                class(b[[cl]])[1]))
      }
    }
  }
  if (!length(bits)) bits <- "attributes or row names differ"
  paste(bits, collapse = "; ")
}

results <- data.frame(path = character(), category = character(),
                      detail = character(), stringsAsFactors = FALSE)
note <- function(path, category, detail) {
  results[nrow(results) + 1L, ] <<- list(path, category, detail)
}

walk <- function(a, b, path, category) {
  if (is.null(a) && is.null(b)) return(invisible())
  if (is.null(a) || is.null(b)) {
    note(path, category, if (is.null(a)) "only after" else "only before")
    return(invisible())
  }
  if (is.data.frame(a) && is.data.frame(b)) {
    d <- describe_df(a, b)
    if (!is.null(d)) note(path, category, d)
    return(invisible())
  }
  if (is.list(a) && is.list(b) && !is.null(names(a)) && !is.null(names(b))) {
    for (k in union(names(a), names(b))) walk(a[[k]], b[[k]], paste0(path, "$", k), category)
    return(invisible())
  }
  if (!identical(a, b)) {
    note(path, category, if (length(a) != length(b))
      sprintf("length %d -> %d", length(a), length(b)) else "value differs")
  }
}

# The category of a payload or section field.
field_category <- function(field) {
  if (field %in% c("title", "subtitle", "slug", "evidence_note",
                   "evidence_log2fc_note", "p_cutoff", "de_contrast",
                   "engine", "polarity")) return("metadata")
  if (field %in% c("ma_info")) return("provenance")
  "scientific"
}

compare <- function(before, after, diff_file = NULL) {
  a <- readRDS(before)
  b <- readRDS(after)

  for (ct in union(names(a$engine), names(b$engine))) {
    ea <- a$engine[[ct]]
    eb <- b$engine[[ct]]
    for (k in union(names(ea), names(eb))) {
      cat_k <- if (grepl("\\.json$", k)) "provenance" else "scientific"
      walk(ea[[k]], eb[[k]], sprintf("engine[%s]$%s", ct, k), cat_k)
    }
  }
  walk(a$exports, b$exports, "exports", "scientific")
  walk(a$engine_record, b$engine_record, "mummichog_engine.json", "metadata")
  for (s in union(names(a$workbook), names(b$workbook))) {
    walk(a$workbook[[s]], b$workbook[[s]], sprintf("workbook[%s]", s),
         if (identical(s, "README")) "wording" else "scientific")
  }
  for (src in c("payload", "sections")) {
    for (ct in union(names(a[[src]]), names(b[[src]]))) {
      ea <- a[[src]][[ct]]
      eb <- b[[src]][[ct]]
      for (k in union(names(ea), names(eb))) {
        path <- sprintf("%s[%s]$%s", src, ct, k)
        if (identical(k, "gsea") && is.list(ea[[k]]) && is.list(eb[[k]])) {
          walk(ea[[k]]$table, eb[[k]]$table, paste0(path, "$table"), "scientific")
          walk(ea[[k]][setdiff(names(ea[[k]]), "table")],
               eb[[k]][setdiff(names(eb[[k]]), "table")], path, "provenance")
        } else if (is.list(ea[[k]]) && !is.data.frame(ea[[k]]) &&
                   all(c("plot_data", "plot_labels") %in% names(ea[[k]]))) {
          walk(ea[[k]]$plot_data, eb[[k]]$plot_data, paste0(path, "$plot_data"), "scientific")
          walk(ea[[k]]$plot_labels, eb[[k]]$plot_labels, paste0(path, "$plot_labels"), "metadata")
        } else {
          walk(ea[[k]], eb[[k]], path, field_category(k))
        }
      }
    }
  }
  ta <- a$report_text
  tb <- b$report_text
  if (!is.null(ta) || !is.null(tb)) {
    gone  <- setdiff(ta, tb)
    added <- setdiff(tb, ta)
    if (length(gone) || length(added)) {
      note("report_metabolomics.html (text)", "wording",
           sprintf("%d line(s) only before, %d only after", length(gone), length(added)))
      if (!is.null(diff_file)) {
        writeLines(c("# only before", gone, "", "# only after", added), diff_file)
      }
    }
  }

  cat(sprintf("compared %d contrast(s): %d difference(s)\n",
              length(union(names(a$engine), names(b$engine))), nrow(results)))
  if (nrow(results)) {
    results <- results[order(match(results$category,
                                   c("scientific", "provenance", "metadata", "wording"))), ]
    for (i in seq_len(nrow(results))) {
      cat(sprintf("[%-10s] %s: %s\n", results$category[i], results$path[i],
                  results$detail[i]))
    }
  }
  bad <- results$category %in% c("scientific", "provenance")
  if (any(bad)) {
    cat(sprintf("\nFAIL: %d scientific or provenance difference(s).\n", sum(bad)))
    quit(status = 1)
  }
  cat("\nPASS: no scientific or provenance difference. Review any metadata or",
      "wording lines above against the expected list in this script's header.\n")
}

if (identical(mode, "snapshot")) {
  run <- opt("run")
  out <- opt("out")
  if (is.null(run) || is.null(out)) stop("snapshot needs --run and --out")
  snapshot(run, out, store = opt("store"))
} else if (identical(mode, "compare")) {
  if (is.null(opt("before")) || is.null(opt("after"))) {
    stop("compare needs --before and --after")
  }
  compare(opt("before"), opt("after"), diff_file = opt("diff"))
} else {
  stop("usage: compare_engine_removal.R snapshot --run DIR --out FILE [--store DIR]\n",
       "       compare_engine_removal.R compare --before FILE --after FILE [--diff FILE]")
}
