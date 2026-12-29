# tests/testthat/fixtures/mummichog_ma_parity/compare_engine_removal.R
#
# Before/after check for the removal of the python mummichog engine: the
# MetaboAnalyst-compatible engine's results must not change. It compares two
# complete runs of the R engine on the same config and data: a baseline made
# with code from before the removal, and a run made with the removal branch.
#
#   Rscript compare_engine_removal.R snapshot --run DIR --store DIR --out FILE
#                                             [--contrasts "A_vs_B,C_vs_D"]
#   Rscript compare_engine_removal.R compare --before FILE --after FILE
#                                            [--contrasts "A_vs_B,C_vs_D"]
#                                            [--diff report_text_diff.txt]
#
#   --run    the run directory (Results_<project>_<round>)
#   --store  that run's {targets} store (required: the report sections are read
#            from it)
#   --contrasts  the DE contrast labels the run must hold, comma-separated;
#            checked by both commands when given
#
# The snapshot only READS: files under --run (readr, jsonlite, openxlsx,
# readRDS, readLines) and the sections target from --store (targets::tar_read).
# It loads no pipeline code, so it can be run from any checkout against a run
# made by any commit, including a baseline made before this script existed. It
# writes only --out.
#
# Required outputs. A snapshot lists every required output it did not find, and
# `compare` FAILS when either snapshot misses one, so two runs that both lack
# an output can never PASS. Required for each contrast with engine results:
#   * ma_pathway_results.tsv, mummichog_pathway_enrichment_mummichog.csv,
#     ma_matched_features.tsv, ma_input.tsv, ma_run_info.json, and
#     ma_gsea_results.tsv when the run record says GSEA ran; no ma_failed.json;
#   * the exports, in every format written: mummichog_pathway_table_<slug> and
#     mummichog_summary_<slug>, mummichog_gsea_table_<slug> when GSEA ran, and
#     the three mummichog_evidence_*_<slug> when the section holds evidence,
#     each as .tsv and .csv (the .csv is parsed and compared; the .tsv is
#     compared byte for byte only, as it is not round-trippable, see #305); and
#     mummichog_pathway_bubble_<slug> and mummichog_gsea_scatter_<slug> as .png
#     and .pdf when the section holds that plot;
#   * a non-empty entry in the Shiny payload and in the report sections;
#   * a row in the workbook's per-contrast input table;
#   * exactly one non-empty row in contrasts.tsv (dir -> contrast label);
#   * every table the script parses (engine files, MetaboAnalyst's CSV,
#     contrasts.tsv, export CSVs) parses with zero problems;
# and for the run: at least one contrast, the workbook with its sheets and the
# input table in its README sheet, the HTML report with its Mummichog section,
# the Shiny payload with a `mummichog` key, and the sections target. With
# --contrasts, exactly those contrasts.
#
# What is compared, and as what:
#   required    the list above (both snapshots must be complete);
#   contract    the Shiny payload's top-level key names in order, the names of
#               its mummichog entries in order, and each entry's field names in
#               order with which fields are NULL;
#   scientific  every engine result file per contrast (ORA table, MetaboAnalyst's
#               own CSV, GSEA table, matched features = EC membership, input
#               peak list), the per-contrast exports (Summary, ORA and GSEA
#               tables, evidence at three grains: each CSV parsed, each TSV's
#               bytes), every data sheet of the
#               workbook and the input table in its README sheet (compared as
#               README_input), every table of the payload's mummichog entries and of
#               the report sections, and the data behind each plot (its own
#               data and each layer's built data);
#   provenance  the run record (ma_run_info.json), the section's run record, and
#               the GSEA result's own fields (method, label, settings,
#               deviations, ties, log2err);
#   metadata    titles, slugs, notes, plot labels, the fields a section holds,
#               the engine record mummichog_engine.json, and files under
#               mummichog_pinned/ that belong to no contrast with R-engine
#               results, or sit in a contrast folder beside metaboanalyst/
#               (e.g. a v2/ tree left there by an earlier python run);
#   wording     the workbook README's guide and the HTML report's text.
# Tables are compared cell by cell as text, so a value is either identical or
# reported different; a difference is described by its columns and the number
# of cells, never by its values, so the printed result holds no data.
#
# Expected, intentional differences (not regressions):
#   * metadata: report sections no longer carry `engine` and `polarity`;
#     mummichog_engine.json is no longer written;
#   * wording: the HTML Methods sentence names the R reimplementation instead of
#     "the version-pinned engine"; a run made under another analysis_round also
#     differs in the report's run name and title.
# A required, contract, scientific or provenance difference FAILS (exit 1).
#
# --diff writes the report text lines found in only one run to a local file for
# you to read. It can hold numbers from the report, so it is written to disk,
# never printed.
#
# CI runs this script end to end on synthetic runs:
# tests/testthat/test-mummichog-compare-script.R. Change both together.

suppressPackageStartupMessages({
  library(readr)
  library(jsonlite)
})

SNAPSHOT_FORMAT <- 5L
ENGINE_FILES <- c("ma_pathway_results.tsv", "mummichog_pathway_enrichment_mummichog.csv",
                  "ma_matched_features.tsv", "ma_input.tsv", "ma_run_info.json")
WORKBOOK_SHEETS <- c("README", "Across Contrasts", "Pathway Overview", "ORA Results",
                     "GSEA Results", "EC Evidence", "Feature Evidence")
# 06v writes README_input into the README sheet, below this line.
INPUT_MARKER <- "What entered Mummichog, per contrast"
EVIDENCE_STEMS <- c("mummichog_evidence_pathways", "mummichog_evidence_empirical_compounds",
                    "mummichog_evidence_features")
# Every per-contrast TSV export is <stem>_<slug>.tsv (.mmc_contrast_export_paths
# in R/domain/metabolomics/06e_mummichog_plots.R); kept here because the script
# loads no pipeline code.
EXPORT_STEMS <- c("mummichog_pathway_table", "mummichog_summary", "mummichog_gsea_table",
                  EVIDENCE_STEMS)

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  i <- match(paste0("--", name), args)
  if (is.na(i) || i == length(args)) default else args[[i + 1L]]
}
mode <- if (length(args)) args[[1]] else ""
`%||%` <- function(x, y) if (is.null(x)) y else x
split_csv <- function(x) if (is.null(x)) NULL else trimws(strsplit(x, ",", fixed = TRUE)[[1]])

# Every delimited file is read strictly: its parsing problems (a field split by
# an unquoted line break, a ragged row) are counted under `label`, and any count
# is a required-output problem, so two equally misparsed copies of a table can
# never compare as equal. Only the count is kept, never the offending values.
PARSE_PROBLEMS <- integer(0)
read_strict <- function(f, delim, label) {
  x <- suppressWarnings(readr::read_delim(f, delim = delim,
                                          col_types = readr::cols(.default = "c"),
                                          na = character(), progress = FALSE))
  df <- as.data.frame(x, check.names = FALSE, stringsAsFactors = FALSE)
  n <- nrow(readr::problems(x))
  if (n > 0L) PARSE_PROBLEMS[[label]] <<- n
  df
}

# A ggplot is kept as what defines it: its data and labels. In ggplot2 >= 4 a
# plot is an S7 object whose `$` is ggplot2's own method, so its namespace must
# be loaded here; reading a stored plot does not load it.
strip_plot <- function(x) {
  if (!inherits(x, "ggplot")) return(x)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is needed to read the plots stored in the run (the pipeline's own library has it)")
  }
  # Each layer's built data as well: a layer can bring its own data or mapping
  # (the bubble plot labels its top pathways through a geom_text_repel layer
  # with data = lab_df), which the plot-level data alone does not show.
  layers <- lapply(seq_along(x$layers), function(i)
    as.data.frame(suppressWarnings(ggplot2::layer_data(x, i))))
  list(plot_data = if (is.data.frame(x$data)) as.data.frame(x$data) else NULL,
       plot_layers = stats::setNames(layers, paste0("layer", seq_along(layers))),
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

# The README sheet holds the guide (wording) and, below INPUT_MARKER, the
# per-contrast input table (06v's README_input: what entered the engine), which
# is scientific. Split it out as its own pseudo-sheet so it is compared, and
# required, as such.
split_readme <- function(wb) {
  r <- wb[["README"]]
  if (!is.data.frame(r) || ncol(r) == 0L) return(wb)
  at <- match(INPUT_MARKER, r[[1]])
  if (is.na(at)) return(wb)
  if (at + 1L <= nrow(r)) {
    hdr <- unlist(r[at + 1L, ], use.names = FALSE)
    keep <- !is.na(hdr)
    input <- r[seq.int(at + 2L, length.out = nrow(r) - at - 1L), keep, drop = FALSE]
    names(input) <- hdr[keep]
    rownames(input) <- NULL
    wb[["README_input"]] <- input
  }
  wb[["README"]] <- r[seq_len(at - 1L), , drop = FALSE]
  wb
}

# ---- snapshot ---------------------------------------------------------------

snapshot <- function(run, store, out, expect = NULL) {
  mm_dir <- file.path(run, "metabolomics", "mummichog_pinned")
  snap <- list(format = SNAPSHOT_FORMAT, contrast_map = NULL, engine = list(),
               exports = list(), export_tsv_md5 = list(), parse_problems = integer(0),
               top_files = character(0),
               unattributed = character(0), engine_record = NULL,
               workbook = NULL, payload_contract = NULL, payload = NULL,
               sections = NULL, report_text = NULL)

  if (dir.exists(mm_dir)) {
    # File names only: which exports were written, in every format.
    snap$top_files <- list.files(mm_dir)
    map_file <- file.path(mm_dir, "contrasts.tsv")
    if (file.exists(map_file)) snap$contrast_map <- read_strict(map_file, "\t", "contrasts.tsv")
    for (d in list.dirs(mm_dir, recursive = FALSE)) {
      ma <- file.path(d, "metaboanalyst")
      if (!dir.exists(ma)) {
        snap$unattributed <- c(snap$unattributed, paste0(basename(d), "/"))
        next
      }
      # Anything beside metaboanalyst/ (a python v2/ tree, say) is not R-engine
      # output: reported, never compared.
      other <- setdiff(list.files(d, all.files = TRUE, no.. = TRUE), "metaboanalyst")
      other <- paste0(other, ifelse(dir.exists(file.path(d, other)), "/", ""))
      snap$unattributed <- c(snap$unattributed, file.path(basename(d), other))
      e <- list(files = sort(list.files(ma)))
      for (name in c("ma_pathway_results.tsv", "ma_gsea_results.tsv",
                     "ma_matched_features.tsv", "ma_input.tsv")) {
        if (file.exists(file.path(ma, name))) {
          e[[name]] <- read_strict(file.path(ma, name), "\t",
                                   file.path(basename(d), "metaboanalyst", name))
        }
      }
      csv <- file.path(ma, "mummichog_pathway_enrichment_mummichog.csv")
      if (file.exists(csv)) {
        e$upstream_csv <- read_strict(csv, ",", file.path(basename(d), "metaboanalyst",
                                                          basename(csv)))
      }
      # The run record only: a JSON `null` would read as R NULL and assigning it
      # would drop the element, so its presence is judged from e$files and its
      # content checked in snapshot_problems(). ma_failed.json is judged by
      # presence alone.
      info <- file.path(ma, "ma_run_info.json")
      if (file.exists(info)) {
        e["ma_run_info.json"] <- list(jsonlite::fromJSON(info, simplifyVector = FALSE))
      }
      snap$engine[[basename(d)]] <- e
    }
    rec <- file.path(mm_dir, "mummichog_engine.json")
    if (file.exists(rec)) snap$engine_record <- jsonlite::fromJSON(rec, simplifyVector = FALSE)

    wb <- file.path(mm_dir, "mummichog_results_all_contrasts.xlsx")
    if (file.exists(wb)) {
      if (!requireNamespace("openxlsx", quietly = TRUE)) stop("openxlsx is needed to read ", wb)
      sheets <- openxlsx::getSheetNames(wb)
      snap$workbook <- stats::setNames(lapply(sheets, function(s) {
        x <- openxlsx::read.xlsx(wb, sheet = s, colNames = FALSE)
        if (is.null(x)) data.frame() else as.data.frame(lapply(x, as.character),
                                                          stringsAsFactors = FALSE)
      }), sheets)
      snap$workbook <- split_readme(snap$workbook)
    }
  }

  pl <- Sys.glob(file.path(run, "metabolomics", "shiny_payload_metabolomics_*.rds"))
  if (length(pl) > 1L) stop("more than one Shiny payload under ", file.path(run, "metabolomics"))
  if (length(pl) == 1L) {
    payload <- readRDS(pl)
    snap$payload_contract <- list(
      top = names(payload),
      mummichog_is_null = is.null(payload$mummichog),
      entries = names(payload$mummichog),
      fields = lapply(payload$mummichog, function(e)
        data.frame(field = names(e), is_null = vapply(e, is.null, logical(1)),
                   stringsAsFactors = FALSE, row.names = NULL)))
    snap$payload <- lapply(payload$mummichog, strip_plots)
  }

  if (!is.null(store)) {
    if (!dir.exists(store)) stop("--store '", store, "' is not a directory")
    secs <- targets::tar_read(metab_mummichog_sections, store = store)
    snap$sections <- lapply(secs, strip_plots)
  }

  # Top-level files that belong to a contrast with engine results (by its
  # export slug, the section's own when the sections are there), and the rest.
  slugs <- slugs_of(snap)
  # Exact names, not suffixes: with live slug "B", a stale
  # mummichog_summary_A_B.tsv must stay unattributed.
  live <- if (length(slugs)) {
    as.vector(outer(EXPORT_STEMS, slugs, function(s, g) paste0(s, "_", g, ".tsv")))
  } else character(0)
  if (dir.exists(mm_dir)) {
    for (tsv in list.files(mm_dir, pattern = "\\.tsv$")) {
      if (identical(tsv, "contrasts.tsv")) next
      if (!tsv %in% live) {
        snap$unattributed <- c(snap$unattributed, tsv)
        next
      }
      # An export's TSV is not round-trippable: a field holding a line break is
      # written unquoted and splits its record (#305). So the TSV is compared
      # byte for byte, never parsed, and its CSV twin (quoted where needed) is
      # the table that is parsed and compared.
      snap$export_tsv_md5[[tsv]] <- unname(tools::md5sum(file.path(mm_dir, tsv)))
      csv <- sub("\\.tsv$", ".csv", tsv)
      if (file.exists(file.path(mm_dir, csv))) {
        snap$exports[[csv]] <- read_strict(file.path(mm_dir, csv), ",", csv)
      }
    }
  }
  snap$parse_problems <- PARSE_PROBLEMS

  html <- file.path(run, "report_metabolomics.html")
  if (file.exists(html)) snap$report_text <- report_text(html)

  saveRDS(snap, out)
  problems <- snapshot_problems(snap, expect)
  cat(sprintf("snapshot written: %s (%d contrast(s) with engine results)\n", out,
              length(snap$engine)))
  if (length(snap$unattributed)) {
    cat(sprintf("note: %d file(s) or folder(s) under mummichog_pinned/ are not R-engine output of any contrast\n",
                length(snap$unattributed)))
  }
  if (length(problems)) {
    cat("MISSING required output(s) -- a comparison with this snapshot will fail:\n")
    cat(paste0("  - ", problems, "\n"), sep = "")
  } else {
    cat("all required outputs present\n")
  }
}

# Contrast dir -> DE contrast label (the stage's contrasts.tsv).
label_of <- function(snap, dir) {
  m <- snap$contrast_map
  if (is.data.frame(m) && all(c("dir", "contrast") %in% names(m)) && dir %in% m$dir) {
    m$contrast[match(dir, m$dir)]
  } else dir
}

# Export slug of each contrast with engine results.
slugs_of <- function(snap) {
  vapply(names(snap$engine), function(d) {
    snap$sections[[label_of(snap, d)]]$slug %||% d
  }, character(1), USE.NAMES = FALSE)
}

gsea_ran <- function(e) isTRUE(e[["ma_run_info.json"]]$gsea$ran)

snapshot_problems <- function(snap, expect = NULL) {
  p <- character(0)
  if (!identical(snap$format, SNAPSHOT_FORMAT)) {
    return(sprintf("snapshot format %s, expected %d: take it again with this script",
                   format(snap$format %||% "none"), SNAPSHOT_FORMAT))
  }
  if (length(snap$engine) == 0L) p <- c(p, "no contrast has R-engine results under mummichog_pinned/")
  for (f in names(snap$parse_problems)) {
    p <- c(p, sprintf("%s: %d parsing problem(s) -- a malformed table is never compared",
                      f, snap$parse_problems[[f]]))
  }
  # contrasts.tsv is a stage output, and the only record of the original
  # labels: label_of() falls back to the dir name, so check the map itself.
  m <- snap$contrast_map
  if (length(snap$engine) > 0L) {
    if (!is.data.frame(m) || !all(c("dir", "contrast") %in% names(m))) {
      p <- c(p, "contrasts.tsv missing, or without its dir and contrast columns")
    } else {
      for (d in names(snap$engine)) {
        rows <- which(m$dir == d)
        if (length(rows) != 1L || !nzchar(m$contrast[rows[1]])) {
          p <- c(p, sprintf("contrasts.tsv has no single, non-empty row for '%s'", d))
        }
      }
    }
  }
  labels <- vapply(names(snap$engine), function(d) label_of(snap, d), character(1))
  if (!is.null(expect)) {
    miss <- setdiff(expect, labels)
    extra <- setdiff(labels, expect)
    if (length(miss)) p <- c(p, paste0("expected contrast(s) absent: ", paste(miss, collapse = ", ")))
    if (length(extra)) p <- c(p, paste0("contrast(s) not expected: ", paste(extra, collapse = ", ")))
  }
  for (d in names(snap$engine)) {
    e <- snap$engine[[d]]
    lab <- label_of(snap, d)
    if ("ma_failed.json" %in% e$files) p <- c(p, sprintf("[%s] the engine recorded the contrast as failed", lab))
    need <- c(ENGINE_FILES, if (gsea_ran(e)) "ma_gsea_results.tsv")
    miss <- setdiff(need, e$files)
    if (length(miss)) p <- c(p, sprintf("[%s] engine file(s) missing: %s", lab, paste(miss, collapse = ", ")))
    if ("ma_run_info.json" %in% e$files) {
      ri <- e[["ma_run_info.json"]]
      if (!is.list(ri) || length(ri) == 0L) {
        p <- c(p, sprintf("[%s] ma_run_info.json holds no run record", lab))
      }
    }
    s <- snap$sections[[lab]]
    slug <- s$slug %||% d
    # Every format save_mummichog_exports() writes: tables as TSV + CSV (only
    # the TSV is compared), plots as PNG + PDF when the section holds the plot.
    tables <- c("mummichog_pathway_table", "mummichog_summary",
                if (gsea_ran(e) || !is.null(s$gsea)) "mummichog_gsea_table",
                if (!is.null(s$evidence)) EVIDENCE_STEMS)
    plots <- c(if (!is.null(s$plot)) "mummichog_pathway_bubble",
               if (!is.null(s$gsea_plot)) "mummichog_gsea_scatter")
    exp_needed <- c(outer(paste0(tables, "_", slug), c(".tsv", ".csv"), paste0),
                    if (length(plots)) outer(paste0(plots, "_", slug), c(".png", ".pdf"), paste0))
    miss <- setdiff(exp_needed, snap$top_files)
    if (length(miss)) p <- c(p, sprintf("[%s] export(s) missing: %s", lab, paste(sort(miss), collapse = ", ")))
    # By content, not by name: a named NULL entry is captured as list() (lapply
    # over NULL), so a name check alone would accept it.
    if (!is.null(snap$payload_contract) && length(snap$payload[[lab]]) == 0L) {
      p <- c(p, sprintf("[%s] no entry in the Shiny payload, or an empty one", lab))
    }
    if (!is.null(snap$sections) && length(s) == 0L) {
      p <- c(p, sprintf("[%s] no report section, or an empty one", lab))
    }
  }
  if (is.null(snap$workbook)) {
    p <- c(p, "workbook mummichog_results_all_contrasts.xlsx missing")
  } else {
    miss <- setdiff(WORKBOOK_SHEETS, names(snap$workbook))
    if (length(miss)) p <- c(p, paste0("workbook sheet(s) missing: ", paste(miss, collapse = ", ")))
    inp <- snap$workbook[["README_input"]]
    if (!is.data.frame(inp) || !"Contrast" %in% names(inp)) {
      p <- c(p, "workbook README has no per-contrast input table")
    } else {
      miss <- setdiff(labels, inp$Contrast)
      if (length(miss)) {
        p <- c(p, paste0("workbook input table has no row for: ", paste(miss, collapse = ", ")))
      }
    }
  }
  if (is.null(snap$report_text)) {
    p <- c(p, "HTML report report_metabolomics.html missing")
  } else if (!any(grepl("Mummichog Pathway Analysis", snap$report_text, fixed = TRUE))) {
    p <- c(p, "HTML report has no Mummichog section")
  }
  if (is.null(snap$payload_contract)) {
    p <- c(p, "Shiny payload shiny_payload_metabolomics_*.rds missing")
  } else if (!"mummichog" %in% snap$payload_contract$top || isTRUE(snap$payload_contract$mummichog_is_null)) {
    p <- c(p, "Shiny payload has no mummichog results")
  }
  if (is.null(snap$sections)) p <- c(p, "report sections not read (pass --store)")
  p
}

# ---- comparison --------------------------------------------------------------

# One string per cell, formatted cell by cell (no shared padding), so two
# columns compare equal exactly when their values do.
as_text <- function(v) {
  if (is.list(v)) return(vapply(v, function(x) paste(as.character(unlist(x)),
                                                      collapse = "|"), character(1)))
  # unclass(): built plot data carries classed numerics (mapped_discrete).
  if (is.numeric(v)) return(formatC(as.vector(unclass(v)), digits = 15, format = "g"))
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

compare_contract <- function(a, b) {
  ca <- a$payload_contract
  cb <- b$payload_contract
  if (is.null(ca) || is.null(cb)) return(invisible())   # reported as required
  if (!identical(ca$top, cb$top)) {
    note("payload: top-level keys", "contract", paste0(
      "names or order differ",
      if (length(setdiff(ca$top, cb$top))) paste0("; only before: ", paste(setdiff(ca$top, cb$top), collapse = ", ")) else "",
      if (length(setdiff(cb$top, ca$top))) paste0("; only after: ", paste(setdiff(cb$top, ca$top), collapse = ", ")) else ""))
  }
  if (!identical(ca$mummichog_is_null, cb$mummichog_is_null)) {
    note("payload$mummichog", "contract", "NULL in one payload only")
  }
  if (!identical(ca$entries, cb$entries)) {
    note("payload$mummichog: entry names", "contract", "names or order differ")
  }
  for (ct in union(names(ca$fields), names(cb$fields))) {
    fa <- ca$fields[[ct]]
    fb <- cb$fields[[ct]]
    if (is.null(fa) || is.null(fb)) next                  # entry names reported above
    if (!identical(fa$field, fb$field)) {
      note(sprintf("payload$mummichog[%s]: field names", ct), "contract", "names or order differ")
    } else if (!identical(fa$is_null, fb$is_null)) {
      note(sprintf("payload$mummichog[%s]: NULL fields", ct), "contract", paste0(
        "NULL in one payload only: ", paste(fa$field[fa$is_null != fb$is_null], collapse = ", ")))
    }
  }
}

compare <- function(before, after, expect = NULL, diff_file = NULL) {
  a <- readRDS(before)
  b <- readRDS(after)

  for (side in list(list("before", a), list("after", b))) {
    for (p in snapshot_problems(side[[2]], expect)) note(side[[1]], "required", p)
  }
  compare_contract(a, b)

  for (ct in union(names(a$engine), names(b$engine))) {
    ea <- a$engine[[ct]]
    eb <- b$engine[[ct]]
    if (is.null(ea) || is.null(eb)) {
      note(sprintf("engine[%s]", ct), "scientific", if (is.null(ea)) "only after" else "only before")
      next
    }
    for (k in union(names(ea), names(eb))) {
      cat_k <- if (grepl("\\.json$", k)) "provenance" else "scientific"
      walk(ea[[k]], eb[[k]], sprintf("engine[%s]$%s", ct, k), cat_k)
    }
  }
  walk(a$contrast_map, b$contrast_map, "contrasts.tsv", "scientific")
  walk(a$exports, b$exports, "exports", "scientific")
  walk(a$export_tsv_md5, b$export_tsv_md5, "export TSV bytes", "scientific")
  walk(a$engine_record, b$engine_record, "mummichog_engine.json", "metadata")
  for (u in union(a$unattributed, b$unattributed)) {
    note(paste0("mummichog_pinned/", u), "metadata",
         sprintf("not R-engine output of any contrast (%s)",
                 if (u %in% a$unattributed && u %in% b$unattributed) "both"
                 else if (u %in% a$unattributed) "before only" else "after only"))
  }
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
          walk(ea[[k]]$plot_layers, eb[[k]]$plot_layers, paste0(path, "$plot_layers"), "scientific")
          walk(ea[[k]]$plot_labels, eb[[k]]$plot_labels, paste0(path, "$plot_labels"), "metadata")
        } else {
          walk(ea[[k]], eb[[k]], path, field_category(k))
        }
      }
    }
  }
  ta <- a$report_text
  tb <- b$report_text
  if (!is.null(ta) && !is.null(tb)) {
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

  order_cat <- c("required", "contract", "scientific", "provenance", "metadata", "wording")
  cat(sprintf("compared %d contrast(s): %d difference(s) or problem(s)\n",
              length(union(names(a$engine), names(b$engine))), nrow(results)))
  if (nrow(results)) {
    r <- results[order(match(results$category, order_cat)), ]
    for (i in seq_len(nrow(r))) {
      cat(sprintf("[%-10s] %s: %s\n", r$category[i], r$path[i], r$detail[i]))
    }
  }
  bad <- results$category %in% c("required", "contract", "scientific", "provenance")
  if (any(bad)) {
    cat(sprintf("\nFAIL: %d required, contract, scientific or provenance item(s).\n", sum(bad)))
    quit(status = 1)
  }
  cat("\nPASS: both runs complete; no contract, scientific or provenance difference.",
      "Review any metadata or wording lines above against the expected list in",
      "this script's header.\n")
}

if (identical(mode, "snapshot")) {
  if (is.null(opt("run")) || is.null(opt("out")) || is.null(opt("store"))) {
    stop("snapshot needs --run, --store and --out")
  }
  snapshot(opt("run"), opt("store"), opt("out"), expect = split_csv(opt("contrasts")))
} else if (identical(mode, "compare")) {
  if (is.null(opt("before")) || is.null(opt("after"))) stop("compare needs --before and --after")
  compare(opt("before"), opt("after"), expect = split_csv(opt("contrasts")),
          diff_file = opt("diff"))
} else {
  stop("usage: compare_engine_removal.R snapshot --run DIR --store DIR --out FILE [--contrasts A,B]\n",
       "       compare_engine_removal.R compare --before FILE --after FILE [--contrasts A,B] [--diff FILE]")
}
