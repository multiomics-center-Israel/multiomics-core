# R/domain/metabolomics/06t_mummichog_presentation.R
#
# Presentation layer for the mummichog report and the mummichog workbook.
#
# The report sections (06e) already hold every result a reader needs: the ORA
# table, the GSEA table, the evidence (06f / 06s) and the Summary (06h). The
# Summary and the ORA table are also the Shiny app's contract
# (07_shiny_export.R, docs/SHINY_PAYLOAD_HANDOFF.md), so their columns and
# values are left exactly as they are. This file builds the reader-facing
# versions BESIDE them, from the same objects:
#
#   build_mummichog_overview()     every pathway of a contrast, one row each,
#                                  with each test's raw and adjusted p-value
#                                  and its evidence level spelled out;
#   build_mummichog_ora_detail()   the complete ORA table with every engine
#                                  column under a name that says what it is;
#   mmc_input_counts()             what entered the engine for a contrast, read
#                                  from its run record and the DE results;
#   mmc_gsea_evidence_shown()      which pathways the report's GSEA Evidence
#                                  tab shows, shared with the overview so the
#                                  two cannot disagree;
#   .mmc_evidence_level()          the one rule that turns a raw and an
#                                  adjusted p-value into "adjusted" /
#                                  "nominal" / "none" / "absent", shared by the
#                                  overview, the across-contrast view (06u) and
#                                  the workbook (06v).
#
# Nothing here computes a statistic, a significance decision of the engine, or
# an evidence count: the overview is built ON build_mummichog_summary() (same
# ranking, same identified-metabolite join, same evidence rules) and relabels
# it, and the input counts are the engine's own recorded counts.


#' Evidence level of one test from its raw and adjusted p-values
#'
#' The single rule the report, the across-contrast view and the workbook use
#' to say how strong a pathway's evidence is in one test:
#' \describe{
#'   \item{`"adjusted"`}{nominal (below) AND adjusted p (Holm for ORA, BH FDR
#'     for GSEA) < `fdr`;}
#'   \item{`"nominal"`}{raw p < `p_cutoff` but not adjusted-significant;}
#'   \item{`"none"`}{the pathway has a result but is not nominal;}
#'   \item{`"absent"`}{the pathway has no result in this test.}
#' }
#' "Adjusted" is a subset of "nominal" on purpose: the Summary (06h) decides
#' whether a pathway carries a Mummichog signal, and whether its ORA evidence
#' is shown, by raw p < `p_cutoff` alone. With a `p_cutoff` below `fdr`, a
#' pathway could otherwise read "adjusted" here while the Summary calls it
#' "No nominal Mummichog signal". An adjusted value that is NA (e.g. a pathway
#' GSEA tested without a p-value) can never give `"adjusted"`.
#'
#' @param p        Raw p-values.
#' @param adj      Adjusted p-values (same length; NA allowed).
#' @param p_cutoff Nominal threshold (`mummichog.p_cutoff`).
#' @param fdr      Adjusted-p threshold.
#' @return Character vector of levels, same length as `p`.
#' @noRd
.mmc_evidence_level <- function(p, adj, p_cutoff, fdr = .MMC_SUMMARY_FDR) {
  p   <- suppressWarnings(as.numeric(p))
  adj <- suppressWarnings(as.numeric(adj))
  if (length(adj) == 0L) adj <- rep(NA_real_, length(p))
  out <- rep("none", length(p))
  nominal <- !is.na(p) & p < p_cutoff
  out[nominal] <- "nominal"
  out[nominal & !is.na(adj) & adj < fdr] <- "adjusted"
  out[is.na(p)] <- "absent"
  out
}

# Summary labels (06h) -> the reader-facing wording. Keyed by 06h's own labels
# so the meaning is decided there once; an unknown label stops rather than
# passing through unexplained.
.MMC_INTERPRETATION_LABELS <- c(
  "No nominal Mummichog signal" = "No nominal Mummichog signal",
  "Not comparable"              = "Not comparable (no shared pathway ID)",
  "Confirms identified signal"  = "Also supported by identified-metabolite enrichment",
  "Mummichog-only candidate"    = "Mummichog-only hypothesis")

#' Map 06h labels to their reader-facing wording, refusing unknown ones
#' @param x   Labels from `build_mummichog_summary()`.
#' @param map Named character vector, 06h label -> wording.
#' @return Character vector.
#' @noRd
.mmc_relabel <- function(x, map) {
  bad <- setdiff(unique(x[!is.na(x)]), names(map))
  if (length(bad) > 0L) {
    .mmc_stop("no reader-facing wording for Summary label(s) ",
              paste0("'", bad, "'", collapse = ", "), ".")
  }
  unname(map[x])
}

#' Reader-facing wording of the identified-metabolite support column
#' @param x `Identified-metabolite support` values from 06h.
#' @param fdr Adjusted-p threshold the support was judged at.
#' @return Character vector.
#' @noRd
.mmc_identified_wording <- function(x, fdr = .MMC_SUMMARY_FDR) {
  out <- x
  out[x == "Not comparable"] <- "Not comparable (no shared pathway ID)"
  out[x == "Not tested"]     <- "Not in this contrast's identified-metabolite results"
  out[x == "None"]           <- sprintf("Tested; none at FDR < %g", fdr)
  methods <- !x %in% c("Not comparable", "Not tested", "None") & !is.na(x)
  out[methods] <- sprintf("%s (FDR < %g)", x[methods], fdr)
  out
}

# Column names of the overview, fixed so the report, the workbook and the
# across-contrast view address the same columns.
.MMC_OVERVIEW_COLS <- c(
  "Pathway", "Pathway ID",
  "ORA status", "ORA raw p", "ORA Holm-adjusted p",
  "GSEA status", "GSEA raw p", "GSEA BH FDR",
  "ORA overlap ECs (Sig.EC)", "Features in overlap ECs",
  "Annotation agreement (ECs)", "ORA evidence", "GSEA evidence",
  "Identified-metabolite enrichment", "Interpretation",
  "Nominal Mummichog signal", "ORA raw p type")

#' Build the reader-facing overview of one contrast's mummichog results
#'
#' Every pathway with an ORA or GSEA result, one row each, in the Summary's
#' ranking (the smaller raw p of ORA and GSEA first). It is built on
#' `build_mummichog_summary()` called for every pathway, so the first
#' `.MMC_SUMMARY_TOP_N` rows are exactly the Summary's rows, and the
#' identified-metabolite join and the evidence rules are the Summary's own.
#' What it adds is wording and the values the Summary does not carry:
#'
#' \itemize{
#'   \item each test's status (`.mmc_evidence_level()`), with ORA's raw p and
#'     its Holm-adjusted p (MetaboAnalyst-compatible engine) and GSEA's raw p
#'     and BH FDR in separate columns;
#'   \item a pathway absent from the ORA table had no significant EC (the
#'     engine reports only pathways with one), so it reads "No significant EC
#'     overlap", never "Not tested";
#'   \item `ORA overlap ECs (Sig.EC)` and `Features in overlap ECs` only for
#'     pathways nominal in ORA, so a GSEA-only pathway is never shown ORA
#'     evidence; the feature count includes features that are not significant
#'     and features that matched no pathway candidate themselves;
#'   \item `GSEA evidence`, where the pathway's GSEA Evidence is: in the
#'     report's GSEA Evidence tab (`mmc_gsea_evidence_shown()`), or only under
#'     Advanced / Downloads (beyond the tab's limit, not nominal, or without a
#'     GSEA p-value). It names the exports only when the evidence exists, and
#'     otherwise says why there is none: GSEA not run, the legacy method, the
#'     evidence not built, or the pathway not tested by GSEA.
#' }
#'
#' @param ora_table   The section's ORA table (`build_mummichog_pathway_table()`).
#' @param gsea_table  The GSEA result table, or NULL when GSEA did not run.
#' @param evidence    The section's evidence, or NULL.
#' @param pathway_ids Model pathway name -> id.
#' @param identified  Result of `mmc_identified_support()`.
#' @param library_ids Result of `mmc_identified_pathway_library()`.
#' @param p_cutoff    Nominal threshold.
#' @param evidence_note Why evidence was not built, or NULL.
#' @param gsea_evidence The section's GSEA Evidence
#'   (`build_mummichog_ma_gsea_evidence()`), or NULL.
#' @param gsea_evidence_note Why the GSEA Evidence was not built, or NULL.
#' @param gsea_method The GSEA method that ran (`"fgsea"` or
#'   `"metaboanalyst_legacy"`), or NULL when unknown.
#' @param fdr         Adjusted-p threshold.
#' @return A data.frame with columns `.MMC_OVERVIEW_COLS`; zero rows when there
#'   are no pathway results.
#' @examples
#' ora <- data.frame(Pathway = c("a", "b"), Overlap = c(2, 1),
#'                   "Pathway size" = c(5, 4), "Enrichment ratio" = c(0.4, 0.25),
#'                   p.value = c(0.01, 0.3), check.names = FALSE)
#' build_mummichog_overview(ora)
build_mummichog_overview <- function(ora_table, gsea_table = NULL,
                                     evidence = NULL, pathway_ids = NULL,
                                     identified = NULL,
                                     library_ids = character(0),
                                     p_cutoff = 0.05,
                                     evidence_note = NULL,
                                     gsea_evidence = NULL,
                                     gsea_evidence_note = NULL,
                                     gsea_method = NULL,
                                     fdr = .MMC_SUMMARY_FDR) {
  base <- build_mummichog_summary(
    ora_table, gsea_table = gsea_table, evidence = evidence,
    pathway_ids = pathway_ids, identified = identified,
    library_ids = library_ids, p_cutoff = p_cutoff, fdr = fdr,
    top_n = .Machine$integer.max)
  n <- nrow(base)
  at <- if (is.data.frame(ora_table)) match(base$Pathway, ora_table$Pathway) else
    rep(NA_integer_, n)
  col_at <- function(col) {
    if (!is.data.frame(ora_table) || !col %in% names(ora_table)) {
      return(rep(NA_real_, n))
    }
    suppressWarnings(as.numeric(ora_table[[col]][at]))
  }
  ora_p   <- base[["ORA p.value"]]
  holm    <- col_at("adj.p Holm FET")
  overlap <- col_at("Overlap")
  gsea_p  <- base[["GSEA P.Value"]]
  gsea_q  <- base[["GSEA padj"]]

  ora_lvl  <- .mmc_evidence_level(ora_p, holm, p_cutoff, fdr)
  gsea_lvl <- .mmc_evidence_level(gsea_p, gsea_q, p_cutoff, fdr)
  ora_status <- c(adjusted = sprintf("Holm-adjusted p < %g", fdr),
                  nominal  = sprintf("Nominal (raw p < %g)", p_cutoff),
                  none     = "Not nominal",
                  absent   = "No significant EC overlap (not in ORA table)")[ora_lvl]
  gsea_status <- if (!is.data.frame(gsea_table)) rep("GSEA not run", n) else
    c(adjusted = sprintf("BH FDR < %g", fdr),
      nominal  = sprintf("Nominal (raw p < %g)", p_cutoff),
      none     = "Not nominal",
      absent   = "Not tested by GSEA")[gsea_lvl]
  # A pathway in the GSEA table without a p-value was tested; "absent" above
  # only means its p is missing, so name the real state.
  if (is.data.frame(gsea_table)) {
    gsea_status[is.na(gsea_p) & base$Pathway %in% gsea_table$Pathway] <-
      .MMC_GSEA_P_UNAVAILABLE
  }

  ora_nom  <- ora_lvl %in% c("adjusted", "nominal")
  gsea_nom <- gsea_lvl %in% c("adjusted", "nominal")
  feats    <- base[["Supporting features"]]
  ev <- rep("—", n)
  ev[ora_nom & !is.na(feats)] <- "See ORA Evidence"
  ev[ora_nom & is.na(feats)]  <- if (is.null(evidence_note))
    "Not available" else "Not available: evidence not built (see ORA Evidence)"
  ev[!ora_nom & gsea_nom] <- "GSEA-only signal: no ORA evidence shown"

  # Where each pathway's GSEA Evidence is, from the same rule the report's tab
  # uses; the exports are named only when the evidence exists.
  gev <- if (!is.data.frame(gsea_table)) {
    rep("GSEA not run", n)
  } else if (is.null(gsea_evidence)) {
    # Only pathways GSEA tested could have had GSEA Evidence.
    legacy <- !is.null(gsea_method) && !identical(gsea_method, "fgsea")
    out <- rep("Not tested by GSEA", n)
    out[base$Pathway %in% gsea_table$Pathway] <-
      if (legacy) "Not built for the legacy GSEA method" else if (is.null(gsea_evidence_note))
        "Not available" else "Not available: GSEA Evidence not built (see GSEA Evidence)"
    out
  } else {
    tested <- base$Pathway %in% gsea_evidence$pathway_summary$Pathway
    out <- rep("Not tested by GSEA", n)
    out[tested & is.na(gsea_p)] <- "No GSEA p-value: see Advanced / Downloads"
    out[tested & !is.na(gsea_p) & !gsea_nom] <- "Not nominal: see Advanced / Downloads"
    out[tested & gsea_nom] <- sprintf(
      "Beyond the %d shown: see Advanced / Downloads", .MMC_GSEA_EVIDENCE_SHOWN_MAX)
    out[base$Pathway %in% mmc_gsea_evidence_shown(gsea_evidence, p_cutoff, fdr)] <-
      "See GSEA Evidence"
    out
  }

  agree <- base[["Annotation agreement"]]
  agree[!ora_nom] <- "—"

  data.frame(
    check.names = FALSE, stringsAsFactors = FALSE,
    "Pathway"                    = base$Pathway,
    "Pathway ID"                 = base[["Pathway ID"]],
    "ORA status"                 = unname(ora_status),
    "ORA raw p"                  = ora_p,
    "ORA Holm-adjusted p"        = holm,
    "GSEA status"                = unname(gsea_status),
    "GSEA raw p"                 = gsea_p,
    "GSEA BH FDR"                = gsea_q,
    "ORA overlap ECs (Sig.EC)"   = ifelse(ora_nom, overlap, NA_real_),
    "Features in overlap ECs"    = ifelse(ora_nom, feats, NA_real_),
    "Annotation agreement (ECs)" = agree,
    "ORA evidence"               = ev,
    "GSEA evidence"              = gev,
    "Identified-metabolite enrichment" =
      .mmc_identified_wording(base[["Identified-metabolite support"]], fdr),
    "Interpretation"             = .mmc_relabel(base[["Mummichog contribution"]],
                                                .MMC_INTERPRETATION_LABELS),
    "Nominal Mummichog signal"   = base[["Nominal Mummichog signal"]],
    "ORA raw p type"             = rep("FET", n)
  )
}

#' Which columns of a mummichog presentation table are p-values and counts
#'
#' The report's table helper shows p-values in scientific notation only when
#' it recognises them by name, and rounds every other number to 2 decimals.
#' The presentation tables name their columns for what they hold ("ORA raw p
#' (FET)", "Holm-adjusted FET", "GSEA BH FDR"), so this names them for it: a
#' FET of 3e-5 must not display as 0.00, and an EC count as 3.00.
#'
#' @param df A presentation table (overview, detailed ORA table, input counts,
#'   across-contrast view).
#' @return `list(pval, int)`: numeric columns holding p-values, and numeric
#'   columns holding whole numbers only.
#' @examples
#' mmc_dt_column_formats(data.frame("ORA raw p" = 3e-5, "ECs" = 3,
#'                                  check.names = FALSE))
mmc_dt_column_formats <- function(df) {
  if (!is.data.frame(df)) return(list(pval = character(0), int = character(0)))
  num <- names(df)[vapply(df, is.numeric, logical(1))]
  pval <- num[grepl("(raw p|Holm-adjusted|BH FDR|^ORA p \\(|p-value|p\\.value|adj\\.p|^P\\.Value$|^padj$)",
                    num, ignore.case = TRUE)]
  whole <- vapply(num, function(cl) {
    v <- df[[cl]][!is.na(df[[cl]])]
    length(v) > 0 && all(is.finite(v) & v == round(v))
  }, logical(1))
  list(pval = pval, int = setdiff(num[whole], pval))
}

# The most pathways the report's GSEA Evidence tab shows; the rest are under
# Advanced / Downloads and in the exports.
.MMC_GSEA_EVIDENCE_SHOWN_MAX <- 25L

#' Which pathways the report's GSEA Evidence tab shows
#'
#' The pathways of the GSEA Evidence whose GSEA raw p is nominal (below
#' `p_cutoff`, `.mmc_evidence_level()`), ordered by raw p and then by name, at
#' most `max_n`. A pathway without a GSEA p-value is never nominal, so it is
#' left to Advanced / Downloads and the exports. The one rule the tab and the
#' overview's `GSEA evidence` column share.
#'
#' @param gsea_evidence The section's GSEA Evidence, or NULL.
#' @param p_cutoff      Nominal threshold (`mummichog.p_cutoff`).
#' @param fdr           Adjusted-p threshold (does not change which are shown).
#' @param max_n         The most pathways shown.
#' @return Character vector of pathway names, in display order.
#' @examples
#' ev <- list(pathway_summary = data.frame(
#'   Pathway = c("a", "b", "c"), "GSEA raw p" = c(0.2, 0.01, NA),
#'   "GSEA BH FDR" = c(0.3, 0.05, NA), check.names = FALSE))
#' mmc_gsea_evidence_shown(ev, p_cutoff = 0.05)
mmc_gsea_evidence_shown <- function(gsea_evidence, p_cutoff,
                                    fdr = .MMC_SUMMARY_FDR,
                                    max_n = .MMC_GSEA_EVIDENCE_SHOWN_MAX) {
  ps <- gsea_evidence$pathway_summary
  if (!is.data.frame(ps) || nrow(ps) == 0L) return(character(0))
  p <- suppressWarnings(as.numeric(ps[["GSEA raw p"]]))
  nom <- .mmc_evidence_level(p, ps[["GSEA BH FDR"]], p_cutoff, fdr) %in%
    c("adjusted", "nominal")
  pw <- as.character(ps$Pathway)[nom]
  utils::head(pw[order(p[nom], pw, method = "radix")], max_n)
}

#' Display order of one pathway's ECs in the report's GSEA Evidence tab
#'
#' Display only: the evidence tables and the GSEA ranking are untouched.
#' Leading-edge ECs come first, then the pathway's other ranked ECs. Within
#' each group, ECs follow the enrichment's direction: by signed EC score
#' descending for a positive enrichment score, ascending for a negative one,
#' so the ECs nearest the end of the ranking that carries the pathway come
#' first. EC id breaks ties. When the direction is unavailable (no ES, or an
#' ES of 0) each group is ordered by EC id.
#'
#' @param ec_table One pathway's rows of the GSEA Evidence `ec_table` (with
#'   `EmpiricalCompound`, `In leading edge` and `EC score`).
#' @param es       The pathway's enrichment score (`ES`), or NA.
#' @return Integer row order.
#' @examples
#' et <- data.frame(EmpiricalCompound = c("E1", "E2", "E3"),
#'                  "In leading edge" = c(FALSE, TRUE, TRUE),
#'                  "EC score" = c(5, 1, 3), check.names = FALSE)
#' mmc_gsea_evidence_ec_order(et, es = 0.4)   # E3, E2, E1
mmc_gsea_evidence_ec_order <- function(ec_table, es) {
  le    <- as.logical(ec_table[["In leading edge"]])
  score <- suppressWarnings(as.numeric(ec_table[["EC score"]]))
  id    <- as.character(ec_table$EmpiricalCompound)
  es    <- suppressWarnings(as.numeric(es))
  key <- if (length(es) == 1L && !is.na(es) && es != 0) -sign(es) * score else
    rep(0, length(score))
  order(!le, key, id, method = "radix")
}

#' Compact display of the overview for the HTML Summary
#'
#' One readable cell per test, so the Summary fits a page: ORA as
#' "<status> · FET p = … · Holm = …", GSEA as "<status> · p = … · FDR = …".
#' The numeric columns stay in the overview (and the workbook).
#'
#' @param overview Rows of `build_mummichog_overview()`.
#' @return A data.frame for `make_dt()`.
#' @noRd
mmc_overview_display <- function(overview) {
  fmt <- function(x) ifelse(is.na(x), NA_character_, formatC(x, digits = 2, format = "g"))
  ora_type <- overview[["ORA raw p type"]]
  ora <- ifelse(is.na(overview[["ORA raw p"]]), overview[["ORA status"]],
                paste0(overview[["ORA status"]], " · ", ora_type, " p = ",
                       fmt(overview[["ORA raw p"]]),
                       ifelse(is.na(overview[["ORA Holm-adjusted p"]]), "",
                              paste0(" · Holm = ", fmt(overview[["ORA Holm-adjusted p"]])))))
  gsea <- ifelse(is.na(overview[["GSEA raw p"]]), overview[["GSEA status"]],
                 paste0(overview[["GSEA status"]], " · p = ", fmt(overview[["GSEA raw p"]]),
                        " · FDR = ", fmt(overview[["GSEA BH FDR"]])))
  data.frame(
    check.names = FALSE, stringsAsFactors = FALSE,
    "Pathway"                    = overview$Pathway,
    "ORA"                        = ora,
    "GSEA"                       = gsea,
    "ORA overlap ECs"            = overview[["ORA overlap ECs (Sig.EC)"]],
    "Features in overlap ECs"    = overview[["Features in overlap ECs"]],
    "Annotation agreement (ECs)" = overview[["Annotation agreement (ECs)"]],
    "GSEA evidence"              = overview[["GSEA evidence"]],
    "Identified-metabolite enrichment" = overview[["Identified-metabolite enrichment"]],
    "Interpretation"             = overview$Interpretation
  )
}

#' The complete ORA table with every engine column named for what it holds
#'
#' Every column of the engine's pathway table (06n), in its own row order: the
#' EC counts the test uses, the compound counts (`Hits.*`, putative compound
#' matches, not identified metabolites), each p-value and its Holm adjustment,
#' and the overlap EC ids. Values are copied, never recomputed.
#'
#' @param pathways  The contrast's pathway table as read by the stage readers.
#' @param ora_table The section's ORA table (`build_mummichog_pathway_table()`).
#' @return A data.frame, or NULL when there is no ORA table.
#' @examples
#' build_mummichog_ora_detail(NULL, NULL)
build_mummichog_ora_detail <- function(pathways, ora_table) {
  if (!is.data.frame(ora_table) || nrow(ora_table) == 0L) return(NULL)
  pw <- pathways[order(pathways$ma_rank), , drop = FALSE]
  num <- function(col) if (col %in% names(pw)) suppressWarnings(as.numeric(pw[[col]])) else
    rep(NA_real_, nrow(pw))
  data.frame(
    check.names = FALSE, stringsAsFactors = FALSE,
    "Pathway"                                   = as.character(pw$pathway),
    "Pathway ID"                                = as.character(pw$pathway_id),
    "MetaboAnalyst row order"                   = num("ma_rank"),
    "ORA overlap ECs (Sig.EC)"                  = num("Sig.EC"),
    "ECs in pathway (Total.EC)"                 = num("Total.EC"),
    "Expected overlap ECs"                      = num("Expected"),
    "Pathway compounds in model (Pathway total)" = num("Pathway total"),
    "Putative compound matches, all ECs (Hits.total)" = num("Hits.total"),
    "Putative compound matches, overlap ECs (Hits.sig)" = num("Hits.sig"),
    "ORA raw p (FET)"                           = num("FET"),
    "ORA raw p (EASE)"                          = num("EASE"),
    "ORA p (Gamma-adjusted FET)"                = num("Gamma"),
    "ORA p (empirical)"                         = num("Empirical"),
    "Permutations with p <= FET (Emp.Hits)"     = num("Emp.Hits"),
    "Holm-adjusted FET"                         = num("Holm_adj_FET"),
    "Holm-adjusted EASE"                        = num("Holm_adj_EASE"),
    "Holm-adjusted Gamma"                       = num("Holm_adj_Gamma"),
    "Overlap EC IDs"                            = as.character(pw$ec_hits %||% NA_character_)
  )
}

#' What entered the mummichog engine for one contrast
#'
#' Read, never recomputed: the engine's own counts from its run record
#' (`ma_run_info.json`), the size of the contrast's DE table, and the
#' dataset-wide number of features passing the overall DE selection
#' (`pass_any_contrast`), which is reported so that it is not mistaken for the
#' mummichog input. A count the run record does not hold is NA.
#'
#' The last three columns say which features the run was about, from the run
#' record's `population`: mummichog's identification levels, the main
#' analysis's, and whether mummichog's statistics were computed on its own
#' population or are the main analysis's. NA for a run record without one, and
#' for input that has no identification levels.
#'
#' @param pathways The contrast's pathway table (carries `attr(, "ma_info")`).
#' @param de_table The contrast's DE table, the one mummichog used, or NULL.
#' @param de_res   The main analysis's DE results (for
#'   `summary_df$pass_any_contrast`), or NULL.
#' @return A one-row data.frame.
#' @examples
#' mmc_input_counts(NULL, NULL, NULL)
mmc_input_counts <- function(pathways, de_table, de_res) {
  info <- attr(pathways, "ma_info")
  ct   <- info$counts %||% list()
  pop  <- info$population %||% list()
  levels_text <- function(x) {
    x <- unlist(x)
    if (length(x) == 0L) NA_character_ else paste(x, collapse = ", ")
  }
  num1 <- function(x) if (is.null(x) || length(x) != 1L) NA_real_ else
    suppressWarnings(as.numeric(x))
  at_de <- if (is.data.frame(de_table)) nrow(de_table) else NA_real_
  given <- num1(ct$features_given)
  sdf <- if (is.list(de_res) && !is.data.frame(de_res)) de_res$summary_df else NULL
  data.frame(
    check.names = FALSE, stringsAsFactors = FALSE,
    "Features at DE (this contrast)"              = at_de,
    "Passed to the engine"                        = given,
    "Not passed (missing m/z, RT, p or statistic)" = at_de - given,
    "Removed: m/z out of range"                   = num1(ct$removed_out_of_range),
    "Removed: duplicate m/z"                      = num1(ct$removed_duplicate_mz),
    "Features retained for Mummichog analysis"    = num1(ct$features_kept),
    "ORA significant features (raw DE p ≤ cutoff)" = num1(ct$significant_features),
    # The cutoff the engine recorded for this contrast, not today's config.
    "Significance rule"                           = if (is.null(info$params$p_cutoff))
      NA_character_ else sprintf("raw DE p ≤ %s", info$params$p_cutoff),
    "Empirical compounds"                         = num1(ct$empirical_compounds),
    "Significant ECs"                             = num1(ct$significant_ecs),
    "Pathways tested"                             = num1(ct$pathways_tested),
    "Pathways in ORA table"                       = num1(ct$pathways_reported),
    "Features in DE results (all contrasts)"      = if (is.data.frame(sdf)) nrow(sdf) else NA_real_,
    "Passing overall DE selection (pass_any_contrast; not the Mummichog input)" =
      if (is.data.frame(sdf) && "pass_any_contrast" %in% names(sdf))
        sum(sdf$pass_any_contrast == 1, na.rm = TRUE) else NA_real_,
    "Mummichog feature population (identification levels)"     = levels_text(pop$levels),
    "Main analysis feature population (identification levels)" = levels_text(pop$main_levels),
    "Mummichog statistics computed on" =
      if (is.na(levels_text(pop$levels))) NA_character_
      else if (isTRUE(pop$independent)) "Mummichog population (own normalization and DE)"
      else "Main analysis population (its normalization and DE)"
  )
}
