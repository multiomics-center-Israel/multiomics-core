# R/domain/metabolomics/06w_mummichog_ma_gsea_evidence.R
#
# GSEA Evidence for the MetaboAnalyst-compatible mummichog engine: for every
# pathway the default GSEA (fgsea) tested, every ranked EC of the pathway and
# every measured feature in it, with three facts kept apart:
#
#   ranked membership      the EC is in the pathway's `EmpiricalCompounds`
#                          (the pathway's ECs with a finite score, the ones
#                          fgsea tested);
#   leading-edge membership  the EC is in that pathway's
#                          `Leading-edge EmpiricalCompounds` (per pathway, from
#                          the GSEA result);
#   score determination    the feature's statistic is its EC's score
#                          (`determines_ec_score`, per (EC, feature), persisted
#                          by the engine in ma_matched_features.tsv, #458 PR 1).
#
# None is inferred from another. The EC score and the flag are read from the
# file, never recomputed from exported statistics: results written before they
# existed get no GSEA Evidence and a note saying to re-run the mummichog stage.
#
# The ORA evidence (06s) is separate and unchanged. This file reuses its
# reader, its model check and the shared assembler, `.mmc_assemble_evidence()`
# (06f), which gives the same candidate rule and annotation agreement; the
# assembler is handed each tested pathway's ranked ECs instead of its
# significant ones. The ORA-only columns of its pathway summary (overlap,
# detected pathway size, enrichment ratio, "Supporting" counts) are replaced by
# GSEA ones.
#
# Nothing here changes a GSEA or ORA result: the tables are read, checked and
# joined.

# The export file stems of the three GSEA Evidence tables (06e writes and
# clears them by name, as for the ORA evidence).
.MMC_GSEA_EVIDENCE_STEMS <- c("mummichog_gsea_evidence_pathways",
                              "mummichog_gsea_evidence_empirical_compounds",
                              "mummichog_gsea_evidence_features")

# The GSEA table columns the evidence reads.
.MMC_GSEA_EVIDENCE_COLS <- c("Pathway", "EmpiricalCompounds",
                             "Leading-edge EmpiricalCompounds", "Tested size",
                             "ES", "NES", "P.Value", "padj")


#' Read the EC score provenance a contrast's matches carry
#'
#' Reads `ec_score` and `determines_ec_score` from `ma_matched_features.tsv`,
#' where the engine wrote them from the computation itself (#458). `ec_score` is
#' read as text and converted with base `as.numeric()`: readr's own double
#' parser does not always give back the value written, and base R does.
#'
#' @param files One contrast's files (found by name).
#' @return `NULL` when the file has neither column (results written before
#'   they existed: provenance unavailable, never reconstructed). Otherwise one
#'   row per (EC, feature): `EID`, `feature_id`, `ec_score` (numeric, exact)
#'   and `determines_ec_score` (logical). Stops when the provenance is malformed
#'   or inconsistent: one column without the other, a score that is not a
#'   number, a flag that is not TRUE or FALSE, an EC whose score differs between
#'   its matches, a flag that differs between one feature's matches in one EC,
#'   a TRUE flag on a score that is not finite, or an EC with a finite score
#'   and no determining feature.
#' @examples
#' \dontrun{
#' read_mummichog_ma_ec_score_provenance(files_for_one_contrast)
#' }
read_mummichog_ma_ec_score_provenance <- function(files) {
  f <- files[basename(files) == .MMC_MA_FEATURES_FILE]
  if (length(f) == 0L) {
    .mmc_stop("this contrast has no '", .MMC_MA_FEATURES_FILE, "' among its ",
              "MetaboAnalyst-compatible result files.")
  }
  m <- as.data.frame(readr::read_tsv(
    f[[1]], show_col_types = FALSE, progress = FALSE, na = c("", "NA"),
    col_types = readr::cols(.default = readr::col_character())),
    stringsAsFactors = FALSE)
  cols <- c("ec_score", "determines_ec_score")
  have <- cols %in% names(m)
  if (!any(have)) return(NULL)

  bad <- .mmc_ma_provenance_bad
  if (!all(have)) bad(paste0("only '", cols[have], "' is present"))
  ec  <- m$Empirical.Compound
  fid <- m$feature_id
  if (is.null(ec) || is.null(fid) || anyNA(ec) || anyNA(fid)) {
    bad("a match has no EC or feature id")
  }
  txt   <- m$ec_score
  score <- suppressWarnings(as.numeric(txt))
  if (any(is.na(score) & !is.na(txt) & txt != "NaN")) {
    bad("an ec_score is not a number")
  }
  if (anyNA(m$determines_ec_score) ||
      !all(m$determines_ec_score %in% c("TRUE", "FALSE"))) {
    bad("a determines_ec_score is not TRUE or FALSE")
  }
  flag <- m$determines_ec_score == "TRUE"

  constant <- function(x, g) all(vapply(split(x, g), function(v)
    length(unique(v)) == 1L, logical(1)))
  key <- paste(ec, fid, sep = "\u001f")
  if (!constant(score, ec)) bad("an EC's ec_score differs between its matches")
  if (!constant(flag, key)) {
    bad("one feature's determines_ec_score differs between its matches in one EC")
  }
  if (any(flag & !is.finite(score))) {
    bad("a feature is flagged as determining a score that is not finite")
  }
  finite_ec <- unique(ec[is.finite(score)])
  undetermined <- setdiff(finite_ec, unique(ec[flag]))
  if (length(undetermined) > 0L) {
    bad(paste0("an EC with a finite score has no determining feature, e.g. ",
               undetermined[[1]]))
  }

  first <- !duplicated(key)
  data.frame(EID = ec[first], feature_id = fid[first],
             ec_score = score[first], determines_ec_score = flag[first],
             stringsAsFactors = FALSE)
}

#' Refuse EC score provenance that is malformed or inconsistent
#'
#' The one wording of every such refusal, so a reader can tell it from
#' provenance that is simply absent.
#'
#' @param what What is wrong, in a few words.
#' @return Does not return; stops.
#' @noRd
.mmc_ma_provenance_bad <- function(what) {
  .mmc_stop("the EC score provenance in '", .MMC_MA_FEATURES_FILE, "' is ",
            "malformed or inconsistent (", what, "), so GSEA Evidence is not ",
            "built. It is never repaired or reconstructed: re-run the mummichog ",
            "stage to rewrite it. The ORA and GSEA results are unaffected.")
}

#' Check the EC score provenance against the engine's own input statistics
#'
#' Validates, never repairs: every matched (EC, feature) has provenance; each
#' EC's score is exactly the signed maximum of its retained features'
#' statistics; and each feature's flag is exactly
#' `is.finite(ec_score) & statistic == ec_score`. The statistics are the ones
#' the engine was given (`ma_input.tsv`, read as text and converted with base
#' `as.numeric()` by `read_mummichog_ma_evidence_inputs()`), compared without
#' rounding or tolerance. The features in `feat` are the ones the engine kept
#' (after its m/z range and duplicate filters, over both polarities in mixed
#' mode), since only they are in `ma_matched_features.tsv`.
#'
#' @param prov Output of `read_mummichog_ma_ec_score_provenance()`.
#' @param feat The `feat` frame of `read_mummichog_ma_evidence_inputs()`.
#' @return `invisible(TRUE)`; stops through `.mmc_ma_provenance_bad()`.
#' @noRd
.mmc_ma_check_provenance_inputs <- function(prov, feat) {
  pkey <- paste(prov$EID, prov$feature_id, sep = "\u001f")
  fkey <- paste(feat$EID, feat$feature_id, sep = "\u001f")
  if (!setequal(pkey, fkey)) {
    .mmc_ma_provenance_bad("a matched feature has no EC score provenance")
  }
  stat <- feat$statistic[match(pkey, fkey)]
  if (!all(is.finite(stat))) {
    .mmc_ma_provenance_bad("a matched feature's input statistic is not a finite number")
  }
  ec_max <- vapply(split(stat, prov$EID), max, numeric(1))
  score  <- prov$ec_score[match(names(ec_max), prov$EID)]
  # A missing or NaN score compares as NA and is refused with the rest.
  off <- names(ec_max)[!((score == unname(ec_max)) %in% TRUE)]
  if (length(off) > 0L) {
    .mmc_ma_provenance_bad(sprintf(
      "the ec_score of %s is not the largest statistic of its features", off[[1]]))
  }
  want <- is.finite(prov$ec_score) & stat == prov$ec_score
  wrong <- which(prov$determines_ec_score != want)
  if (length(wrong) > 0L) {
    k <- wrong[[1]]
    .mmc_ma_provenance_bad(sprintf(
      "%s in %s is flagged %s, but its input statistic %s its EC score",
      prov$feature_id[[k]], prov$EID[[k]], prov$determines_ec_score[[k]],
      if (want[[k]]) "equals" else "differs from"))
  }
  invisible(TRUE)
}

#' Trace the evidence behind a MetaboAnalyst-compatible GSEA result
#'
#' For every pathway the default GSEA (fgsea) tested, including pathways without
#' a p-value and pathways whose leading edge is empty: every ranked EC of the
#' pathway, its pathway-matching candidates and every measured feature in it,
#' through the shared assembler of the ORA evidence (`.mmc_assemble_evidence()`,
#' 06f), so the candidate rule and the annotation agreement are the same. Added
#' to its tables, and never inferred from one another: whether the EC is in the
#' pathway's leading edge (read from the GSEA result, never from a rounded ES),
#' the EC's score and whether each feature determines it (read from the
#' persisted provenance, `read_mummichog_ma_ec_score_provenance()`).
#'
#' Refuses (stops) rather than return evidence it cannot vouch for:
#' \itemize{
#'   \item a GSEA result of the legacy method, whose leading edge is read back
#'     through the wrong names (xia-lab/MetaboAnalystR#381);
#'   \item results without the provenance columns (written before they
#'     existed): the mummichog stage must be re-run. Nothing is reconstructed;
#'   \item malformed or inconsistent provenance, including provenance that
#'     disagrees with the engine's input statistics: an EC score that is not
#'     exactly the signed maximum of its retained features' statistics, or a
#'     flag that is not exactly `statistic == EC score`
#'     (`.mmc_ma_check_provenance_inputs()`). Nothing is repaired;
#'   \item the model checks of the ORA evidence (no model, or not the one the
#'     contrast was analysed with), and an untraceable feature
#'     (`read_mummichog_ma_evidence_inputs()`);
#'   \item a GSEA table that disagrees with the provenance: a pathway listed
#'     twice, an EC listed twice in one pathway, a leading edge outside its
#'     pathway's ECs, a pathway whose ECs do not number its `Tested size`, a
#'     pathway EC that is not ranked (no finite score), a ranked universe or
#'     matched-EC count that is not the one the run recorded (or a run record
#'     that lacks either count), or ECs the assembler cannot trace (an EC with
#'     no candidate in the pathway).
#' }
#'
#' @param pathways One contrast's pathway table from
#'   `read_mummichog_ma_pathways()` (carries `attr(, "ma_info")` and
#'   `attr(, "ma_gsea")`).
#' @param files    That contrast's files.
#' @param model    Model index from `mmc_load_model_pathways()`.
#' @param annot    Normalised annotations from `normalize_metab_annotation()`.
#' @param de_table Optional DE table for the contrast (`feature_id`, `logFC`).
#' @param model_sha256 sha256 of the model file `model` was read from;
#'   defaults to the one `mmc_load_model_pathways()` attaches.
#' @param contrast Contrast label, used only in the log2FC note.
#' @return A list, with `attr(, "log2fc_note")` as in the ORA evidence:
#'   \describe{
#'     \item{pathway_summary}{One row per tested pathway, ordered by GSEA raw p
#'       (pathways without one last): `ES`, `NES`, `GSEA raw p`, `GSEA BH FDR`,
#'       `GSEA p-value available`, `Tested size`, `Leading edge tie-sensitive`
#'       (TRUE when the run recorded that the pathway's enrichment score can
#'       depend on the order of tied ECs, and so can its leading edge; NA when
#'       the run recorded no tie summary), then counts at separate grains:
#'       ranked ECs, distinct ranked features and ranked feature-EC links;
#'       leading-edge ECs, distinct leading-edge features and leading-edge
#'       feature-EC links; distinct score-determining leading-edge features;
#'       and the annotation agreement of the ranked ECs and their feature-EC
#'       links.}
#'     \item{ec_table}{One row per (pathway, ranked EC): the ORA evidence's EC
#'       columns plus `In leading edge`, `EC score` and
#'       `Score-determining features` (features of the EC whose statistic is
#'       its score).}
#'     \item{feature_table}{One row per (pathway, ranked EC, feature): the ORA
#'       evidence's feature columns plus `In leading edge` (the EC's),
#'       `EC score` and `Determines EC score`.}
#'   }
#' @examples
#' \dontrun{
#' gev <- build_mummichog_ma_gsea_evidence(pw, files, model, annot, de_tbl)
#' }
build_mummichog_ma_gsea_evidence <- function(pathways, files, model, annot,
                                             de_table = NULL,
                                             model_sha256 = attr(model, "sha256"),
                                             contrast = NULL) {
  g <- attr(pathways, "ma_gsea")
  if (!.mmc_is_ma_table(pathways) || is.null(g) || !is.data.frame(g$table)) {
    .mmc_stop("this contrast has no GSEA result of the MetaboAnalyst-",
              "compatible engine.")
  }
  if (!identical(g$method, "fgsea")) {
    .mmc_stop(.mmc_gsea_evidence_legacy_note())
  }
  prov <- read_mummichog_ma_ec_score_provenance(files)
  if (is.null(prov)) {
    .mmc_stop("the matched-feature table ('", .MMC_MA_FEATURES_FILE, "') has ",
              "no EC score provenance (ec_score, determines_ec_score): it was ",
              "written before the engine recorded which features set each EC's ",
              "score. That is not reconstructed from the exported statistics. ",
              "Re-run the mummichog stage to get GSEA Evidence; the ORA and ",
              "GSEA results are unaffected.")
  }
  .mmc_ma_check_evidence_model(pathways, model, model_sha256)
  inp <- read_mummichog_ma_evidence_inputs(files, de_table = de_table)
  .mmc_ma_check_provenance_inputs(prov, inp$feat)

  tab  <- g$table
  fail <- function(what) {
    .mmc_stop("the GSEA result does not agree with the matched features and ",
              "their EC score provenance (", what, "), so GSEA Evidence is not ",
              "built. The ORA and GSEA results are unaffected.")
  }
  miss <- setdiff(.MMC_GSEA_EVIDENCE_COLS, names(tab))
  if (length(miss) > 0L) {
    fail(paste0("the GSEA table lacks ", paste(miss, collapse = ", ")))
  }
  pw <- as.character(tab$Pathway)
  if (nrow(tab) == 0L || anyNA(pw) || anyDuplicated(pw) > 0L) {
    fail("its pathways are missing or not unique")
  }
  sets <- lapply(as.character(tab$EmpiricalCompounds), .mmc_split_cell, sep = ";")
  lead <- lapply(as.character(tab[["Leading-edge EmpiricalCompounds"]]),
                 .mmc_split_cell, sep = ";")
  ranked <- unique(prov$EID[is.finite(prov$ec_score)])
  size <- suppressWarnings(as.numeric(tab[["Tested size"]]))
  for (i in seq_along(pw)) {
    if (anyDuplicated(sets[[i]]) > 0L || anyDuplicated(lead[[i]]) > 0L) {
      fail(sprintf("pathway '%s' lists an EC twice", pw[[i]]))
    }
    if (!all(lead[[i]] %in% sets[[i]])) {
      fail(sprintf("the leading edge of '%s' holds an EC outside the pathway",
                   pw[[i]]))
    }
    if (is.na(size[[i]]) || length(sets[[i]]) != size[[i]]) {
      fail(sprintf("'%s' lists %d EC(s) but its Tested size is %s", pw[[i]],
                   length(sets[[i]]), format(size[[i]])))
    }
    off <- setdiff(sets[[i]], ranked)
    if (length(off) > 0L) {
      fail(sprintf("'%s' lists %s, which has no finite EC score", pw[[i]],
                   off[[1]]))
    }
  }
  # Every run record with EC score provenance also records both counts (they
  # predate it), so a missing or malformed one is refused, not skipped.
  count <- function(key) {
    x <- g[[key]]
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0 ||
        x != round(x)) {
      fail(sprintf("the run record's GSEA %s is missing or not a count", key))
    }
    as.numeric(x)
  }
  if (length(ranked) != count("n_positions")) {
    fail(sprintf("%d EC(s) have a finite score but the run recorded %s ranked",
                 length(ranked), format(g[["n_positions"]])))
  }
  if (length(unique(prov$EID)) != count("n_ec")) {
    fail(sprintf("%d EC(s) were matched but the run recorded %s",
                 length(unique(prov$EID)), format(g[["n_ec"]])))
  }
  pkey <- paste(prov$EID, prov$feature_id, sep = "\u001f")

  # The assembler's interface, unchanged: each tested pathway with its ranked
  # ECs and its GSEA p-value. Its ORA-only columns are replaced below.
  pw_in <- data.frame(pathway = pw, overlap_size = NA_real_,
                      pathway_size = NA_real_, P.Value = tab$P.Value,
                      stringsAsFactors = FALSE, check.names = FALSE)
  ev <- .mmc_assemble_evidence(pw_in, sets,
                               cand_by_ec = split(inp$cand, inp$cand$EID),
                               feat_by_ec = split(inp$feat, inp$feat$EID),
                               model = model, annot = annot)
  if (is.null(ev)) fail("no tested pathway's ECs could be traced")
  et <- ev$ec_table
  ft <- ev$feature_table
  for (i in seq_along(pw)) {
    got <- et$EmpiricalCompound[et$Pathway == pw[[i]]]
    if (length(got) != length(sets[[i]]) || !setequal(got, sets[[i]])) {
      fail(sprintf(paste0("the ECs traced for '%s' are not its ranked ECs: an ",
                          "EC has no candidate in the pathway or no feature"),
                   pw[[i]]))
    }
  }

  in_lead <- function(p, e) {
    vapply(seq_along(p), function(k) e[[k]] %in% lead[[match(p[[k]], pw)]],
           logical(1))
  }
  et_le  <- in_lead(et$Pathway, et$EmpiricalCompound)
  ft_le  <- in_lead(ft$Pathway, ft$EmpiricalCompound)
  hit    <- match(paste(ft$EmpiricalCompound, ft$Feature, sep = "\u001f"), pkey)
  ft_det <- prov$determines_ec_score[hit]
  et_det <- vapply(seq_len(nrow(et)), function(k)
    sum(ft_det[ft$Pathway == et$Pathway[[k]] &
                 ft$EmpiricalCompound == et$EmpiricalCompound[[k]]]),
    numeric(1))

  et <- .mmc_insert_cols(et, "EmpiricalCompound", list(
    "In leading edge" = et_le,
    "EC score"        = prov$ec_score[match(et$EmpiricalCompound, prov$EID)]))
  et <- .mmc_insert_cols(et, "# Features", list(
    "Score-determining features" = et_det))
  ft <- .mmc_insert_cols(ft, "EmpiricalCompound", list("In leading edge" = ft_le))
  ft <- .mmc_insert_cols(ft, "Feature statistic (MetaboAnalyst input)", list(
    "EC score"            = prov$ec_score[hit],
    "Determines EC score" = ft_det))
  rownames(et) <- NULL
  rownames(ft) <- NULL

  ps <- ev$pathway_summary
  at <- match(ps$Pathway, pw)
  per <- function(fun) vapply(ps$Pathway, fun, numeric(1), USE.NAMES = FALSE)
  n_distinct <- function(x) as.numeric(length(unique(x)))
  ties <- g$ties
  sensitive <- if (is.list(ties) && !is.null(ties$tie_sensitive_pathways)) {
    ps$Pathway %in% as.character(unlist(ties$tie_sensitive_pathways))
  } else {
    rep(NA, nrow(ps))
  }
  # Counts at separate grains, each named for what it counts: ECs, distinct
  # measured features (a feature can sit in several ECs) and feature-EC links
  # (rows of the feature table).
  summary_df <- data.frame(
    check.names = FALSE, stringsAsFactors = FALSE,
    "Pathway"                       = ps$Pathway,
    "ES"                            = tab$ES[at],
    "NES"                           = tab$NES[at],
    "GSEA raw p"                    = tab$P.Value[at],
    "GSEA BH FDR"                   = tab$padj[at],
    "GSEA p-value available"        = !is.na(tab$P.Value[at]),
    "Tested size"                   = size[at],
    "Leading edge tie-sensitive"    = sensitive,
    "Ranked ECs"                    = per(function(p) sum(et$Pathway == p)),
    "Ranked features"               = per(function(p) n_distinct(ft$Feature[ft$Pathway == p])),
    "Ranked feature-EC links"       = per(function(p) sum(ft$Pathway == p)),
    "Leading-edge ECs"              = per(function(p) sum(et$Pathway == p & et_le)),
    "Leading-edge features"         = per(function(p)
      n_distinct(ft$Feature[ft$Pathway == p & ft_le])),
    "Leading-edge feature-EC links" = per(function(p) sum(ft$Pathway == p & ft_le)),
    "Score-determining leading-edge features" = per(function(p)
      n_distinct(ft$Feature[ft$Pathway == p & ft_le & ft_det])),
    "Ranked ECs Match"                    = ps[["ECs Match"]],
    "Ranked ECs Conflict"                 = ps[["ECs Conflict"]],
    "Ranked ECs Mixed"                    = ps[["ECs Mixed"]],
    "Ranked ECs Not assessed"             = ps[["ECs Not assessed"]],
    "Ranked feature-EC links Match"        = ps[["feature-EC links Match"]],
    "Ranked feature-EC links Conflict"     = ps[["feature-EC links Conflict"]],
    "Ranked feature-EC links Not assessed" = ps[["feature-EC links Not assessed"]])
  rownames(summary_df) <- NULL

  out <- list(pathway_summary = summary_df, ec_table = et, feature_table = ft)
  attr(out, "log2fc_note") <- .mmc_ma_log2fc_note(de_table, ft, contrast)
  out
}

#' Why GSEA Evidence is not built for the legacy GSEA method
#' @return One sentence.
#' @noRd
.mmc_gsea_evidence_legacy_note <- function() {
  paste0("GSEA Evidence is built only for the default GSEA method (fgsea). ",
         "This contrast's GSEA used gsea_method: metaboanalyst_legacy, whose ",
         "leading edge is read back through the wrong names ",
         "(xia-lab/MetaboAnalystR#381), so it cannot say which ECs carry a ",
         "pathway's signal.")
}

#' Insert named columns after one column of a data frame
#'
#' @param df    A data frame.
#' @param after Name of the column the new ones follow.
#' @param cols  Named list of columns, each of length `nrow(df)`.
#' @return `df` with the columns inserted, in the order given.
#' @noRd
.mmc_insert_cols <- function(df, after, cols) {
  nm <- names(df)
  k  <- match(after, nm)
  for (n in names(cols)) df[[n]] <- cols[[n]]
  df[, c(nm[seq_len(k)], names(cols), nm[-seq_len(k)]), drop = FALSE]
}

#' Build one MetaboAnalyst-compatible section's GSEA Evidence, or say why not
#'
#' The GSEA counterpart of `mmc_ma_section_evidence()`: a refusal or error
#' becomes a warning and a reason the report can show, so the evidence never
#' disappears silently, and the ORA evidence, ORA and GSEA results are not
#' touched either way. A legacy GSEA result gets the reason without a warning:
#' it is a configured choice, and the legacy method already warns when it runs.
#' The log2FC note is returned but not warned again: the ORA evidence of the
#' same contrast, built from the same DE table, already warns it.
#'
#' @param pathways One contrast's pathway table (with `attr(, "ma_gsea")`).
#' @param files    That contrast's files, or NULL.
#' @param model    Model index (with its sha256 attribute), or NULL.
#' @param annot    Normalised annotations.
#' @param de_table DE table for the contrast, or NULL.
#' @param contrast Contrast label, for the warning.
#' @return `list(evidence, note, log2fc_note)`: the GSEA Evidence (NULL when
#'   not built), the reason it was not built (NULL when it was, or when the
#'   contrast has no GSEA result) and why its `Feature log2FC (DE)` column is
#'   empty or incomplete (NULL when it is complete or there is no evidence).
#' @examples
#' \dontrun{
#' mmc_ma_section_gsea_evidence(pw, files, model, annot, de_tbl, "A_vs_B")
#' }
mmc_ma_section_gsea_evidence <- function(pathways, files, model, annot,
                                         de_table = NULL, contrast = "") {
  none <- list(evidence = NULL, note = NULL, log2fc_note = NULL)
  g <- attr(pathways, "ma_gsea")
  if (is.null(g)) return(none)
  if (!identical(g$method, "fgsea")) {
    none$note <- .mmc_gsea_evidence_legacy_note()
    return(none)
  }
  ev <- if (length(files) == 0L) {
    simpleError("no MetaboAnalyst-compatible result files were found for this contrast.")
  } else {
    tryCatch(build_mummichog_ma_gsea_evidence(pathways, files, model, annot,
                                              de_table = de_table,
                                              contrast = contrast),
             error = function(e) e)
  }
  if (!inherits(ev, "error")) {
    return(list(evidence = ev, note = NULL, log2fc_note = attr(ev, "log2fc_note")))
  }
  reason <- sub("^\\[mummichog\\] ", "", conditionMessage(ev))
  warning("mummichog evidence: contrast '", contrast, "': no GSEA Evidence ",
          "built (ORA, GSEA and the ORA evidence are unaffected): ", reason,
          call. = FALSE)
  none$note <- reason
  none
}
