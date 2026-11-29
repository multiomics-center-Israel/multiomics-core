# R/domain/metabolomics/06f_mummichog_evidence.R
#
# Shared pieces of the evidence-tracing layer of the mummichog stage. The layer
# answers the question the pathway table alone cannot: *which measured features
# actually support this enriched pathway, and does the identity used to place
# them there agree with our own annotation?*
#
#     Pathway -> EmpiricalCompound -> pathway-matching candidate
#             -> original measured feature -> original annotation -> agreement
#
# This file holds the metabolic-model reader (pathway -> compounds), the
# normalisation of the dataset's own annotations, the agreement rule and the
# assembler of the three evidence frames. The engine's result files are read in
# 06s, which feeds the assembler. Nothing here runs an analysis: the engine's
# statistics are never recomputed or filtered.
#
# ---------------------------------------------------------------------------
# Where pathway membership comes from
# ---------------------------------------------------------------------------
# Pathway -> compound membership is read from the metabolic model itself — the
# very model the stage ran on, resolved through mmc_select_model() (06d). The
# pathway-matching candidates of an EC are its candidate compounds intersected
# with the compounds of the pathway under inspection; several can survive, and
# every one is kept.
#
# Statistical caveat: this layer reports the per-feature p-value and statistic
# the engine received as input, but does NOT flag features as significant. That
# cutoff is applied by the mummichog stage itself, and re-deriving it here would
# be a second interpretation of a decision that belongs to the stage.
#
# Dependencies (R): jsonlite, readr. Both already in renv.lock.


# ==== internal helpers ======================================================

#' Split a delimited cell into a trimmed, non-empty character vector
#' @param x   A single character scalar (may be NA).
#' @param sep Fixed separator.
#' @return Character vector (possibly empty).
#' @noRd
.mmc_split_cell <- function(x, sep) {
  if (length(x) == 0 || is.na(x) || !nzchar(x)) return(character(0))
  out <- trimws(strsplit(as.character(x), sep, fixed = TRUE)[[1]])
  out[nzchar(out)]
}

#' Normalise HMDB accessions to the 7-digit form
#'
#' HMDB ids appear both as the legacy 5-digit form ("HMDB00122") and the current
#' 7-digit form ("HMDB0000122") for the same compound; compare them only after
#' zero-padding to 7 digits.
#'
#' @param x Character vector of HMDB accessions (already extracted).
#' @return Character vector, `NA` where `x` is not an HMDB accession.
#' @noRd
.mmc_norm_hmdb <- function(x) {
  x   <- toupper(trimws(as.character(x)))
  out <- rep(NA_character_, length(x))
  ok  <- !is.na(x) & grepl("^HMDB[0-9]+$", x)
  out[ok] <- sprintf("HMDB%07d", as.integer(sub("^HMDB", "", x[ok])))
  out
}

#' Normalise a metabolite name for a conservative string comparison
#'
#' Case, whitespace and punctuation differ freely between vendor software and
#' metabolic models ("3'-AMP" / "3-AMP", "L-Glutamate" / "L-glutamate"), so a
#' raw string comparison would report conflicts that are really the same
#' compound. Lower-casing and dropping every non-alphanumeric character is
#' deliberately the ONLY normalisation applied: nothing here infers identity
#' from mass, formula or m/z.
#'
#' @param x Character vector of names.
#' @return Character vector of normalised keys ("" for unusable input).
#' @noRd
.mmc_norm_name <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x[is.na(x)] <- ""
  gsub("[^a-z0-9]", "", x)
}

#' Extract the KEGG compound id from a raw annotation cell
#'
#' Cells arrive as "C00031", "cpd:C00031" or "C00031;C00267"; take the first
#' KEGG compound id present and nothing else.
#'
#' @param x Character vector of raw cells.
#' @return Character vector of KEGG ids, NA where none is present.
#' @noRd
.mmc_extract_kegg <- function(x) {
  x   <- as.character(x)
  hit <- grepl("C[0-9]{5}", x)
  out <- rep(NA_character_, length(x))
  out[hit] <- sub(".*?(C[0-9]{5}).*", "\\1", x[hit], perl = TRUE)
  out
}

#' Extract the HMDB accession from a raw annotation cell
#' @param x Character vector of raw cells.
#' @return Character vector of HMDB ids, NA where none is present.
#' @noRd
.mmc_extract_hmdb <- function(x) {
  x   <- as.character(x)
  hit <- grepl("HMDB[0-9]+", x, ignore.case = TRUE)
  out <- rep(NA_character_, length(x))
  out[hit] <- toupper(sub(".*?(HMDB[0-9]+).*", "\\1", x[hit],
                          perl = TRUE, ignore.case = TRUE))
  out
}


# ==== metabolic model: pathway -> compounds =================================

#' Read pathway membership and compound definitions from a metabolic model JSON
#'
#' Understands both shapes a mummichog `-n <model>` file can take, detected by
#' their keys (never guessed):
#'
#' \describe{
#'   \item{Azimuth}{`list_of_pathways` / `list_of_reactions` /
#'     `list_of_compounds` — the format `model_ref` / `model_json` publish and
#'     mummichog's `models.py::read_user_json_model()` consumes. A pathway's
#'     compounds are the union of its reactions' reactants and products, exactly
#'     as `json_convert_azmuth_mummichog()` derives them.}
#'   \item{mummichog 2 native}{`metabolic_pathways` (each with `cpds`) plus an
#'     optional `dict_cpds_def` name map.}
#' }
#'
#' @param path Path to the model JSON.
#' @return A list with:
#'   \describe{
#'     \item{pathways}{Named list: pathway name -> character vector of compound ids.}
#'     \item{compound_names}{Named character vector: compound id -> name (may be
#'       a `";"`-separated synonym list, as the models themselves store it).}
#'     \item{compound_kegg}{Named character vector: compound id -> KEGG compound
#'       id, `NA` when the model carries none.}
#'     \item{pathway_ids}{Named character vector: pathway name -> the model's
#'       own pathway `id` (e.g. `mng00010`), the key the report joins on to the
#'       identified-metabolite enrichment. `NA` when the model gives no id, or
#'       when the name is shared by several pathways and so names no single id.}
#'     \item{format}{`"azimuth"` or `"mummichog2"`.}
#'   }
#'   Aborts when the file is unreadable or matches neither shape — a malformed
#'   model must never silently degrade into an empty evidence section.
read_mummichog_model_pathways <- function(path) {
  if (is.null(path) || !is.character(path) || length(path) != 1L ||
      !nzchar(path) || !file.exists(path)) {
    .mmc_stop("metabolic model JSON not found: '",
              if (is.null(path)) "<NULL>" else paste(path, collapse = ", "), "'.")
  }
  jm <- tryCatch(
    jsonlite::fromJSON(path, simplifyVector = FALSE),
    error = function(e) .mmc_stop("could not parse the metabolic model '", path,
                                  "': ", conditionMessage(e))
  )

  if (!is.null(jm$list_of_pathways)) {
    return(.mmc_model_from_azimuth(jm, path))
  }
  if (!is.null(jm$metabolic_pathways)) {
    return(.mmc_model_from_mummichog2(jm))
  }
  .mmc_stop("the metabolic model '", path, "' has neither 'list_of_pathways' ",
            "(Azimuth format) nor 'metabolic_pathways' (mummichog 2 format). ",
            "Top-level keys: ", paste(names(jm), collapse = ", "), ".")
}

#' Build the model index from an Azimuth-format model
#' @param jm   Parsed JSON.
#' @param path Source path (for error messages).
#' @return See `read_mummichog_model_pathways()`.
#' @noRd
.mmc_model_from_azimuth <- function(jm, path) {
  rxns <- jm$list_of_reactions %||% list()
  if (length(rxns) == 0) {
    .mmc_stop("the Azimuth model '", path, "' has no 'list_of_reactions', so ",
              "pathway compound membership cannot be derived.")
  }
  # reaction id -> compounds (reactants + products), as mummichog derives it
  rxn_cpds <- lapply(rxns, function(r) {
    unique(c(unlist(r$reactants, use.names = FALSE),
             unlist(r$products,  use.names = FALSE)))
  })
  names(rxn_cpds) <- vapply(rxns, function(r) as.character(r$id %||% NA_character_),
                            character(1))

  pw <- lapply(jm$list_of_pathways, function(p) {
    ids <- as.character(unlist(p$list_of_reactions, use.names = FALSE))
    unique(unlist(rxn_cpds[ids[ids %in% names(rxn_cpds)]], use.names = FALSE))
  })
  names(pw) <- vapply(jm$list_of_pathways,
                      function(p) as.character(p$name %||% p$id %||% NA_character_),
                      character(1))
  pw_ids <- .mmc_pathway_id_index(names(pw), jm$list_of_pathways)
  pw <- pw[!is.na(names(pw)) & nzchar(names(pw))]

  cpds <- jm$list_of_compounds %||% list()
  cid  <- vapply(cpds, function(c) as.character(c$id %||% NA_character_), character(1))
  cnm  <- vapply(cpds, function(c) as.character(c$name %||% NA_character_), character(1))
  # KEGG: the compound id itself when it is a KEGG accession, else whatever the
  # model's `identifiers` block declares (Azimuth uses "kegg.compound").
  ckegg <- vapply(cpds, function(c) {
    idf <- c$identifiers %||% list()
    raw <- c(idf[["kegg.compound"]], idf[["kegg"]], idf[["KEGG"]], c$id)
    raw <- as.character(unlist(raw, use.names = FALSE))
    k   <- .mmc_extract_kegg(raw)
    k   <- k[!is.na(k)]
    if (length(k) == 0) NA_character_ else k[[1]]
  }, character(1))

  list(
    pathways       = pw,
    compound_names = stats::setNames(cnm, cid),
    compound_kegg  = stats::setNames(ckegg, cid),
    pathway_ids    = pw_ids,
    format         = "azimuth"
  )
}

#' Index a model's pathway ids by the pathway name the results are keyed on
#'
#' mummichog's tables and the evidence layer key pathways by name, so the id is
#' looked up through it. A name carried by several pathways cannot say which id
#' it means, and is mapped to `NA` rather than to whichever came first.
#'
#' @param pw_names Pathway names, one per entry of `entries` (may hold NA).
#' @param entries  The model's pathway entries, each possibly carrying `id`.
#' @return Named character vector: pathway name -> id, `NA` where there is no
#'   single id.
#' @noRd
.mmc_pathway_id_index <- function(pw_names, entries) {
  ids <- vapply(entries, function(p) {
    id <- p$id
    if (is.null(id) || length(id) != 1L || is.na(id) || !nzchar(id))
      NA_character_ else as.character(id)
  }, character(1))
  keep <- !is.na(pw_names) & nzchar(pw_names)
  ids <- ids[keep]
  pw_names <- pw_names[keep]
  shared <- pw_names %in% pw_names[duplicated(pw_names)]
  ids[shared] <- NA_character_
  ids <- stats::setNames(ids, pw_names)
  ids[!duplicated(names(ids))]
}

#' Build the model index from a mummichog-2 native model
#' @param jm Parsed JSON.
#' @return See `read_mummichog_model_pathways()`.
#' @noRd
.mmc_model_from_mummichog2 <- function(jm) {
  pw <- lapply(jm$metabolic_pathways, function(p) {
    unique(as.character(unlist(p$cpds, use.names = FALSE)))
  })
  names(pw) <- vapply(jm$metabolic_pathways,
                      function(p) as.character(p$name %||% p$id %||% NA_character_),
                      character(1))
  pw_ids <- .mmc_pathway_id_index(names(pw), jm$metabolic_pathways)
  pw <- pw[!is.na(names(pw)) & nzchar(names(pw))]

  defs <- jm$dict_cpds_def %||% list()
  cnm  <- stats::setNames(
    vapply(defs, function(v) as.character(v)[1], character(1)),
    names(defs)
  )
  all_ids <- unique(c(names(cnm), unlist(pw, use.names = FALSE)))
  list(
    pathways       = pw,
    compound_names = cnm[intersect(all_ids, names(cnm))],
    compound_kegg  = stats::setNames(.mmc_extract_kegg(all_ids), all_ids),
    pathway_ids    = pw_ids,
    format         = "mummichog2"
  )
}

#' Load the model pathway index for the model this config runs mummichog on
#'
#' Resolves the model exactly as the stage does — via `mmc_select_model()` (06d),
#' so a `model_ref` is served from its verified cache — and reads its pathway
#' membership. Returns `NULL` (with a message, never an error) when the evidence
#' layer genuinely cannot be built: the model cannot be resolved, or its file
#' is not available when evidence is built. Callers can then omit the evidence
#' (and say why) instead of showing guessed identities.
#'
#' The model file's sha256 travels with the index as `attr(, "sha256")`, so a
#' consumer can check that the model it reads is the one an analysis recorded
#' (the MetaboAnalyst-compatible engine records it in `ma_run_info.json`).
#'
#' @param config    Full pipeline config.
#' @param cache_dir Model cache directory (as used by the stage).
#' @return The list from `read_mummichog_model_pathways()` with the file's
#'   sha256 as `attr(, "sha256")`, or `NULL`.
mmc_load_model_pathways <- function(config,
                                    cache_dir = "envs/mummichog-models") {
  mummi_cfg <- config$modes$metabolomics$enrichment$mummichog %||% list()
  network <- tryCatch(
    mmc_select_model(mummi_cfg, cache_dir = cache_dir),
    error = function(e) {
      message("mummichog evidence: could not resolve the metabolic model (",
              conditionMessage(e), ") — skipping the evidence layer")
      NULL
    }
  )
  if (is.null(network)) return(NULL)
  if (!file.exists(network)) {
    message("mummichog evidence: the metabolic model '", network, "' is not a ",
            "readable file here — skipping the evidence layer")
    return(NULL)
  }
  out <- tryCatch(read_mummichog_model_pathways(network), error = function(e) {
    warning("mummichog evidence: ", conditionMessage(e), call. = FALSE)
    NULL
  })
  if (!is.null(out)) attr(out, "sha256") <- .mmc_sha256_file(network)
  out
}


# ==== original annotation (schema-adaptive) =================================

# Column-name candidates, in preference order. Only columns that unambiguously
# mean "the compound this feature was annotated as" are considered; the feature
# id itself is never treated as an annotation, however name-like it looks.
.MMC_ANNOT_NAME_COLS <- c("Name", "Metabolite", "Molecule", "Compound",
                          "compound_name", "Compound_Name", "metabolite_name",
                          "Annotation", "annotation", "Identification")
.MMC_ANNOT_KEGG_COLS <- c("KEGG", "KEGG_ID", "KEGG ID", "kegg", "kegg_id",
                          "KEGG.ID")
.MMC_ANNOT_HMDB_COLS <- c("HMDB", "HMDB_ID", "HMDB ID", "hmdb_id", "HMDB.ID")
.MMC_ANNOT_CONF_COLS <- c("identification_level", "Identification_level",
                          "id_level", "MSI_level", "Confidence",
                          "confidence_level", "annotation_confidence",
                          "Annotation_confidence", "Level")

# Anchored, case-insensitive fallbacks for the same four meanings, so a dataset
# that merely differs in capitalisation or separator is still understood. They
# are deliberately anchored: a column is used only when its whole name says what
# it holds — never because it happens to contain a keyword.
.MMC_ANNOT_NAME_RX <- "^(name|metabolite|molecule|compound|compound[_. ]?name|metabolite[_. ]?name|annotation|identification)$"
.MMC_ANNOT_KEGG_RX <- "^kegg([_. ]?(id|compound))?$"
.MMC_ANNOT_HMDB_RX <- "^hmdb([_. ]?id)?$"
.MMC_ANNOT_CONF_RX <- "^((identification|id|msi|annotation)[_. ]?(level|confidence)|confidence([_. ]?level)?|level)$"

#' Normalise a dataset's own feature annotations into one generic contract
#'
#' Datasets differ: some carry MSI identification levels, some carry annotations
#' with no level system at all, and some features are simply unannotated. Rather
#' than hard-coding one schema (or "Level 1"), this locates whichever annotation
#' columns `row_data` actually has and flattens them into one set of fields.
#' Absent information stays `NA` — it is never inferred.
#'
#' Several recognised columns can hold the same field: a multi-level dataset is
#' the union of its levels' columns, so one level may fill `Name` and another
#' `Molecule`, each `NA` on the other's rows. Every recognised column is
#' therefore read and the first usable value is taken row by row, in the
#' preference order of the column lists below.
#'
#' Feature ids are resolved with `mmc_feature_ids()` (06c), the same rule the
#' mummichog stage uses for the ids it sends, so the annotations join back to
#' the features mummichog echoes. When the ids come from a column (e.g.
#' `Metabolite`), that column is not read as an annotation as well.
#'
#' Confidence and agreement are deliberately separate concepts: confidence is
#' what the dataset claims about its own annotation, agreement (see
#' `mmc_annotation_agreement()`) is whether that annotation and mummichog's
#' pathway-matching candidate refer to the same compound.
#'
#' @param row_data     Feature annotation table (`pre$row_data`).
#' @param mapping_file Optional HMDB -> KEGG mapping TSV; when given, an HMDB-only
#'   annotation gains a KEGG id through the pipeline's existing
#'   `read_hmdb_kegg_map()` so ID-based comparison stays possible.
#' @return A data.frame with one row per feature and columns `feature_id`,
#'   `original_annotation_name`, `original_annotation_id`,
#'   `original_annotation_id_type`, `original_annotation_kegg`,
#'   `original_annotation_hmdb`, `original_annotation_confidence`. Zero rows
#'   when `row_data` is unusable.
normalize_metab_annotation <- function(row_data, mapping_file = NULL) {
  empty <- data.frame(feature_id = character(0),
                      original_annotation_name = character(0),
                      original_annotation_id = character(0),
                      original_annotation_id_type = character(0),
                      original_annotation_kegg = character(0),
                      original_annotation_hmdb = character(0),
                      original_annotation_confidence = character(0),
                      stringsAsFactors = FALSE)
  if (is.null(row_data) || !is.data.frame(row_data) || nrow(row_data) == 0) {
    return(empty)
  }
  if (!"feature_id" %in% names(row_data)) {
    ids <- mmc_feature_ids(row_data)
    if (is.null(ids)) return(empty)
    # The column that supplied the ids is the feature's identity, not an
    # annotation of it: left in, opaque ids would be compared as names and read
    # as conflicts. Row-name ids come from no column, so nothing is dropped.
    id_src <- mmc_feature_id_source(row_data)
    if (!is.na(id_src)) {
      row_data <- row_data[, setdiff(names(row_data), id_src), drop = FALSE]
    }
    row_data$feature_id <- ids
  }

  # Exports spell "no name" in several ways; left in, a placeholder normalises
  # to a usable key ("na") and reads as a name conflict. Kept to a short,
  # explicit list so no real compound name is ever discarded.
  clean_name <- function(x) {
    v <- trimws(as.character(x))
    v[!is.na(v) & tolower(v) %in% c("", "na", "n/a", "-", "unknown")] <-
      NA_character_
    v
  }
  nm <- .mmc_coalesce_annot(row_data, .MMC_ANNOT_NAME_COLS, .MMC_ANNOT_NAME_RX,
                            clean_name)
  kegg <- .mmc_coalesce_annot(row_data, .MMC_ANNOT_KEGG_COLS, .MMC_ANNOT_KEGG_RX,
                              .mmc_extract_kegg)
  hmdb <- .mmc_coalesce_annot(row_data, .MMC_ANNOT_HMDB_COLS, .MMC_ANNOT_HMDB_RX,
                              .mmc_extract_hmdb)

  # HMDB -> KEGG through the pipeline's existing mapping reader, so an HMDB-only
  # dataset can still be compared on a stable compound id.
  map_vec <- read_hmdb_kegg_map(mapping_file)
  if (!is.null(map_vec)) {
    need <- is.na(kegg) & !is.na(hmdb)
    if (any(need)) {
      # Key both sides on the 7-digit form: the annotation and the mapping file
      # may spell the same accession as legacy "HMDB00122" or "HMDB0000122".
      names(map_vec) <- .mmc_norm_hmdb(.mmc_extract_hmdb(names(map_vec)))
      got <- .mmc_extract_kegg(unname(map_vec[.mmc_norm_hmdb(hmdb[need])]))
      kegg[need] <- got
    }
  }

  # Canonical id: a stable compound id, KEGG preferred over HMDB.
  id      <- ifelse(!is.na(kegg), kegg, hmdb)
  id_type <- ifelse(!is.na(kegg), "KEGG", ifelse(!is.na(hmdb), "HMDB",
                                                 NA_character_))

  conf <- .mmc_coalesce_annot(row_data, .MMC_ANNOT_CONF_COLS, .MMC_ANNOT_CONF_RX,
                              .mmc_format_confidence)

  data.frame(
    feature_id                     = as.character(row_data$feature_id),
    original_annotation_name       = nm,
    original_annotation_id         = id,
    original_annotation_id_type    = id_type,
    original_annotation_kegg       = kegg,
    original_annotation_hmdb       = hmdb,
    original_annotation_confidence = conf,
    stringsAsFactors = FALSE
  )
}

#' First usable value of one annotation field, row by row across its columns
#'
#' Collects every column of `df` that means the field — the exact names first,
#' in list order, then the anchored case-insensitive regex matches — and fills
#' each row from the first column whose transformed value is not `NA`. The
#' feature id column is never treated as an annotation.
#'
#' @param df        Feature annotation table.
#' @param exact     Character vector of exact column names, in preference order.
#' @param rx        Anchored regex for the same field, matched case-insensitively.
#' @param transform Function turning one raw column into a character vector,
#'   `NA` where the cell holds nothing usable.
#' @return Character vector with one value per row of `df`.
#' @noRd
.mmc_coalesce_annot <- function(df, exact, rx, transform) {
  cols <- setdiff(names(df), "feature_id")
  cols <- unique(c(exact[exact %in% cols],
                   cols[grepl(rx, cols, ignore.case = TRUE)]))
  out <- rep(NA_character_, nrow(df))
  for (cl in cols) {
    v    <- as.character(transform(df[[cl]]))
    fill <- is.na(out) & !is.na(v)
    out[fill] <- v[fill]
  }
  out
}

#' Render an annotation-confidence column as human-readable text
#'
#' A bare numeric column (the pipeline's `identification_level`) becomes
#' `"Level 1"`, `"Level 2"`, ...; anything already textual is passed through
#' verbatim, because a dataset that spells its own confidence scheme knows it
#' better than we do. Datasets with no level system keep `NA`.
#'
#' @param x The raw confidence column.
#' @return Character vector, `NA` where the dataset says nothing.
#' @noRd
.mmc_format_confidence <- function(x) {
  chr <- trimws(as.character(x))
  chr[is.na(x) | !nzchar(chr) | chr == "NA"] <- NA_character_
  num <- suppressWarnings(as.numeric(chr))
  is_num <- !is.na(num) & grepl("^[0-9.]+$", chr)
  out <- chr
  out[is_num] <- paste("Level", format(num[is_num], trim = TRUE,
                                       drop0trailing = TRUE))
  out
}

#' Decide whether an original annotation and pathway-matching candidates agree
#'
#' Three outcomes, kept strictly separate from annotation confidence:
#'
#' \describe{
#'   \item{`"Match"`}{The original annotation and at least one pathway-matching
#'     candidate refer to the same compound.}
#'   \item{`"Conflict"`}{At least one candidate could be compared with the
#'     original annotation, and none of them is the same metabolite.}
#'   \item{`"Not assessed"`}{No usable original annotation, or no candidate
#'     that can be compared with it.}
#' }
#'
#' Each candidate is compared on its own, with stable ids taking precedence
#' over names for that candidate: KEGG when both sides have one, else HMDB when
#' both sides have one (5- and 7-digit forms compared after zero-padding), else
#' a conservatively normalised name/synonym comparison. Model compound names are
#' `";"`-separated synonym lists (mummichog's own `dict_cpds_def` convention),
#' and every synonym counts. So a candidate whose KEGG id differs does not stop
#' another candidate, with no KEGG id, from matching by name.
#' Identity is NEVER inferred from m/z, molecular formula or mass.
#'
#' A conflict is an annotation, not a veto: nothing here removes an
#' EmpiricalCompound or a pathway from the mummichog result.
#'
#' @param annot_kegg     The feature's original KEGG id (or NA).
#' @param annot_name     The feature's original annotation name (or NA).
#' @param candidate_ids  Character vector of pathway-matching candidate compound ids.
#' @param candidate_kegg Character vector of those candidates' KEGG ids (NA allowed).
#' @param candidate_names Character vector of those candidates' names (may hold
#'   `";"`-separated synonyms).
#' @param annot_hmdb     The feature's original HMDB id (or NA).
#' @return One of `"Match"`, `"Conflict"`, `"Not assessed"`.
mmc_annotation_agreement <- function(annot_kegg, annot_name,
                                     candidate_ids, candidate_kegg,
                                     candidate_names,
                                     annot_hmdb = NA_character_) {
  usable <- function(x) length(x) == 1 && !is.na(x) && nzchar(x)
  a_kegg <- if (usable(annot_kegg)) annot_kegg else NA_character_
  a_hmdb <- if (usable(annot_hmdb)) .mmc_norm_hmdb(annot_hmdb) else NA_character_
  a_key  <- if (usable(annot_name)) .mmc_norm_name(annot_name) else ""
  if (is.na(a_kegg) && is.na(a_hmdb) && !nzchar(a_key)) return("Not assessed")
  if (length(candidate_ids) == 0) return("Not assessed")

  verdict_for <- function(j) {
    id <- candidate_ids[j]
    # --- 1. KEGG ids (a candidate's own id can itself be a KEGG accession) ---
    ck <- c(candidate_kegg[j], .mmc_extract_kegg(id))
    ck <- unique(ck[!is.na(ck) & nzchar(ck)])
    if (!is.na(a_kegg) && length(ck) > 0) {
      return(if (a_kegg %in% ck) "Match" else "Conflict")
    }
    # --- 2. HMDB ids (custom HMDB-based models) -----------------------------
    ch <- .mmc_norm_hmdb(.mmc_extract_hmdb(id))
    if (!is.na(a_hmdb) && !is.na(ch)) {
      return(if (identical(a_hmdb, ch)) "Match" else "Conflict")
    }
    # --- 3. conservative name / synonym comparison --------------------------
    if (nzchar(a_key)) {
      nm  <- candidate_names[j]
      syn <- if (is.na(nm)) character(0) else .mmc_norm_name(.mmc_split_cell(nm, ";"))
      syn <- syn[nzchar(syn)]
      if (length(syn) > 0) return(if (a_key %in% syn) "Match" else "Conflict")
    }
    "Not assessed"
  }
  verdicts <- vapply(seq_along(candidate_ids), verdict_for, character(1))

  if (any(verdicts == "Match"))    return("Match")
  if (any(verdicts == "Conflict")) return("Conflict")
  "Not assessed"
}


# ==== the evidence layer ====================================================

#' Assemble the three evidence frames from per-EC candidates and features
#'
#' For every pathway: its supporting ECs, their pathway-matching candidates (the
#' EC's candidates that belong to the pathway), their measured features, each
#' feature's original annotation and agreement, and the pathway-level roll-up.
#' The reader that feeds it (`build_mummichog_ma_pathway_evidence()`, 06s)
#' decides which ECs support a pathway and which features an EC holds; this
#' function decides nothing about either.
#'
#' Each feature is compared only with the pathway-matching candidates it matched
#' itself (`feat$matched_compounds`). An EC can hold features matched to
#' different compounds, so a feature can sit in a supporting EC without matching
#' any of the pathway's compounds; it reads `"Not assessed"`. The pathway's EC
#' membership and the support counts are the reader's, untouched.
#'
#' Pathway-matching candidates are derived as
#' `intersect(all candidates of the EC, compounds of THIS pathway)` and every
#' surviving candidate is kept; when one EmpiricalCompound contributes two
#' candidates that both belong to the pathway, both are listed and the EC is
#' still counted once.
#'
#' @param pathways   Pathway table with `pathway`, `overlap_size`,
#'   `pathway_size` and a p-value column.
#' @param ec_lists   List, one element per row of `pathways`: the ids of the
#'   ECs supporting that pathway.
#' @param cand_by_ec Named list, EC id -> data.frame with `compound_id` and
#'   `compound_name` (NA falls back to the model's name).
#' @param feat_by_ec Named list, EC id -> data.frame with `feature_id`,
#'   `polarity`, `mz`, `retention_time`, `adduct`, `p_value`, `statistic`,
#'   `log2fc` and `matched_compounds` (";"-joined).
#' @param model      Model index from `read_mummichog_model_pathways()`.
#' @param annot      Normalised annotations from `normalize_metab_annotation()`
#'   (may be zero-row; every feature then reads `"Not assessed"`).
#' @return `NULL` when no pathway has evidence. Otherwise a list with:
#'   \describe{
#'     \item{pathway_summary}{One row per pathway: overlap, detected pathway
#'       size, enrichment ratio, p-value, `Supporting ECs`,
#'       `Supporting features` (distinct measured features), `Feature-EC links`
#'       (rows of `feature_table`; one feature can sit in several ECs), and the
#'       agreement breakdown at both grains — `ECs Match/Conflict/Mixed/Not
#'       assessed` counts EmpiricalCompounds by their roll-up state, while
#'       `feature-EC links Match/Conflict/Not assessed` counts feature-EC links
#'       by their own verdict and sums to `Feature-EC links`.}
#'     \item{ec_table}{One row per (pathway, supporting EmpiricalCompound), with
#'       the four-state `Agreement` roll-up and the feature-level `n_match`,
#'       `n_conflict`, `n_not_assessed` counts behind it.}
#'     \item{feature_table}{One row per (pathway, EmpiricalCompound, measured
#'       feature) — every underlying signal, nothing collapsed. Its p-value and
#'       statistic are the values the engine received as input. The table does
#'       not mark features as significant: that cutoff is applied by the
#'       mummichog stage and is not re-derived here.}
#'   }
#' @noRd
.mmc_assemble_evidence <- function(pathways, ec_lists, cand_by_ec, feat_by_ec,
                                   model, annot) {
  p_col <- .mmc_find_col(pathways,
                         c("p-value", "p.value", "pvalue", "p_value", "P.Value"),
                         "^p[._-]?value$")

  annot_idx  <- if (nrow(annot) > 0) {
    stats::setNames(seq_len(nrow(annot)), as.character(annot$feature_id))
  } else {
    integer(0)
  }

  ec_rows      <- list()
  feature_rows <- list()
  summary_rows <- list()

  for (i in seq_len(nrow(pathways))) {
    pw_name <- as.character(pathways$pathway[i])
    pw_cpds <- model$pathways[[pw_name]]
    eids    <- ec_lists[[i]]
    if (length(eids) == 0) next

    ec_acc   <- list()
    feat_acc <- list()
    for (eid in eids) {
      ec_cand <- cand_by_ec[[eid]]
      if (is.null(ec_cand)) next
      # Pathway-matching candidate(s): the EC's candidates that belong to THIS
      # pathway. All of them are kept — never one arbitrary pick.
      keep <- if (is.null(pw_cpds)) logical(0) else
        ec_cand$compound_id %in% pw_cpds
      match_cand <- ec_cand[keep, , drop = FALSE]
      if (nrow(match_cand) == 0) next

      cand_ids   <- match_cand$compound_id
      cand_nms   <- ifelse(is.na(match_cand$compound_name),
                           unname(model$compound_names[cand_ids]),
                           match_cand$compound_name)
      cand_kegg  <- unname(model$compound_kegg[cand_ids])
      if (length(cand_kegg) == 0) cand_kegg <- rep(NA_character_, length(cand_ids))

      ec_feat <- feat_by_ec[[eid]]
      if (is.null(ec_feat) || nrow(ec_feat) == 0) next

      # Per-feature original annotation + agreement. Every feature of the EC is
      # kept as its own row: signals are never summed or reduced to one
      # representative.
      idx <- annot_idx[ec_feat$feature_id]
      a_name <- rep(NA_character_, nrow(ec_feat))
      a_id   <- rep(NA_character_, nrow(ec_feat))
      a_kegg <- rep(NA_character_, nrow(ec_feat))
      a_hmdb <- rep(NA_character_, nrow(ec_feat))
      a_conf <- rep(NA_character_, nrow(ec_feat))
      ok <- !is.na(idx)
      if (any(ok)) {
        a_name[ok] <- annot$original_annotation_name[idx[ok]]
        a_id[ok]   <- annot$original_annotation_id[idx[ok]]
        a_kegg[ok] <- annot$original_annotation_kegg[idx[ok]]
        if (!is.null(annot$original_annotation_hmdb)) {
          a_hmdb[ok] <- annot$original_annotation_hmdb[idx[ok]]
        }
        a_conf[ok] <- annot$original_annotation_confidence[idx[ok]]
      }
      # Each feature's own matches among this pathway's candidates: the only
      # identities its annotation is compared with.
      own <- lapply(ec_feat$matched_compounds, function(x)
        intersect(.mmc_split_cell(x, ";"), cand_ids))
      agree <- vapply(seq_len(nrow(ec_feat)), function(k) {
        j <- which(cand_ids %in% own[[k]])
        if (length(j) == 0) return("Not assessed")
        mmc_annotation_agreement(a_kegg[k], a_name[k],
                                 cand_ids[j], cand_kegg[j], cand_nms[j],
                                 annot_hmdb = a_hmdb[k])
      }, character(1))
      join_ids <- function(x) .mmc_join_unique(.mmc_split_cell(x, ";"))
      feat_acc[[length(feat_acc) + 1L]] <- data.frame(
        check.names = FALSE, stringsAsFactors = FALSE,
        "Pathway"                = pw_name,
        "EmpiricalCompound"      = eid,
        "Feature"                = ec_feat$feature_id,
        "Polarity"               = ec_feat$polarity,
        "m/z"                    = ec_feat$mz,
        "RT"                     = ec_feat$retention_time,
        "Adduct/ion"             = ec_feat$adduct,
        "Matched compound(s)"    = vapply(ec_feat$matched_compounds, join_ids,
                                          character(1), USE.NAMES = FALSE),
        "Pathway candidate(s) matched by feature" =
          vapply(own, .mmc_join_unique, character(1)),
        "Matched via pathway candidate" = lengths(own) > 0,
        "Feature p-value"        = ec_feat$p_value,
        # The signed statistic the engine was given (its GSEA ranks on it):
        # a t statistic for limma, so never labelled log2FC.
        "Feature statistic (MetaboAnalyst input)" = ec_feat$statistic,
        "Feature log2FC (DE)"    = ec_feat$log2fc,
        "Original annotation"    = a_name,
        "Annotation ID"          = a_id,
        "Annotation confidence"  = a_conf,
        "Agreement"              = agree
      )

      ec_acc[[length(ec_acc) + 1L]] <- data.frame(
        check.names = FALSE, stringsAsFactors = FALSE,
        "Pathway"                        = pw_name,
        "EmpiricalCompound"              = eid,
        "# Features"                     = nrow(ec_feat),
        "Pathway-matching candidate(s)"  = .mmc_join_unique(cand_ids),
        "Candidate name(s)"              = .mmc_join_unique(
                                             vapply(cand_nms, function(x)
                                               if (is.na(x)) NA_character_ else
                                                 .mmc_split_cell(x, ";")[1],
                                               character(1), USE.NAMES = FALSE)),
        "Candidate KEGG ID(s)"           = .mmc_join_unique(cand_kegg),
        "Original annotation"            = .mmc_join_unique(a_name),
        "Annotation confidence"          = .mmc_join_unique(a_conf),
        "Agreement"                      = .mmc_summarise_agreement(agree),
        # FEATURE-level counts of the evidence behind this EC's roll-up. They
        # count measured features, not ECs, candidates or pathway members —
        # n_match + n_conflict + n_not_assessed == `# Features`.
        "n_match"                        = sum(agree == "Match"),
        "n_conflict"                     = sum(agree == "Conflict"),
        "n_not_assessed"                 = sum(agree == "Not assessed")
      )
      # In mixed mode one EC can hold features of both polarities.
      k <- length(ec_acc)
      ec_acc[[k]][["Polarities"]] <- .mmc_join_unique(
        sort(ec_feat$polarity, method = "radix"))
      nm <- names(ec_acc[[k]])
      ec_acc[[k]] <- ec_acc[[k]][, c(nm[1:3], "Polarities",
                                     setdiff(nm[-(1:3)], "Polarities")),
                                 drop = FALSE]
    }

    if (length(ec_acc) == 0) next
    ec_df   <- do.call(rbind, ec_acc)
    feat_df <- do.call(rbind, feat_acc)
    ec_rows[[length(ec_rows) + 1L]]           <- ec_df
    feature_rows[[length(feature_rows) + 1L]] <- feat_df

    overlap <- suppressWarnings(as.numeric(pathways$overlap_size[i]))
    pw_size <- suppressWarnings(as.numeric(pathways$pathway_size[i]))
    # Two grains, never mixed: "ECs ..." columns count EmpiricalCompounds by
    # their roll-up state, "feature-EC links ..." columns count rows of the
    # feature table by their own verdict. One measured feature can sit in
    # several EmpiricalCompounds (mummichog writes one row per feature-EC pair),
    # so links are not features: "Supporting features" counts distinct feature
    # ids, and a feature's verdict can differ between its ECs. Column names
    # carry the grain so a reader cannot mistake one for another, and none is
    # the pathway overlap or the candidate count.
    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      check.names = FALSE, stringsAsFactors = FALSE,
      "Pathway"                 = pw_name,
      "Overlap"                 = overlap,
      "Detected pathway size"   = pw_size,
      "Enrichment ratio"        = round(overlap / pw_size, 3),
      "p.value"                 = if (is.null(p_col)) NA_real_ else
                                    suppressWarnings(as.numeric(pathways[[p_col]][i])),
      "Supporting ECs"          = nrow(ec_df),
      "Supporting features"     = length(unique(feat_df$Feature)),
      "Feature-EC links"        = nrow(feat_df),
      "ECs Match"               = sum(ec_df$Agreement == "Match"),
      "ECs Conflict"            = sum(ec_df$Agreement == "Conflict"),
      "ECs Mixed"               = sum(ec_df$Agreement == "Mixed"),
      "ECs Not assessed"        = sum(ec_df$Agreement == "Not assessed"),
      "feature-EC links Match"        = sum(feat_df$Agreement == "Match"),
      "feature-EC links Conflict"     = sum(feat_df$Agreement == "Conflict"),
      "feature-EC links Not assessed" = sum(feat_df$Agreement == "Not assessed")
    )
  }

  if (length(ec_rows) == 0) return(NULL)
  summary_df <- do.call(rbind, summary_rows)
  summary_df <- summary_df[order(summary_df[["p.value"]],
                                 na.last = TRUE), , drop = FALSE]
  list(
    pathway_summary = summary_df,
    ec_table        = do.call(rbind, ec_rows),
    feature_table   = do.call(rbind, feature_rows)
  )
}

#' Join unique, non-missing values into one display cell
#' @param x   Character vector.
#' @param sep Separator for the joined output.
#' @return A single character scalar, `NA` when nothing usable remains.
#' @noRd
.mmc_join_unique <- function(x, sep = "; ") {
  x <- unique(trimws(as.character(x)))
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0) NA_character_ else paste(x, collapse = sep)
}

#' Roll per-feature agreements up to one EmpiricalCompound verdict
#'
#' An EmpiricalCompound is supported by several measured signals, each with its
#' own original annotation, so its roll-up needs four states rather than a
#' precedence chain — an EC where one feature agrees and another disagrees is
#' genuinely `Mixed`, and collapsing that to `Match` would hide the
#' disagreement:
#'
#' \preformatted{
#' has_match && has_conflict   -> "Mixed"
#' has_match && !has_conflict  -> "Match"
#' !has_match && has_conflict  -> "Conflict"
#' otherwise                   -> "Not assessed"
#' }
#'
#' Features with no usable annotation never override assessed evidence, so
#' `Match + Not assessed` is `Match` and `Conflict + Not assessed` is
#' `Conflict`. Per-feature verdicts stay unchanged and visible in
#' `feature_table`.
#'
#' @param x Character vector of per-feature verdicts.
#' @return One of `"Match"`, `"Conflict"`, `"Mixed"`, `"Not assessed"`.
#' @noRd
.mmc_summarise_agreement <- function(x) {
  has_match    <- any(x == "Match")
  has_conflict <- any(x == "Conflict")
  if (has_match && has_conflict)  return("Mixed")
  if (has_match)                  return("Match")
  if (has_conflict)               return("Conflict")
  "Not assessed"
}

# The four EC-level agreement states, in report order.
.MMC_AGREEMENT_STATES <- c("Match", "Conflict", "Mixed", "Not assessed")
