# R/domain/lipidomics/05a_lipid_chains.R
#
# Chemical annotation of lipid features for the class analysis:
#   1. resolve_lipid_annotation()  - which column holds the shorthand name, and
#                                    the lipid class that name implies
#   2. parse_shorthand_chains()    - the one parser of individual chains
#   3. lipid_chain_table()         - one row per (feature, chain)
#   4. chain_length_category() / chain_saturation_category()
#
# Three things are kept apart on purpose: feature_id is the identity of a
# feature (it joins to the matrices and the DE table), the shorthand name is its
# chemistry, and Name / display_name are what a reader sees. Only the shorthand
# is parsed.
#
# Parser and nomenclature by Ifat Gavish-Abramovich (PR #496).


# Classes whose shorthand carries a single fatty chain: a lone "C:DB" is the
# resolved chain, not a sum composition.
.single_chain_classes <- c("FA", "CAR", "LPC", "LPE", "LPG", "LPI", "LPS", "LPA",
                           "MG", "SPB", "CE", "SE", "NAE", "WE", "LPC O", "LPE O",
                           "LPC P", "LPE P", "FAHFA", "ST", "HexSPB",
                           "SPBP", "S1P", "Sph", "SphP", "dhSph", "dhSPB", "dhSPBP",
                           "LSM", "LysoSM", "SPBPC", "HexSph")

# Classes whose first ";O" chain is the sphingoid base.
.sphingo_classes <- c("Cer", "SM", "HexCer", "Hex2Cer", "Hex3Cer", "GM3", "SPB", "S1P",
                      "CerP", "Cer1P", "dhCer", "dhSM", "SHexCer", "SPBP", "Sph", "SphP",
                      "dhSph", "dhSPB", "dhSPBP", "LSM", "LysoSM", "SPBPC", "HexSph",
                      "GlcCer", "GalCer", "LacCer", "PE-Cer", "phSM", "SulfoHexCer")

# Classes left out of every chain-level analysis whatever their name parses to.
# OAHFA: the hydroxy fatty acid and the acyl chain esterified to it are not two
# chains on a common backbone, so counting them alongside glycerolipid chains
# needs a decision that has not been taken yet.
.chain_excluded_classes <- c("OAHFA")

.chain_length_levels <- c("SCFA (<=5 C)", "MCFA (6-12 C)", "LCFA (13-21 C)", "VLCFA (>=22 C)")
.chain_sat_levels    <- c("SFA (0 DB)", "MUFA (1 DB)", "PUFA (>=2 DB)")


#' Does a name look like LIPID MAPS shorthand ("CLASS chains")?
#'
#' @param x Character vector of names.
#' @return Logical vector; FALSE for NA.
#' @examples
#' looks_like_lipid_shorthand(c("PC 16:0_18:1", "PC(16:0_18:1)", "Co(Q8)"))
looks_like_lipid_shorthand <- function(x) {
    !is.na(x) & grepl("^\\S+\\s+([OP]-)?[mdt]?[0-9]+:[0-9]+", x)
}


#' Resolve the chemical annotation of each lipid feature
#'
#' Finds the column of \code{row_data} that holds the shorthand names and
#' derives the lipid class from them. No column is mandatory: the candidates
#' are, in order of preference, the configured
#' \code{id_columns$shorthand_col}, \code{Name_Shorthand}, \code{Metabolite},
#' \code{Name} and \code{feature_id}. A configured column is used as given.
#' Otherwise the candidate with the most shorthand-looking names wins, the
#' earlier one on a tie, so a \code{Name} column that was replaced by display
#' names, or a \code{feature_id} that is an identifier rather than a name, is
#' passed over instead of being parsed into nothing.
#'
#' The class is the first token of the shorthand ("PC 16:0_18:1" -> "PC"). A
#' name without a class prefix ("Co(Q8)") takes its class from a
#' \code{Family} / \code{Class} / \code{ClassKey} column when there is one and
#' is otherwise its own class. Without any shorthand source the classes are
#' \code{row_data$lipid_class} unchanged.
#'
#' @param row_data Feature annotations with \code{feature_id}.
#' @param cfg      The \code{modes$lipidomics} config block (optional).
#' @return data.frame(feature_id, shorthand, lipid_class), one row per feature
#'   in the order of \code{row_data}, with attribute \code{"source"}: the
#'   column the shorthand was read from, or \code{NA} when none qualified.
#' @examples
#' rd <- data.frame(feature_id = c("F1", "F2"),
#'                  Name_Shorthand = c("PC 16:0_18:1", "Co(Q8)"))
#' resolve_lipid_annotation(rd)
resolve_lipid_annotation <- function(row_data, cfg = NULL) {
    if (is.null(row_data) || !"feature_id" %in% colnames(row_data)) {
        stop("lipid annotation: row_data needs a feature_id column.", call. = FALSE)
    }
    values <- function(col) trimws(as.character(row_data[[col]]))

    configured <- cfg$id_columns$shorthand_col
    if (!is.null(configured)) {
        if (!configured %in% colnames(row_data)) {
            stop("lipid annotation: id_columns$shorthand_col is '", configured,
                 "', which is not a column of the feature annotations. Available: ",
                 paste(colnames(row_data), collapse = ", "), call. = FALSE)
        }
        source <- configured
    } else {
        candidates <- intersect(c("Name_Shorthand", "Metabolite", "Name", "feature_id"),
                                colnames(row_data))
        n_shorthand <- vapply(candidates, function(col) {
            sum(looks_like_lipid_shorthand(values(col)))
        }, numeric(1))
        # which.max() returns the first maximum, i.e. the preferred candidate.
        source <- if (any(n_shorthand > 0)) candidates[which.max(n_shorthand)] else NA_character_
    }

    fallback_class <- if ("lipid_class" %in% colnames(row_data)) {
        as.character(row_data$lipid_class)
    } else {
        rep(NA_character_, nrow(row_data))
    }

    if (is.na(source)) {
        shorthand   <- rep(NA_character_, nrow(row_data))
        lipid_class <- fallback_class
    } else {
        shorthand <- values(source)
        shorthand[!nzchar(shorthand)] <- NA_character_
        lipid_class <- parse_lipid_class(shorthand)

        no_prefix <- is.na(shorthand) | !grepl("\\s", shorthand)
        family_col <- intersect(c("Family", "Class", "ClassKey"), colnames(row_data))[1]
        own_class <- ifelse(is.na(shorthand), fallback_class, shorthand)
        if (!is.na(family_col)) {
            family <- values(family_col)
            has_family <- !is.na(family) & nzchar(family)
            own_class[has_family] <- family[has_family]
        }
        lipid_class[no_prefix] <- own_class[no_prefix]
    }

    out <- data.frame(feature_id  = as.character(row_data$feature_id),
                      shorthand   = shorthand,
                      lipid_class = lipid_class,
                      stringsAsFactors = FALSE)
    attr(out, "source") <- source
    out
}


#' Parse individual chains from a LIPID MAPS shorthand name
#'
#' "PC 16:0_18:1" -> two acyl chains; "PE O-18:1/20:4" -> ether + acyl;
#' "PE P-18:0/22:6" -> plasmalogen + acyl; "Cer 18:1;O2/16:0" -> sphingoid
#' base + acyl; "SE 27:1/18:1" -> sterol + acyl; "CAR 20:5" -> one acyl. A
#' single "C:DB" in a class that carries several chains ("PC 34:1") is a sum
#' composition: no chain is returned and \code{resolved} is FALSE.
#'
#' @param name        Character scalar, the shorthand name.
#' @param lipid_class Class of the lipid, used to tell single-chain classes,
#'   sphingolipids and sterols apart. Defaults to the first token of
#'   \code{name}.
#' @return data.frame(chain, carbons, db, type, mod), no rows when nothing was
#'   parsed, with attribute \code{"resolved"} (TRUE / FALSE). \code{type} is
#'   one of "acyl", "ether (O-)", "plasmalogen (P-)", "sphingoid base",
#'   "sterol"; \code{mod} keeps the modification suffix (e.g. ";O2").
#' @examples
#' parse_shorthand_chains("Cer 18:1;O2/16:0")
#' attr(parse_shorthand_chains("PC 34:1"), "resolved")
parse_shorthand_chains <- function(name, lipid_class = NULL) {
    empty <- data.frame(chain = character(0), carbons = integer(0),
                        db = integer(0), type = character(0), mod = character(0),
                        stringsAsFactors = FALSE)
    attr(empty, "resolved") <- FALSE
    if (is.na(name) || !nzchar(name)) return(empty)
    body <- sub("^\\S+\\s+", "", trimws(name))
    # No "CLASS chains" form, e.g. "Co(Q8)" or "PC(16:0_18:1)".
    if (identical(body, trimws(name))) return(empty)
    # A make.unique() suffix, present when the names are read from feature_id.
    body <- sub("_[0-9]+$", "", body)
    parts <- unlist(strsplit(body, "[_/]"))
    parts <- parts[nzchar(parts)]
    # Older sphingoid-base notation: m18:0 / d18:1 / t18:0 = ;O1 / ;O2 / ;O3.
    parts <- sub("^m([0-9]+:[0-9]+)$", "\\1;O1", parts)
    parts <- sub("^d([0-9]+:[0-9]+)$", "\\1;O2", parts)
    parts <- sub("^t([0-9]+:[0-9]+)$", "\\1;O3", parts)
    rx <- "^([OP]-)?([0-9]+):([0-9]+)(;.*)?$"
    parts <- parts[grepl(rx, parts)]
    if (length(parts) == 0) return(empty)

    cls <- lipid_class %||% sub("\\s.*", "", name)
    if (!(cls %in% .single_chain_classes) && length(parts) == 1) return(empty)

    prefix  <- sub(rx, "\\1", parts)
    carbons <- as.integer(sub(rx, "\\2", parts))
    db      <- as.integer(sub(rx, "\\3", parts))
    mod     <- sub(rx, "\\4", parts)
    type <- ifelse(prefix == "O-", "ether (O-)",
            ifelse(prefix == "P-", "plasmalogen (P-)", "acyl"))
    is_base <- grepl("^;O[123]?$", mod) & seq_along(parts) == 1 &
        (cls %in% .sphingo_classes | grepl("Cer$", cls))
    type[is_base] <- "sphingoid base"
    # "ST 27:1;O" (free cholesterol) and the first part of "SE 27:1/18:1" are
    # the sterol skeleton, not a fatty chain.
    if (cls %in% c("ST", "Ch", "Chol")) type[seq_along(type)] <- "sterol"
    if (cls %in% c("SE", "ASG") && length(type) > 1) type[1] <- "sterol"

    out <- data.frame(chain = paste0(carbons, ":", db), carbons = carbons, db = db,
                      type = type, mod = mod, stringsAsFactors = FALSE)
    attr(out, "resolved") <- TRUE
    out
}


#' Long table of the parsed chains of every lipid
#'
#' A lipid appears once per chain, so a repeated chain ("PC 16:0_16:0") gives
#' two rows. \code{fatty} marks the rows the chain-level analyses use: not a
#' sphingoid base, not a sterol skeleton, and not in a class left out of those
#' analyses (currently OAHFA).
#'
#' Two coverage counts are reported because they answer different questions. A
#' lipid is \emph{resolved} when its name gave at least one chain of any type;
#' it \emph{contributes} when at least one of those is a fatty chain. A free
#' sphingoid base is resolved and contributes nothing.
#'
#' @param annotation data.frame from \code{resolve_lipid_annotation()}.
#' @return data.frame(feature_id, lipid_class, chain, carbons, db, type, mod,
#'   fatty), ordered as \code{annotation}, with attributes \code{n_lipids},
#'   \code{n_resolved}, \code{n_contributing} and \code{n_chain_occurrences}
#'   (rows with \code{fatty}).
#' @examples
#' ann <- data.frame(feature_id = c("F1", "F2", "F3"),
#'                   shorthand = c("PC 16:0_16:0", "SPB 18:1;O2", "PC 34:1"),
#'                   lipid_class = c("PC", "SPB", "PC"))
#' lipid_chain_table(ann)
lipid_chain_table <- function(annotation) {
    rows <- lapply(seq_len(nrow(annotation)), function(i) {
        chains <- parse_shorthand_chains(annotation$shorthand[i], annotation$lipid_class[i])
        if (nrow(chains) == 0) return(NULL)
        cbind(feature_id = annotation$feature_id[i],
              lipid_class = annotation$lipid_class[i],
              chains, stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows)
    if (is.null(out)) {
        out <- data.frame(feature_id = character(0), lipid_class = character(0),
                          chain = character(0), carbons = integer(0), db = integer(0),
                          type = character(0), mod = character(0),
                          stringsAsFactors = FALSE)
    }
    out$fatty <- !out$type %in% c("sphingoid base", "sterol") &
        !out$lipid_class %in% .chain_excluded_classes
    rownames(out) <- NULL
    attr(out, "n_lipids")            <- nrow(annotation)
    attr(out, "n_resolved")          <- length(unique(out$feature_id))
    attr(out, "n_contributing")      <- length(unique(out$feature_id[out$fatty]))
    attr(out, "n_chain_occurrences") <- sum(out$fatty)
    out
}


#' Standard fatty-acid length category of a chain
#'
#' @param carbons Integer vector of chain carbon numbers.
#' @return Character vector: SCFA (<=5 C), MCFA (6-12 C), LCFA (13-21 C) or
#'   VLCFA (>=22 C); NA where \code{carbons} is NA.
chain_length_category <- function(carbons) {
    ifelse(is.na(carbons), NA_character_,
    ifelse(carbons <= 5,  .chain_length_levels[1],
    ifelse(carbons <= 12, .chain_length_levels[2],
    ifelse(carbons <= 21, .chain_length_levels[3], .chain_length_levels[4]))))
}


#' Saturation category of a chain
#'
#' @param db Integer vector of double-bond counts.
#' @return Character vector: SFA (0 DB), MUFA (1 DB) or PUFA (>=2 DB); NA where
#'   \code{db} is NA.
chain_saturation_category <- function(db) {
    ifelse(is.na(db), NA_character_,
    ifelse(db == 0, .chain_sat_levels[1],
    ifelse(db == 1, .chain_sat_levels[2], .chain_sat_levels[3])))
}
