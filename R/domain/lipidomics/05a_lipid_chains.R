# R/domain/lipidomics/05a_lipid_chains.R
#
# Chemical annotation of lipid features:
#   1. resolve_lipid_annotation()  - which column holds the shorthand name, and
#                                    the lipid class that name implies
#   2. lipid_annotation()          - read that annotation back from row_data
#   3. parse_shorthand_chains()    - the one parser of individual chains
#   4. lipid_chain_table()         - one row per (feature, chain)
#   5. chain_length_category() / chain_saturation_category()
#
# Three things are kept apart on purpose: feature_id is the identity of a
# feature (it joins to the matrices and the DE table), shorthand_name is its
# chemistry, and Name / display_name are what a reader sees. Only the shorthand
# is parsed.
#
# The annotation is resolved once, in preprocess_lipidomics(), and stored in
# row_data (shorthand_name, lipid_class). The class analysis, the final Excel
# and every other stage therefore read the same lipid class.
#
# Parser and nomenclature from the reference implementation (PR #496).


# Classes whose shorthand carries a single fatty chain: a lone "C:DB" is the
# resolved chain, not a sum composition.
.single_chain_classes <- c("FA", "CAR", "LPC", "LPE", "LPG", "LPI", "LPS", "LPA",
                           "MG", "SPB", "CE", "SE", "NAE", "WE", "FAHFA", "ST", "HexSPB",
                           "SPBP", "S1P", "Sph", "SphP", "dhSph", "dhSPB", "dhSPBP",
                           "LSM", "LysoSM", "SPBPC", "HexSph")

# Classes whose first ";O" chain is the sphingoid base.
.sphingo_classes <- c("Cer", "SM", "HexCer", "Hex2Cer", "Hex3Cer", "GM3", "SPB", "S1P",
                      "CerP", "Cer1P", "dhCer", "dhSM", "SHexCer", "SPBP", "Sph", "SphP",
                      "dhSph", "dhSPB", "dhSPBP", "LSM", "LysoSM", "SPBPC", "HexSph",
                      "GlcCer", "GalCer", "LacCer", "PE-Cer", "phSM", "SulfoHexCer",
                      # gangliosides, as in lipid_class_dictionary()
                      "GM1", "GM2", "GD1a", "GD1b", "GD2", "GD3",
                      "GT1a", "GT1b", "GT1c", "GT2", "GT3", "GQ1b")

# Classes left out of every chain-level analysis whatever their name parses to.
# OAHFA: the hydroxy fatty acid and the acyl chain esterified to it are not two
# chains on a common backbone, so counting them alongside glycerolipid chains
# needs a decision that has not been taken yet.
.chain_excluded_classes <- c("OAHFA")

.chain_length_levels <- c("SCFA (<=5 C)", "MCFA (6-12 C)", "LCFA (13-21 C)", "VLCFA (>=22 C)")
.chain_sat_levels    <- c("SFA (0 DB)", "MUFA (1 DB)", "PUFA (>=2 DB)")


# The columns a shorthand name is looked for in, in order of precedence, after
# an explicitly configured id_columns$shorthand_col.
.shorthand_source_columns <- c("Name_Shorthand", "Metabolite", "Name", "feature_id")

# Where the lipid class of a feature came from, see resolve_lipid_annotation().
# Only "shorthand" is a class read from a LIPID MAPS shorthand name. The others
# are kept as the input gave them and are not checked against LIPID MAPS: a
# supplied Family value can be a vendor token. "%s" is the column's name.
.class_source_levels <- c(
    shorthand    = "shorthand name",
    supplied     = "%s column, as supplied",
    own_name     = "name without class prefix, used as its own class",
    none         = "none (no name, no Family value): Unknown",
    input_parser = "input table, no shorthand names"
)

# Outcomes of parsing one name, see parse_shorthand_chains().
.chain_status_levels <- c(
    "contributes fatty chains",
    "resolved, no fatty chain (sphingoid base or sterol only)",
    "resolved, class left out of chain-level analyses",
    "sum composition (chains not resolved)",
    "not parsed: a part of the name is not a chain",
    "not LIPID MAPS shorthand"
)


#' Is a name in "CLASS chains" form?
#'
#' The form the shorthand parser and the class rule need: a class token, white
#' space, then something. It does not say the rest can be parsed.
#'
#' @param x Character vector of names.
#' @return Logical vector; FALSE for NA.
#' @examples
#' has_shorthand_class_prefix(c("PC 16:0_18:1", "PC(16:0_18:1)", "Co(Q8)"))
has_shorthand_class_prefix <- function(x) {
    !is.na(x) & grepl("^\\S+\\s+\\S", x)
}


#' Resolve the chemical annotation of each lipid feature
#'
#' The shorthand names are read from one column, chosen by a fixed precedence:
#' \enumerate{
#'   \item \code{id_columns$shorthand_col}, when configured (it must exist);
#'   \item \code{Name_Shorthand};
#'   \item \code{Metabolite};
#'   \item \code{Name};
#'   \item \code{feature_id}, with the suffix \code{make.unique()} added to a
#'     repeated name removed.
#' }
#' The first of these that is a column of \code{row_data} is the source,
#' whatever it holds: the choice does not depend on the data, so the same
#' table always resolves the same way. No column is mandatory.
#'
#' The lipid class follows the shorthand ("PC 16:0_18:1" -> "PC"), which gives
#' LIPID MAPS class names (HexCer, SPB, ...). A name without a class prefix
#' ("Co(Q8)") takes its class from a \code{Family} / \code{Class} /
#' \code{ClassKey} column when there is one, and is otherwise its own class.
#' When no name in the source has a class prefix the table is not in shorthand
#' at all (e.g. a LipidSearch export): \code{row_data$lipid_class} is then kept
#' as it is, or parsed from the names when absent.
#'
#' \code{class_source} records which of these gave each feature its class. It
#' describes, it does not decide: the classes are the ones above. A class
#' taken from a \code{Family} column is the supplied annotation, not a class
#' this function verified.
#'
#' @param row_data Feature annotations with \code{feature_id}.
#' @param cfg      The \code{modes$lipidomics} config block (optional).
#' @return data.frame(feature_id, shorthand_name, lipid_class, class_source),
#'   one row per feature in the order of \code{row_data}, with attribute
#'   \code{"source"}: the column the names were read from. \code{class_source}
#'   is one of "shorthand name", "<column> column, as supplied" (Family, Class
#'   or ClassKey), "name without class prefix, used as its own class",
#'   "none (no name, no Family value): Unknown" or "input table, no shorthand
#'   names".
#' @examples
#' rd <- data.frame(feature_id = c("F1", "F2"),
#'                  Name_Shorthand = c("PC 16:0_18:1", "Co(Q8)"))
#' resolve_lipid_annotation(rd)
resolve_lipid_annotation <- function(row_data, cfg = NULL) {
    if (is.null(row_data) || !"feature_id" %in% colnames(row_data)) {
        stop("lipid annotation: row_data needs a feature_id column.", call. = FALSE)
    }
    configured <- cfg$id_columns$shorthand_col
    if (!is.null(configured)) {
        if (!is.character(configured) || length(configured) != 1 ||
            !configured %in% colnames(row_data)) {
            stop("lipid annotation: id_columns$shorthand_col must name one column of the ",
                 "feature annotations; got '", paste(configured, collapse = ", "),
                 "'. Available: ", paste(colnames(row_data), collapse = ", "),
                 ". (A LipidSearch table keeps only the columns listed in ",
                 "id_columns$annotation_cols.)", call. = FALSE)
        }
        source <- configured
    } else {
        source <- intersect(.shorthand_source_columns, colnames(row_data))[1]
    }

    shorthand <- trimws(as.character(row_data[[source]]))
    if (identical(source, "feature_id")) {
        # make.unique(sep = "_") turned a repeated name into "name_1": that
        # suffix is part of the identity, not of the chemistry. Only a suffix
        # whose stem is itself a feature is removed.
        stem <- sub("_[0-9]+$", "", shorthand)
        is_suffixed <- stem != shorthand & stem %in% shorthand
        shorthand[is_suffixed] <- stem[is_suffixed]
    }
    shorthand[!nzchar(shorthand)] <- NA_character_

    has_prefix <- has_shorthand_class_prefix(shorthand)
    if (any(has_prefix)) {
        lipid_class  <- parse_lipid_class(shorthand)
        class_source <- rep(.class_source_levels[["shorthand"]], length(shorthand))
        own_class  <- shorthand
        own_source <- rep(.class_source_levels[["own_name"]], length(shorthand))
        family_col <- setdiff(intersect(c("Family", "Class", "ClassKey"), colnames(row_data)),
                              source)[1]
        if (!is.na(family_col)) {
            family <- trimws(as.character(row_data[[family_col]]))
            has_family <- !is.na(family) & nzchar(family)
            own_class[has_family]  <- family[has_family]
            own_source[has_family] <- sprintf(.class_source_levels[["supplied"]], family_col)
        }
        lipid_class[!has_prefix]  <- own_class[!has_prefix]
        class_source[!has_prefix] <- own_source[!has_prefix]
        unknown <- is.na(lipid_class)
        lipid_class[unknown]  <- "Unknown"
        class_source[unknown] <- .class_source_levels[["none"]]
    } else if ("lipid_class" %in% colnames(row_data)) {
        lipid_class  <- as.character(row_data$lipid_class)
        class_source <- rep(.class_source_levels[["input_parser"]], length(shorthand))
    } else {
        lipid_class  <- parse_lipid_class(shorthand)
        class_source <- rep(.class_source_levels[["input_parser"]], length(shorthand))
    }

    out <- data.frame(feature_id     = as.character(row_data$feature_id),
                      shorthand_name = shorthand,
                      lipid_class    = lipid_class,
                      class_source   = class_source,
                      stringsAsFactors = FALSE)
    attr(out, "source") <- source
    out
}


#' The chemical annotation stored in row_data
#'
#' @param row_data Feature annotations of a preprocessed lipidomics object.
#' @return data.frame(feature_id, shorthand_name, lipid_class).
lipid_annotation <- function(row_data) {
    need <- c("feature_id", "shorthand_name", "lipid_class")
    if (is.null(row_data) || !all(need %in% colnames(row_data))) {
        stop("lipidomics: the feature annotations have no shorthand_name / lipid_class. ",
             "Rebuild lipid_pre with the current preprocess_lipidomics().", call. = FALSE)
    }
    data.frame(feature_id     = as.character(row_data$feature_id),
               shorthand_name = as.character(row_data$shorthand_name),
               lipid_class    = as.character(row_data$lipid_class),
               stringsAsFactors = FALSE)
}


#' Parse individual chains from a LIPID MAPS shorthand name
#'
#' "PC 16:0_18:1" -> two acyl chains; "PE O-18:1/20:4" -> ether + acyl;
#' "PE P-18:0/22:6" -> plasmalogen + acyl; "Cer 18:1;O2/16:0" -> sphingoid
#' base + acyl; "SE 27:1/18:1" -> sterol + acyl; "CAR 20:5" -> one acyl.
#'
#' The name is parsed whole or not at all. Every part between "_" and "/" has
#' to be a chain; if one is not, no chain is returned, so that a molecule is
#' never represented by the subset of its chains that happened to be readable.
#' A zero-carbon part ("LPC 16:0/0:0") is the placeholder for an empty
#' position: it is recognised and is not a chain.
#'
#' @param name        Character scalar, the shorthand name.
#' @param lipid_class Class of the lipid, used to tell single-chain classes,
#'   sphingolipids and sterols apart. Defaults to the first token of
#'   \code{name}.
#' @return data.frame(chain, carbons, db, type, mod), no rows when nothing was
#'   resolved, with attribute \code{"status"}: "resolved",
#'   "sum_composition" (one "C:DB" in a class that carries several chains,
#'   e.g. "PC 34:1"), "unparsed_part" or "not_shorthand". \code{type} is one of
#'   "acyl", "ether (O-)", "plasmalogen (P-)", "sphingoid base", "sterol";
#'   \code{mod} keeps the modification suffix (e.g. ";O2").
#'
#'   Attribute \code{"linkage"} says how the name writes its chains, at either
#'   level: "plasmalogen (P-)" when a part carries the P- prefix, "ether (O-)"
#'   when one carries O-, "acyl" when none does. It is read from the prefixes,
#'   so a sum composition has it too ("PC O-34:1" is "ether (O-)" although no
#'   chain is resolved). It is NA when the name was not parsed
#'   ("unparsed_part", "not_shorthand"): nothing is assumed about such a name.
#' @examples
#' parse_shorthand_chains("Cer 18:1;O2/16:0")
#' attr(parse_shorthand_chains("PC 34:1"), "status")
parse_shorthand_chains <- function(name, lipid_class = NULL) {
    none <- function(status, linkage = NA_character_) {
        out <- data.frame(chain = character(0), carbons = integer(0),
                          db = integer(0), type = character(0), mod = character(0),
                          stringsAsFactors = FALSE)
        attr(out, "status")  <- status
        attr(out, "linkage") <- linkage
        out
    }
    name <- trimws(as.character(name))
    if (!has_shorthand_class_prefix(name)) return(none("not_shorthand"))
    body <- sub("^\\S+\\s+", "", name)
    parts <- unlist(strsplit(body, "[_/]"))
    # Older sphingoid-base notation: m18:0 / d18:1 / t18:0 = ;O1 / ;O2 / ;O3.
    parts <- sub("^m([0-9]+:[0-9]+)$", "\\1;O1", parts)
    parts <- sub("^d([0-9]+:[0-9]+)$", "\\1;O2", parts)
    parts <- sub("^t([0-9]+:[0-9]+)$", "\\1;O3", parts)
    rx <- "^([OP]-)?([0-9]+):([0-9]+)(;.*)?$"
    if (length(parts) == 0 || !all(grepl(rx, parts))) return(none("unparsed_part"))

    # Every part is a chain from here on, so the prefixes say how the chains
    # are linked whether or not the name resolves into individual chains.
    prefix  <- sub(rx, "\\1", parts)
    linkage <- if (any(prefix == "P-")) "plasmalogen (P-)" else
               if (any(prefix == "O-")) "ether (O-)" else "acyl"

    cls <- lipid_class %||% sub("\\s.*", "", name)
    if (!(cls %in% .single_chain_classes) && length(parts) == 1) {
        return(none("sum_composition", linkage))
    }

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

    # Positions were assigned above, so dropping the placeholders now cannot
    # turn a second part into a sphingoid base or a sterol.
    real <- carbons > 0
    if (!any(real)) return(none("unparsed_part"))
    out <- data.frame(chain = paste0(carbons, ":", db), carbons = carbons, db = db,
                      type = type, mod = mod, stringsAsFactors = FALSE)[real, , drop = FALSE]
    rownames(out) <- NULL
    attr(out, "status")  <- "resolved"
    attr(out, "linkage") <- linkage
    out
}


#' Long table of the parsed chains of every lipid
#'
#' A lipid appears once per chain, so a repeated chain ("PC 16:0_16:0") gives
#' two rows. \code{fatty} marks the rows the chain-level analyses use: not a
#' sphingoid base, not a sterol skeleton, and not in a class left out of those
#' analyses (currently OAHFA).
#'
#' A lipid is \emph{resolved} when its name gave at least one chain of any
#' type; it \emph{contributes} when at least one of those is a fatty chain. A
#' free sphingoid base is resolved and contributes nothing, so the number of
#' resolved lipids depends on how the annotation writes such lipids while the
#' contributing lipids and their chains do not.
#'
#' @param annotation data.frame(feature_id, shorthand_name, lipid_class), from
#'   \code{lipid_annotation()} or \code{resolve_lipid_annotation()}.
#' @return data.frame(feature_id, lipid_class, chain, carbons, db, type, mod,
#'   fatty), ordered as \code{annotation}, with attributes \code{n_lipids},
#'   \code{n_resolved}, \code{n_contributing}, \code{n_chain_occurrences} (rows
#'   with \code{fatty}) and \code{coverage}: data.frame(feature_id,
#'   shorthand_name, lipid_class, chain_status), one row per lipid, saying what
#'   became of its name.
#' @examples
#' ann <- data.frame(feature_id = c("F1", "F2", "F3"),
#'                   shorthand_name = c("PC 16:0_16:0", "SPB 18:1;O2", "PC 34:1"),
#'                   lipid_class = c("PC", "SPB", "PC"))
#' attr(lipid_chain_table(ann), "coverage")
lipid_chain_table <- function(annotation) {
    parsed <- lapply(seq_len(nrow(annotation)), function(i) {
        parse_shorthand_chains(annotation$shorthand_name[i], annotation$lipid_class[i])
    })
    rows <- lapply(seq_along(parsed), function(i) {
        if (nrow(parsed[[i]]) == 0) return(NULL)
        cbind(feature_id = annotation$feature_id[i],
              lipid_class = annotation$lipid_class[i],
              parsed[[i]], stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows)
    if (is.null(out)) {
        out <- data.frame(feature_id = character(0), lipid_class = character(0),
                          chain = character(0), carbons = integer(0), db = integer(0),
                          type = character(0), mod = character(0),
                          stringsAsFactors = FALSE)
    }
    is_chain <- !out$type %in% c("sphingoid base", "sterol")
    out$fatty <- is_chain & !out$lipid_class %in% .chain_excluded_classes
    rownames(out) <- NULL

    parse_status <- vapply(parsed, function(x) attr(x, "status"), character(1))
    contributes  <- annotation$feature_id %in% out$feature_id[out$fatty]
    left_out     <- annotation$feature_id %in% out$feature_id[is_chain & !out$fatty]
    chain_status <- ifelse(parse_status == "not_shorthand",   .chain_status_levels[6],
                    ifelse(parse_status == "unparsed_part",   .chain_status_levels[5],
                    ifelse(parse_status == "sum_composition", .chain_status_levels[4],
                    ifelse(contributes, .chain_status_levels[1],
                    ifelse(left_out,    .chain_status_levels[3], .chain_status_levels[2])))))
    coverage <- data.frame(feature_id     = annotation$feature_id,
                           shorthand_name = annotation$shorthand_name,
                           lipid_class    = annotation$lipid_class,
                           chain_status   = chain_status,
                           stringsAsFactors = FALSE)

    attr(out, "n_lipids")            <- nrow(annotation)
    attr(out, "n_resolved")          <- sum(parse_status == "resolved")
    attr(out, "n_contributing")      <- sum(contributes)
    attr(out, "n_chain_occurrences") <- sum(out$fatty)
    attr(out, "coverage")            <- coverage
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
