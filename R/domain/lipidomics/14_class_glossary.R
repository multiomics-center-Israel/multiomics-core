# R/domain/lipidomics/14_class_glossary.R
#
# The lipid class glossary of the Lipid Nomenclature Guide (HTML report and
# Shiny payload).
#
# The glossary describes; it does not annotate. lipid_class_dictionary() stays
# the one place a class name and category are defined: every class it knows is
# shown with the dictionary's own name and category, and the glossary only adds
# what the dictionary has no column for (the LipidSearch abbreviation, a note).
# A few classes the shorthand can produce and the dictionary does not know are
# described too, and are marked as such.
#
# Dataset counts are a tally of the canonical annotation
# (lipid_annotation(row_data)$lipid_class), matched to a glossary row by the
# exact class token and nothing else. A LipidSearch abbreviation is never used
# to move a feature to another row, so the glossary cannot disagree with the
# class analysis or the Excel export about what a feature is. A class without
# a row is listed as unmatched instead of being dropped.
#
# LipidSearch abbreviations from the reference implementation (PR #496).


# Classes LipidSearch abbreviates with the token the dictionary uses.
.glossary_lipidsearch_same <- c(
    "PC", "PE", "PS", "PI", "PG", "PA", "CL", "LPC", "LPE", "LPG", "LPI", "LPS", "LPA",
    "PIP2", "PIP3", "SM", "Cer", "CerP", "Hex2Cer", "Hex3Cer", "phSM",
    "GM1", "GM2", "GM3", "GD1a", "GD1b", "GD2", "GD3", "GT1a", "GT1b", "GT1c", "GT2", "GT3",
    "GQ1b", "TG", "DG", "MG", "MGDG", "DGDG", "SQDG", "MGMG", "DGMG", "SQMG",
    "FA", "WE", "OAHFA", "MLCL", "DLCL", "LSM")

# Classes LipidSearch abbreviates differently: dictionary token = LipidSearch.
.glossary_lipidsearch_other <- c(
    PIP = "PIP1", PEth = "PEt", HexCer = "Hex1Cer", EPC = "CerPE", "PE-Cer" = "CerPE",
    SPB = "SPH", SPBP = "SPHP", SHexCer = "ST",
    CE = "ChE", SE = "SiE, StE, CmE, ZyE", CAR = "AcCa", NAE = "AEA", CoQ = "Co",
    ASG = "AcHexChE, AcHexSiE, AcHexStE, AcHexCmE, AcHexZyE")

.glossary_ether_note <- paste(
    "Counted only when the annotation names this class itself. A shorthand name",
    "such as PC O-16:0/18:1 is annotated as its head-group class (the class is the",
    "first token of the name), so ether lipids written that way are counted there.")

# Where the name of a checked token comes from. A token is "verified" only for
# the source named here: not every one is a class of the 2020 shorthand.
.glossary_shorthand_2020 <- "Liebisch et al., J Lipid Res 2020;61:1539-1555"
.glossary_evidence <- c(
    SPB = "Table 5A", SPBP = "Table 5A", SHexCer = "Table 5A", EPC = "Table 5A",
    LSM = "Table 5B", MGMG = "Table 3A", DGMG = "Table 3A", SQMG = "Table 3A",
    SG = "Table 6A", ASG = "Table 6A", LCL = "Table 4B")
.glossary_other_evidence <- c(
    DLCL = "MS-DIAL lipid nomenclature and Goslin",
    GT1a = "LIPID MAPS LMSD record", GT1c = "LIPID MAPS LMSD record",
    GT2  = "LIPID MAPS LMSD record", GT3  = "LIPID MAPS LMSD record")

# Tokens that name one specific member of a broader shorthand class, or a
# feature the shorthand writes in the chain and not in the class token. They
# keep their specific name; a feature annotated with one is not reassigned.
.glossary_legacy <- c(
    Sph   = "Names sphingosine, one member of the sphingoid base class SPB.",
    SphP  = "Names sphingosine 1-phosphate, one member of the class SPBP.",
    S1P   = "Names sphingosine 1-phosphate, one member of the class SPBP.",
    dhSph = "Names sphinganine, one member of the sphingoid base class SPB.",
    dhCer = "A ceramide with a dihydro base; the shorthand writes that in the base (18:0;O2), class Cer.",
    phSM  = "A sphingomyelin with a phyto base; the shorthand writes that in the base (;O3), class SM.")

# Notes on classes of the dictionary.
.glossary_notes <- c(
    ST = paste(
        "LIPID MAPS shorthand: a sterol (ST 27:1;O is free cholesterol). LipidSearch",
        "uses ST for sulfatide and Ch for free cholesterol. The class is shown as it",
        "was annotated and is not reinterpreted."),
    SHexCer = "LipidSearch abbreviates sulfatide as ST, which is a sterol in LIPID MAPS shorthand.",
    SPB = "Free sphingoid bases, e.g. SPB 18:1;O2 (sphingosine).",
    SPBP = "The class name does not assume the position of the phosphate.",
    CerP = "The class name does not assume the position of the phosphate.",
    Hex2Cer = "A dihexosylceramide is not necessarily lactosylceramide (LacCer).",
    CE = "CE 18:1 is also written SE 27:1/18:1.",
    OAHFA = "Left out of the chain-level analyses.",
    "PC-O" = .glossary_ether_note, "PC-P" = .glossary_ether_note,
    "PE-O" = .glossary_ether_note, "PE-P" = .glossary_ether_note,
    ePC = .glossary_ether_note, ePE = .glossary_ether_note)

# Tokens described here that lipid_class_dictionary() does not define, because
# their mapping is not settled: class token, descriptive name, category (the
# dictionary's vocabulary), LipidSearch abbreviation, note. A feature carrying
# one keeps the token and gets "Unknown" as its name in the result tables;
# none is mapped to another token.
.glossary_extra_classes <- list(
    c("cPA",    "Cyclic phosphatidic acid", "Glycerophospholipid", "cPA",
      paste("Not a class of the 2020 shorthand. LIPID MAPS added cyclic glycerophosphatidic",
            "acids (GP25) in 2023 with the abbreviation CPA; cPA is shown as annotated and is",
            "not mapped to it.")),
    c("HexSPB", "Hexosyl sphingoid base",   "Sphingolipid", "Hex1SPH",
      paste("Not verified as an abbreviation of the 2020 shorthand. Goslin writes",
            "hexosylsphingosine as LHexCer (synonym HexSph); neither is mapped here.")))


#' Standing of each token of the class dictionary
#'
#' @param dict Result of \code{lipid_class_dictionary()}.
#' @return list(standing, note): per row of \code{dict}, the standing shown in
#'   the glossary ("verified", "alias of <token>", "specific or legacy name",
#'   or "" for a token that was not reviewed) and the sentence that says why.
.glossary_standing <- function(dict) {
    token <- dict$abbreviation
    standing <- rep("", length(token))
    note <- rep("", length(token))

    in_2020 <- token %in% names(.glossary_evidence)
    standing[in_2020] <- "verified"
    note[in_2020] <- paste0("Class of the LIPID MAPS shorthand (", .glossary_shorthand_2020, ", ",
                            .glossary_evidence[token[in_2020]], ").")

    other <- token %in% names(.glossary_other_evidence)
    standing[other] <- "verified"
    note[other] <- paste0("Name supported by: ", .glossary_other_evidence[token[other]],
                          ". Not taken from the tables of the 2020 shorthand.")

    legacy <- token %in% names(.glossary_legacy)
    standing[legacy] <- "specific or legacy name"
    note[legacy] <- paste(.glossary_legacy[token[legacy]],
                          "Kept with its specific name; features are not reassigned.")

    alias <- !is.na(dict$alias_of)
    standing[alias] <- paste("alias of", dict$alias_of[alias])
    note[alias] <- paste0("Another spelling of ", dict$alias_of[alias],
                          ". Features keep the token they were annotated with.")
    list(standing = standing, note = note)
}


#' The lipid class glossary
#'
#' One row per class. Classes of \code{lipid_class_dictionary()} come first, in
#' its order and with its name and category; then the classes only the glossary
#' describes.
#'
#' @return data.frame(lipid_class, full_name, category, lipidsearch, standing,
#'   note, in_dictionary). \code{lipidsearch} is the abbreviation LipidSearch
#'   uses for the class, "" when the glossary does not record one.
#'   \code{standing} says what is known about the token: "verified" (the note
#'   names the source), "alias of <token>", "specific or legacy name",
#'   "unresolved" for a token the dictionary does not define, or "" for a token
#'   that was not reviewed. \code{in_dictionary} is FALSE for a token the
#'   pipeline's dictionary does not define: the result tables then give
#'   "Unknown" as its full name.
#' @examples
#' head(lipid_class_glossary())
lipid_class_glossary <- function() {
    dict <- lipid_class_dictionary()
    lipidsearch <- ifelse(dict$abbreviation %in% .glossary_lipidsearch_same,
                          dict$abbreviation, "")
    other <- match(dict$abbreviation, names(.glossary_lipidsearch_other))
    lipidsearch[!is.na(other)] <- unname(.glossary_lipidsearch_other[other[!is.na(other)]])
    note <- unname(.glossary_notes[dict$abbreviation])
    note[is.na(note)] <- ""
    reviewed <- .glossary_standing(dict)
    note <- trimws(paste(reviewed$note, note))

    known <- data.frame(lipid_class   = dict$abbreviation,
                        full_name     = dict$full_name,
                        category      = dict$category,
                        lipidsearch   = lipidsearch,
                        standing      = reviewed$standing,
                        note          = note,
                        in_dictionary = TRUE,
                        stringsAsFactors = FALSE)
    extra <- data.frame(lipid_class   = vapply(.glossary_extra_classes, `[`, character(1), 1),
                        full_name     = vapply(.glossary_extra_classes, `[`, character(1), 2),
                        category      = vapply(.glossary_extra_classes, `[`, character(1), 3),
                        lipidsearch   = vapply(.glossary_extra_classes, `[`, character(1), 4),
                        standing      = "unresolved",
                        note          = vapply(.glossary_extra_classes, `[`, character(1), 5),
                        in_dictionary = FALSE,
                        stringsAsFactors = FALSE)
    # A class has one definition. If the dictionary learns a class the glossary
    # describes, the dictionary's row is the one that stays.
    extra <- extra[!extra$lipid_class %in% known$lipid_class, , drop = FALSE]
    out <- rbind(known, extra)
    rownames(out) <- NULL
    out
}


#' Count the lipids of a dataset per glossary class
#'
#' A feature is counted on the glossary row whose class token equals its
#' canonical \code{lipid_class}, character for character. Every other feature
#' is counted in \code{unmatched}, under the class it was annotated with:
#' "Unknown", a LipidSearch token the dictionary does not define, or anything
#' else. A missing or empty class is counted as "(no class)". Nothing is
#' reassigned, so \code{n_matched + n_unmatched == n_features} always holds.
#'
#' @param annotation data.frame with a \code{lipid_class} column, one row per
#'   analysed feature: \code{lipid_annotation(pre$row_data)}, or the
#'   \code{row_data} it reads.
#' @param glossary   The glossary to count into.
#' @return list(glossary, unmatched, n_features, n_matched, n_unmatched):
#'   \code{glossary} with an integer \code{n_lipids} column (0 for a class the
#'   dataset does not hold); \code{unmatched} a data.frame(lipid_class,
#'   n_lipids) ordered by class, with no rows when every feature matched.
#' @examples
#' ann <- data.frame(feature_id = c("F1", "F2", "F3"),
#'                   lipid_class = c("PC", "PC", "Unknown"))
#' lipid_class_glossary_counts(ann)$unmatched
lipid_class_glossary_counts <- function(annotation, glossary = lipid_class_glossary()) {
    if (is.null(annotation) || !"lipid_class" %in% colnames(annotation)) {
        stop("lipid class glossary: the annotation needs a lipid_class column; pass ",
             "lipid_annotation(pre$row_data) or pre$row_data.", call. = FALSE)
    }
    cls <- as.character(annotation$lipid_class)
    cls[is.na(cls) | !nzchar(trimws(cls))] <- "(no class)"
    tab <- table(cls)

    # match(), not tab[name]: indexing a table by a name it lacks is an error.
    n <- as.integer(tab)[match(glossary$lipid_class, names(tab))]
    n[is.na(n)] <- 0L
    glossary$n_lipids <- n

    left <- sort(setdiff(names(tab), glossary$lipid_class))
    unmatched <- data.frame(lipid_class = left,
                            n_lipids    = as.integer(tab[left]),
                            stringsAsFactors = FALSE)
    list(glossary    = glossary,
         unmatched   = unmatched,
         n_features  = length(cls),
         n_matched   = sum(glossary$n_lipids),
         n_unmatched = sum(unmatched$n_lipids))
}


#' How to read the lipid class glossary
#'
#' The paragraph above the glossary table, shared by the HTML report and the
#' Shiny payload.
#'
#' @return HTML string (one paragraph).
#' @examples
#' lipid_class_glossary_note()
lipid_class_glossary_note <- function() {
    paste0(
        "<p>Lipid classes with their LIPID MAPS shorthand token, full name, category and the ",
        "abbreviation LipidSearch uses. Names and categories are those of the pipeline's class ",
        "dictionary, which also names the classes in the result tables. A class marked <i>no</i> ",
        "under <i>In class dictionary</i> is described here only: the result tables give its full ",
        "name as <i>Unknown</i>. <i>Standing</i> says what is known about a token: <i>verified</i> ",
        "(the note names the source), <i>alias of</i> another token, a <i>specific or legacy ",
        "name</i>, or <i>unresolved</i>; empty means the token was not reviewed. No feature is ",
        "moved to another class on the strength of it. Use the search box to find an ",
        "abbreviation.</p>")
}


#' The lipid class glossary of an analysed dataset
#'
#' The glossary as the HTML report and the Shiny payload show it. The features
#' counted are the analysed ones, the rows of \code{pre$expr_work}, tallied by
#' \code{lipid_class_glossary_counts()} on their canonical \code{lipid_class};
#' classes the dataset holds come first.
#'
#' @param pre Preprocessed lipidomics object (\code{lipid_pre_bio}) with
#'   \code{row_data} and \code{expr_work}.
#' @param glossary The glossary to count into.
#' @return list(glossary, coverage). Without a \code{lipid_class} (or
#'   \code{feature_id}) column in \code{row_data}: the glossary without counts,
#'   in its own order, and \code{coverage = NULL}. Otherwise \code{glossary}
#'   gains an integer \code{n_lipids} column and is ordered by it, largest
#'   first (ties keep the glossary order), and \code{coverage} is
#'   list(n_features, n_matched, n_unmatched, n_classes_present, unmatched),
#'   \code{unmatched} a data.frame(lipid_class, n_lipids) of the classes as
#'   annotated that have no glossary row ("(no class)" for a missing one).
#' @examples
#' pre <- list(expr_work = matrix(1, 2, 1, dimnames = list(c("F1", "F2"), "S1")),
#'             row_data = data.frame(feature_id = c("F1", "F2"),
#'                                   lipid_class = c("PC", "Unknown")))
#' lipid_dataset_glossary(pre)$coverage$unmatched
lipid_dataset_glossary <- function(pre, glossary = lipid_class_glossary()) {
    rd <- pre$row_data
    if (is.null(rd) || !all(c("feature_id", "lipid_class") %in% colnames(rd))) {
        return(list(glossary = glossary, coverage = NULL))
    }
    analysed <- as.character(rd$feature_id) %in% rownames(pre$expr_work)
    counts <- lipid_class_glossary_counts(rd[analysed, , drop = FALSE], glossary)
    tbl <- counts$glossary[order(-counts$glossary$n_lipids), , drop = FALSE]
    rownames(tbl) <- NULL
    list(glossary = tbl,
         coverage = list(n_features        = counts$n_features,
                         n_matched         = counts$n_matched,
                         n_unmatched       = counts$n_unmatched,
                         n_classes_present = sum(tbl$n_lipids > 0),
                         unmatched         = counts$unmatched))
}
