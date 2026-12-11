# R/domain/lipidomics/14_class_glossary.R
#
# The lipid class glossary of the report's Lipid Nomenclature Guide.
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
    "GM1", "GM2", "GM3", "GD1a", "GD1b", "GD2", "GD3", "GT1b", "GQ1b",
    "TG", "DG", "MG", "MGDG", "DGDG", "SQDG", "FA", "WE", "OAHFA")

# Classes LipidSearch abbreviates differently: dictionary token = LipidSearch.
.glossary_lipidsearch_other <- c(
    PIP = "PIP1", PEth = "PEt", HexCer = "Hex1Cer", "PE-Cer" = "CerPE",
    CE = "ChE", SE = "SiE, StE, CmE, ZyE", CAR = "AcCa", NAE = "AEA", CoQ = "Co")

.glossary_ether_note <- paste(
    "Counted only when the annotation names this class itself. A shorthand name",
    "such as PC O-16:0/18:1 is annotated as its head-group class (the class is the",
    "first token of the name), so ether lipids written that way are counted there.")

# Notes on classes of the dictionary.
.glossary_notes <- c(
    ST = paste(
        "LIPID MAPS shorthand: a sterol (ST 27:1;O is free cholesterol). LipidSearch",
        "uses ST for sulfatide and Ch for free cholesterol. The report shows the class",
        "as it was annotated and does not reinterpret it."),
    SulfoHexCer = "LIPID MAPS shorthand writes sulfatide as SHexCer.",
    CE = "CE 18:1 is also written SE 27:1/18:1.",
    OAHFA = "Left out of the chain-level analyses.",
    Sph = "LIPID MAPS shorthand writes free sphingoid bases as SPB.",
    SphP = "LIPID MAPS shorthand writes sphingoid base phosphates as SPBP.",
    "PC-O" = .glossary_ether_note, "PC-P" = .glossary_ether_note,
    "PE-O" = .glossary_ether_note, "PE-P" = .glossary_ether_note,
    ePC = .glossary_ether_note, ePE = .glossary_ether_note)

# Classes described here that lipid_class_dictionary() does not define:
# class token, full name, category (the dictionary's vocabulary), LipidSearch
# abbreviation, note.
.glossary_extra_classes <- list(
    c("MLCL",    "Monolysocardiolipin",             "Glycerophospholipid", "MLCL", ""),
    c("DLCL",    "Dilysocardiolipin",               "Glycerophospholipid", "DLCL", ""),
    c("cPA",     "Cyclic phosphatidic acid",        "Glycerophospholipid", "cPA",  ""),
    c("SPB",     "Sphingoid base",                  "Sphingolipid", "SPH",
      "Free sphingoid base, e.g. SPB 18:1;O2 (sphingosine)."),
    c("SPBP",    "Sphingoid base phosphate",        "Sphingolipid", "SPHP",
      "e.g. SPBP 18:1;O2 (sphingosine 1-phosphate)."),
    c("HexSPB",  "Hexosyl sphingoid base",          "Sphingolipid", "Hex1SPH", ""),
    c("LSM",     "Lysosphingomyelin",               "Sphingolipid", "LSM", ""),
    c("SHexCer", "Sulfatide (sulfohexosylceramide)", "Sphingolipid", "ST",
      "LipidSearch abbreviates sulfatide as ST, which is a sterol in LIPID MAPS shorthand."),
    c("GT1a",    "Ganglioside GT1a",                "Sphingolipid", "GT1a", ""),
    c("GT1c",    "Ganglioside GT1c",                "Sphingolipid", "GT1c", ""),
    c("GT2",     "Ganglioside GT2",                 "Sphingolipid", "GT2",  ""),
    c("GT3",     "Ganglioside GT3",                 "Sphingolipid", "GT3",  ""),
    c("MGMG",    "Monogalactosylmonoacylglycerol",  "Glycerolipid", "MGMG", ""),
    c("DGMG",    "Digalactosylmonoacylglycerol",    "Glycerolipid", "DGMG", ""),
    c("SQMG",    "Sulfoquinovosylmonoacylglycerol", "Glycerolipid", "SQMG", ""),
    c("ASG",     "Acylated steryl glycoside",       "Sterol lipid",
      "AcHexChE, AcHexSiE, AcHexStE, AcHexCmE, AcHexZyE", ""))


#' The lipid class glossary
#'
#' One row per class. Classes of \code{lipid_class_dictionary()} come first, in
#' its order and with its name and category; then the classes only the glossary
#' describes.
#'
#' @return data.frame(lipid_class, full_name, category, lipidsearch, note,
#'   in_dictionary). \code{lipidsearch} is the abbreviation LipidSearch uses for
#'   the class, "" when the glossary does not record one. \code{in_dictionary}
#'   is FALSE for a class the pipeline's dictionary does not define: the result
#'   tables then give "Unknown" as its full name.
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

    known <- data.frame(lipid_class   = dict$abbreviation,
                        full_name     = dict$full_name,
                        category      = dict$category,
                        lipidsearch   = lipidsearch,
                        note          = note,
                        in_dictionary = TRUE,
                        stringsAsFactors = FALSE)
    extra <- data.frame(lipid_class   = vapply(.glossary_extra_classes, `[`, character(1), 1),
                        full_name     = vapply(.glossary_extra_classes, `[`, character(1), 2),
                        category      = vapply(.glossary_extra_classes, `[`, character(1), 3),
                        lipidsearch   = vapply(.glossary_extra_classes, `[`, character(1), 4),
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
