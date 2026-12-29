# R/domain/lipidomics/13_nomenclature_guide.R
#
# Text of the Lipid Nomenclature Guide, shown by the HTML report and the Shiny
# app: how lipid names are built and what the pipeline does with them. The seventh tab, the class glossary, is
# data: see 14_class_glossary.R.
#
# The guide states chemistry and nomenclature, which hold for any sample. It
# leaves out tissue distributions, disease associations and enzyme names:
# those depend on the organism and are not something a lipid name tells.
#
# Nomenclature after Liebisch et al., J Lipid Res 2013;54:1523-1530 and
# Liebisch et al., J Lipid Res 2020;61:1539-1555. Layout and sketches adapted
# from the reference implementation (PR #496).


# Section anchor of the guide. rmarkdown derives it from the section title, so
# the title in the template and this id have to change together.
.nomenclature_guide_anchor <- "lipid-nomenclature-guide"


#' The "New to lipid names?" banner shown at the top of the report
#'
#' @return HTML string with a link to the Lipid Nomenclature Guide section.
#' @examples
#' lipid_guide_banner()
lipid_guide_banner <- function() {
    paste0(
        "<div class='lipid-guide-banner'>&#128214; <b>New to lipid names?</b> The ",
        "<a href='#", .nomenclature_guide_anchor, "'>Lipid Nomenclature Guide</a> near the end of ",
        "this report explains the lipid classes, the LipidSearch and LIPID MAPS abbreviations and ",
        "how a lipid name is read. Throughout the report, the ",
        "<span style='color:#2E86AB;font-weight:600'>&#9432; What is this?</span> boxes explain ",
        "each analysis: click one to open it.</div>\n\n")
}


.guide_table <- function(header, rows, max_width = "1000px") {
    cell <- function(x, tag) paste0("<", tag, ">", x, "</", tag, ">", collapse = "")
    paste0("<table class='table table-condensed table-bordered' style='max-width:", max_width,
           ";font-size:0.93em'><thead><tr>", cell(header, "th"), "</tr></thead><tbody>",
           paste(vapply(rows, function(r) paste0("<tr>", cell(r, "td"), "</tr>"), character(1)),
                 collapse = ""),
           "</tbody></table>")
}


.guide_head_groups <- function() {
    # label, colour, name, formula, net charge near neutral pH, classes
    groups <- list(
        c("Cho", "#4A90E2", "Choline", "&#8211;CH<sub>2</sub>CH<sub>2</sub>N<sup>+</sup>(CH<sub>3</sub>)<sub>3</sub>",
          "zwitterion with the phosphate (net 0)", "PC, LPC; SM and LSM (as phosphocholine)"),
        c("Etn", "#5DADE2", "Ethanolamine", "&#8211;CH<sub>2</sub>CH<sub>2</sub>NH<sub>3</sub><sup>+</sup>",
          "zwitterion with the phosphate (net 0)", "PE, LPE"),
        c("Ser", "#E74C3C", "Serine", "&#8211;CH<sub>2</sub>CH(NH<sub>3</sub><sup>+</sup>)COO<sup>&minus;</sup>",
          "negative (net &minus;1)", "PS, LPS"),
        c("Ins", "#8E44AD", "Inositol", "<i>myo</i>-inositol ring",
          "negative (net &minus;1); more with each ring phosphate", "PI, LPI; PIP, PIP2, PIP3"),
        c("Gro", "#27AE60", "Glycerol", "&#8211;CH<sub>2</sub>CH(OH)CH<sub>2</sub>OH",
          "negative (net &minus;1)", "PG, LPG"),
        c("H", "#95A5A6", "None (hydrogen)", "phosphate only",
          "negative", "PA, LPA"),
        c("Hex", "#B39DDB", "Sugar", "one or more hexoses",
          "neutral; negative when sulfated", "HexCer, Hex2Cer, Hex3Cer; SHexCer; MGDG, DGDG"),
        c("Sia", "#D35400", "Sugars with sialic acid", "glycan with one or more sialic acids",
          "negative", "Gangliosides: GM (one sialic acid), GD (two), GT (three), GQ (four)"),
        c("P", "#D4A03A", "Phosphate on a sphingoid base", "&#8211;OPO<sub>3</sub><sup>2&minus;</sup>",
          "negative", "SPBP, CerP"),
        c("Car", "#16A085", "Carnitine", "ester of carnitine",
          "zwitterion (net 0)", "CAR"),
        c("&#8211;", "#BDC3C7", "No polar head group", "&#8211;",
          "neutral", "TG, DG, MG, CE, SE, WE"))
    cards <- vapply(groups, function(g) sprintf(paste0(
        "<div style='border:1px solid #e3e3e3;border-radius:6px;padding:8px 10px;background:#fff;display:flex;gap:10px'>",
        "<div>%s</div><div style='font-size:0.92em'><div style='font-weight:700;font-size:1.05em'>%s</div>",
        "<div style='color:#555'>%s</div><div><b>Charge:</b> %s</div><div><b>Classes:</b> %s</div></div></div>"),
        .svg_wrap(56, 56, .svg_head(28, 28, g[1], r = 25, fill = g[2])), g[3], g[4], g[5], g[6]),
        character(1))
    paste0(
        "<p>The head group sits on the phosphate (glycerophospholipids, SM) or directly on the ",
        "backbone (sugars, carnitine). It defines the lipid class and its charge. Charges are net ",
        "charges near neutral pH.</p>",
        "<div style='display:grid;grid-template-columns:repeat(auto-fill,minmax(420px,1fr));gap:10px'>",
        paste(cards, collapse = ""), "</div>")
}


.guide_syntax <- function() {
    rows <- list(
        c("<b>Species level</b> (sum composition): only the total carbons and double bonds of all chains",
          "PC(34:1)", "PC 34:1",
          "Class-level analyses use it. The chain-level analyses cannot: the name does not say which chains it has."),
        c("<b>Molecular species level</b>: the chains are known, their positions are not",
          "PC(16:0_18:1)", "PC 16:0_18:1",
          "Used by every analysis; each chain is read separately."),
        c("<b><i>sn</i>-position level</b>: the chains and the position of each",
          "PC(16:0/18:1)", "PC 16:0/18:1",
          "Read exactly like the &quot;_&quot; form: no analysis of this pipeline uses the position. A &quot;/&quot; carried over from an identification export is not, by itself, evidence that positions were determined."),
        c("One chain per molecule",
          "LPC(16:0), ChE(18:1)", "LPC 16:0, CE 18:1",
          "The single C:DB is the chain itself, not a sum (lyso lipids, FA, CAR, CE, MG, ...)."),
        c("Empty position",
          "", "LPC 16:0/0:0",
          "0:0 is a placeholder for a position without a chain; it is not counted as a chain."),
        c("C:DB", "", "18:1",
          "Carbon atoms : double bonds of a chain. 18:1 has 18 carbons and one double bond; 16:0 is saturated."),
        c("Sphingoid base with two hydroxyls",
          "Cer(d18:1/24:0)", "Cer 18:1;O2/24:0",
          "d, t and m are read as ;O2, ;O3 and ;O1. The base is identified, and is not counted as a fatty chain."),
        c("Sphingoid base with three or one hydroxyl",
          "t18:0, m18:0", "18:0;O3, 18:0;O1", "See <i>Sphingoid bases</i>."),
        c("Alkyl ether chain",
          "PC(O-16:0/18:1)", "PC O-16:0/18:1",
          "Chain type &quot;ether (O-)&quot;. The lipid class is PC."),
        c("Vinyl ether chain (plasmalogen)",
          "PE(P-18:0/22:6)", "PE P-18:0/22:6",
          "Chain type &quot;plasmalogen (P-)&quot;. The lipid class is PE. See <i>Ether vs plasmalogen</i>."),
        c("Cholesteryl ester",
          "ChE(18:1)", "CE 18:1 (also SE 27:1/18:1)",
          "The sterol is identified and is not counted as a fatty chain."),
        c("Free cholesterol",
          "Ch", "ST 27:1;O",
          "<b>Caution:</b> ST is a sterol in LIPID MAPS shorthand and sulfatide in LipidSearch. The class is shown as annotated."))
    paste0(
        "<p>LIPID MAPS shorthand states how much of a structure was actually determined. The same lipid ",
        "can be reported at three levels, and the level decides which analyses can use it. Names in the ",
        "<i>LipidSearch style</i> column are shown for comparison; the chain-level analyses read names ",
        "written as a class, a space, then the chains.</p>",
        .guide_table(c("What the name states", "LipidSearch style", "LIPID MAPS shorthand",
                       "How this pipeline reads it"), rows, max_width = "1100px"),
        "<p>A name that is not in this form, or in which one part is not a chain, is not split into ",
        "chains at all. The chain coverage table of the lipid class analysis counts how many names ",
        "of the dataset fell into each case.</p>")
}


#' The tabs of the Lipid Nomenclature Guide and their titles
#'
#' The order and titles both the HTML report and the Shiny payload use. The
#' lead paragraph ("intro") sits above the tabs and has no title; the class
#' glossary follows them (\code{lipid_dataset_glossary()}).
#'
#' @return Named character vector: tab key (as \code{lipid_nomenclature_guide()}
#'   takes it) -> title.
#' @examples
#' lipid_nomenclature_guide_tabs()
lipid_nomenclature_guide_tabs <- function() {
    c(symbols     = "Symbols",
      backbones   = "Backbone structures",
      ether       = "Ether vs plasmalogen",
      sphingoid   = "Sphingoid bases (m/d/t)",
      head_groups = "Head groups",
      syntax      = "Annotation syntax")
}


#' One tab of the Lipid Nomenclature Guide
#'
#' @param tab One of "intro", "symbols", "backbones", "ether", "sphingoid",
#'   "head_groups", "syntax".
#' @return HTML string: the body of that tab ("intro" is the lead paragraph
#'   above the tabs).
#' @examples
#' lipid_nomenclature_guide("ether")
lipid_nomenclature_guide <- function(tab) {
    switch(tab,
        intro = paste0(
            "<p>How lipid names are built, the abbreviations used by <b>LIPID MAPS shorthand</b> ",
            "(the names used in these results) and by <b>LipidSearch</b>, and the lipid classes of this ",
            "dataset. Nomenclature follows Liebisch <i>et al.</i>, <i>J Lipid Res</i> 2013;54:1523-1530 ",
            "and Liebisch <i>et al.</i>, <i>J Lipid Res</i> 2020;61:1539-1555.</p>"),
        symbols = paste0(
            "<p>What the shapes in the sketches of this guide stand for.</p>",
            lipid_svg_symbol_legend(), lipid_sketch_caption()),
        backbones = paste0(
            "<p>The building blocks shared by each group of lipids. The symbols are explained in the ",
            "<i>Symbols</i> tab.</p>",
            lipid_svg_backbone_gallery(), lipid_sketch_caption()),
        ether = paste0(
            "<p>Glycerophospholipids usually carry both chains as esters. In ether lipids the ",
            "<i>sn</i>-1 chain is bound through an ether oxygen instead: as an alkyl ether ",
            "(<b>O-</b>, plasmanyl) or as a vinyl ether, with a double bond next to the oxygen ",
            "(<b>P-</b>, plasmenyl; these are the plasmalogens).</p>",
            lipid_svg_ether_types(), lipid_sketch_caption(),
            .guide_table(
                c("", "Ether lipid, plasmanyl (O-)", "Plasmalogen, plasmenyl (P-)"),
                list(
                    c("<b><i>sn</i>-1 bond</b>", "alkyl ether: O&#8211;CH<sub>2</sub>&#8211;",
                      "vinyl ether: O&#8211;CH=CH&#8211;"),
                    c("<b>Shorthand</b>", "PC O-16:0/18:1", "PE P-18:0/22:6")),
                max_width = "700px"),
            "<p><b>Mass spectrometry.</b> A P- species has the same elemental composition as the O- ",
            "species with one more double bond: PE P-18:0/22:6 and PE O-18:1/22:6 are isomers, so ",
            "their mass is identical. Telling them apart rests on fragmentation or on the rules of ",
            "the identification software. LIPID MAPS shorthand reserves P- for a demonstrated vinyl ",
            "ether bond.</p>",
            "<p><b>In this pipeline</b> the chain type is read from the O- or P- prefix as the ",
            "annotation wrote it; the pipeline does not verify the assignment. The lipid class is the ",
            "first token of the name, so PC O-16:0/18:1 is class PC and PE P-18:0/22:6 is class PE.</p>"),
        sphingoid = paste0(
            lipid_svg_sphingoid_bases(), lipid_sketch_caption(),
            "<p>The letter before a sphingoid base (older notation, used by LipidSearch) or the ;O number ",
            "(LIPID MAPS shorthand) gives its number of <b>hydroxyl groups</b>. The numbers after it are ",
            "its carbons and double bonds: d18:1 = 18:1;O2 has 18 carbons, one double bond and two ",
            "hydroxyls. A head group, when there is one, is attached at the C1 hydroxyl ",
            "(phosphocholine in SM, a hexose in HexCer, phosphate in SPBP and CerP); a fatty acid is ",
            "bound to the nitrogen at C2 through an amide.</p><ul>",
            "<li><b>m, ;O1: one hydroxyl.</b> For example 1-deoxysphinganine (m18:0), which has no ",
            "hydroxyl at C1.</li>",
            "<li><b>d, ;O2: two hydroxyls,</b> at C1 and C3. 18:1;O2 is sphingosine, with a C4=C5 ",
            "double bond; 18:0;O2 is sphinganine (the dihydro form, as in dihydroceramides).</li>",
            "<li><b>t, ;O3: three hydroxyls.</b> For example phytosphingosine (t18:0), with an ",
            "additional hydroxyl at C4.</li></ul>",
            "<p><b>In this pipeline</b> m, d and t are read as ;O1, ;O2 and ;O3. In a sphingolipid ",
            "name the first chain, written with ;O, is the sphingoid base: it is identified, and it ",
            "is not counted as a fatty chain in the chain-level analyses.</p>"),
        head_groups = .guide_head_groups(),
        syntax = .guide_syntax(),
        stop("lipid_nomenclature_guide: unknown tab '", tab, "'.", call. = FALSE))
}
