# R/domain/lipidomics/12_lipid_sketches.R
#
# Inline SVG sketches for the lipidomics report: lipid building blocks, the
# linkage of a chain, sphingoid bases, and how to read a volcano plot.
#
# They are educational sketches. They show which building blocks a lipid has
# and how they are connected; bond geometry, stereochemistry and chain length
# are not drawn, so none of them is a chemical structure. Every figure is
# captioned with lipid_sketch_caption() to say so.
#
# Plain SVG strings: nothing is fetched and no package is needed, so the report
# stays self-contained. Adapted from the reference implementation (PR #496).


.svg_font <- "Segoe UI,Arial,sans-serif"

.svg_txt <- function(x, y, s, size = 11, col = "#333", anchor = "middle", bold = FALSE) {
    sprintf('<text x="%s" y="%s" font-size="%s" fill="%s" text-anchor="%s"%s font-family="%s">%s</text>',
            x, y, size, col, anchor, if (bold) ' font-weight="bold"' else "", .svg_font, s)
}

.svg_chain <- function(x1, y, len = 150, col = "#E67E22", w = 4) {
    sprintf('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" stroke-width="%s" stroke-linecap="round"/>',
            x1, y, x1 + len, y, col, w)
}

.svg_head <- function(x, y, lab, r = 20, fill = "#4A90E2") {
    paste0(sprintf('<circle cx="%s" cy="%s" r="%s" fill="%s" stroke="#2c5d8f" stroke-width="1.5"/>',
                   x, y, r, fill),
           .svg_txt(x, y + 4, lab, 10, "#fff", bold = TRUE))
}

.svg_p <- function(x, y) {
    paste0(sprintf('<circle cx="%s" cy="%s" r="11" fill="#D4A03A"/>', x, y),
           .svg_txt(x, y + 4, "P", 11, "#fff", bold = TRUE))
}

.svg_box <- function(x, y, w, h, lab, fill = "#9E9E9E", tcol = "#fff") {
    paste0(sprintf('<rect x="%s" y="%s" width="%s" height="%s" rx="4" fill="%s" stroke="#555"/>',
                   x, y, w, h, fill),
           .svg_txt(x + w / 2, y + h / 2 + 4, lab, 10, tcol, bold = TRUE))
}

.svg_bond <- function(x1, y1, x2, y2, col = "#333", w = 2) {
    sprintf('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" stroke-width="%s"/>',
            x1, y1, x2, y2, col, w)
}

.svg_hex <- function(cx, cy, r = 13, fill = "#B39DDB") {
    a <- seq(0, 2 * pi, length.out = 7)[1:6] + pi / 6
    sprintf('<polygon points="%s" fill="%s" stroke="#5E35B1" stroke-width="1.2"/>',
            paste(sprintf("%.1f,%.1f", cx + r * cos(a), cy + r * sin(a)), collapse = " "), fill)
}

# A zigzag of n segments starting at (x0, y0): the usual drawing of a chain.
.svg_zig <- function(x0, y0, n, dx = 16, dy = 9, col = "#E67E22", w = 2.5) {
    x <- x0 + (0:n) * dx
    y <- y0 + ifelse((0:n) %% 2 == 0, 0, dy)
    sprintf('<polyline fill="none" stroke="%s" stroke-width="%s" points="%s"/>',
            col, w, paste(x, y, sep = ",", collapse = " "))
}

.svg_wrap <- function(w, h, body, scale = FALSE) {
    size <- if (scale) sprintf('width="100%%" style="max-width:%spx;background:#fff"', w)
            else sprintf('width="%s" height="%s" style="background:#fff"', w, h)
    sprintf('<svg viewBox="0 0 %s %s" %s xmlns="http://www.w3.org/2000/svg" role="img">%s</svg>',
            w, h, size, body)
}


#' The caption every lipid sketch carries
#'
#' @return HTML paragraph saying the figure above is a schematic.
#' @examples
#' lipid_sketch_caption()
lipid_sketch_caption <- function() {
    # Blank lines around it: the caption follows an inline <svg>, and pandoc
    # starts a new HTML block only after a blank line.
    paste0("\n\n<p style='font-size:0.88em;color:#666;font-style:italic;margin:2px 0 12px'>",
           "Educational sketch: it shows the building blocks and how they are connected. ",
           "It is not a chemical structure (bond geometry, stereochemistry and chain length are not drawn).</p>\n\n")
}


#' Schematic of one lipid backbone type
#'
#' @param type One of "glycerophospholipid", "lyso", "ether", "plasmalogen",
#'   "cardiolipin", "sphingolipid", "sphingoid_base", "glycerolipid",
#'   "glycosylglycerolipid", "sterol_ester", "fatty_acyl".
#' @return SVG string (340 x 120).
#' @examples
#' lipid_svg_backbone("sphingolipid")
lipid_svg_backbone <- function(type) {
    phospho_head <- paste0(.svg_head(30, 60, "Head"), .svg_bond(50, 60, 78, 60), .svg_p(90, 60),
                           .svg_bond(101, 60, 120, 60), .svg_box(120, 35, 26, 50, "Gly"))
    body <- switch(type,
        glycerophospholipid = paste0(
            phospho_head, .svg_chain(146, 45), .svg_chain(146, 75),
            .svg_txt(222, 37, "sn-1 acyl chain", 9), .svg_txt(222, 95, "sn-2 acyl chain", 9),
            .svg_txt(-26, 112, "head: choline, ethanolamine, serine, inositol or glycerol", 8, anchor = "start")),
        lyso = paste0(
            phospho_head, .svg_chain(146, 45),
            .svg_txt(160, 79, "OH", 10, "#c0392b", "start", TRUE),
            .svg_txt(222, 37, "one acyl chain", 9), .svg_txt(228, 79, "free hydroxyl", 9)),
        ether = paste0(
            phospho_head, .svg_txt(149, 49, "O&#8211;CH&#8322;", 10, "#c0392b", "start", TRUE),
            .svg_chain(190, 45, 106), .svg_chain(146, 75),
            .svg_txt(225, 30, "sn-1 alkyl ether (O-)", 9, "#c0392b"),
            .svg_txt(222, 95, "sn-2 acyl chain", 9)),
        plasmalogen = paste0(
            phospho_head, .svg_txt(149, 49, "O&#8211;CH=CH", 10, "#8e44ad", "start", TRUE),
            .svg_chain(222, 45, 74), .svg_chain(146, 75),
            .svg_txt(225, 30, "sn-1 vinyl ether (P-)", 9, "#8e44ad"),
            .svg_txt(222, 95, "sn-2 acyl chain", 9)),
        cardiolipin = paste0(
            .svg_box(10, 45, 26, 30, "Gly", "#757575"), .svg_bond(36, 60, 48, 40), .svg_bond(36, 60, 48, 80),
            .svg_p(58, 36), .svg_p(58, 84), .svg_bond(69, 36, 90, 36), .svg_bond(69, 84, 90, 84),
            .svg_box(90, 22, 22, 28, "G"), .svg_box(90, 70, 22, 28, "G"),
            .svg_chain(112, 28, 120, w = 3.5), .svg_chain(112, 44, 120, w = 3.5),
            .svg_chain(112, 76, 120, w = 3.5), .svg_chain(112, 92, 120, w = 3.5),
            .svg_txt(272, 64, "4 acyl chains", 9)),
        sphingolipid = paste0(
            .svg_head(30, 60, "Head"), .svg_bond(50, 60, 100, 60),
            .svg_box(100, 38, 60, 44, "sphingoid", "#B3D4EC", "#2c5d8f"),
            .svg_chain(160, 47, 135, "#7f8c8d"), .svg_txt(155, 79, "N", 10, "#2c5d8f", "start", TRUE),
            .svg_chain(166, 75, 129),
            .svg_txt(228, 33, "tail of the sphingoid base", 9),
            .svg_txt(228, 95, "N-acyl fatty chain", 9),
            .svg_txt(-26, 112, "head: phosphocholine (SM), sugar (HexCer) or H (Cer)", 8, anchor = "start")),
        sphingoid_base = paste0(
            .svg_head(30, 60, "Head"), .svg_bond(50, 60, 100, 60),
            .svg_box(100, 38, 60, 44, "sphingoid", "#B3D4EC", "#2c5d8f"),
            .svg_chain(160, 47, 135, "#7f8c8d"),
            .svg_txt(166, 80, "NH&#8322; (no N-acyl chain)", 9, "#2c5d8f", "start"),
            .svg_txt(-26, 112, "head: H (SPB), phosphate (SPBP) or phosphocholine (LSM)", 8, anchor = "start")),
        glycerolipid = paste0(
            .svg_box(60, 25, 28, 70, "Gly"), .svg_chain(88, 35, 170), .svg_chain(88, 60, 170),
            .svg_chain(88, 85, 170),
            .svg_txt(175, 18, "1 to 3 acyl chains (MG, DG, TG)", 9),
            .svg_txt(175, 110, "no phosphate, no head group", 9)),
        glycosylglycerolipid = paste0(
            .svg_hex(28, 60, 18), .svg_txt(28, 63, "sugar", 8, "#fff", bold = TRUE),
            .svg_bond(46, 60, 120, 60), .svg_box(120, 35, 26, 50, "Gly"),
            .svg_chain(146, 45), .svg_chain(146, 75),
            .svg_txt(222, 37, "two acyl chains", 9),
            .svg_txt(-26, 112, "sugar: galactose (MGDG, DGDG) or sulfoquinovose (SQDG)", 8, anchor = "start")),
        sterol_ester = paste0(
            .svg_hex(40, 70), .svg_hex(62, 57), .svg_hex(62, 83), .svg_hex(84, 70),
            '<polygon points="96,58 112,63 112,77 96,82 90,70" fill="#B39DDB" stroke="#5E35B1" stroke-width="1.2"/>',
            .svg_bond(112, 70, 136, 70), .svg_txt(70, 112, "sterol ring system", 9),
            .svg_txt(138, 74, "O&#8211;C(=O)&#8211;", 10, "#c0392b", "start", TRUE),
            .svg_chain(200, 70, 96),
            .svg_txt(200, 52, "fatty acid (CE, SE)", 9, anchor = "start")),
        fatty_acyl = paste0(
            .svg_box(20, 45, 70, 30, "COOH or X", "#E8A33D"), .svg_chain(90, 60, 190),
            .svg_txt(185, 48, "carbon chain, e.g. FA 18:1", 9),
            .svg_txt(-26, 100, "X: carnitine (CAR), ethanolamine (NAE) or a fatty alcohol (WE)", 8, anchor = "start")),
        stop("lipid_svg_backbone: unknown sketch type '", type, "'.", call. = FALSE))
    sprintf('<svg viewBox="0 0 340 120" width="340" height="120" xmlns="http://www.w3.org/2000/svg" role="img" style="background:#fff"><g transform="translate(30,0)">%s</g></svg>',
            body)
}


#' Gallery of the backbone sketches
#'
#' @return HTML: a grid of captioned backbone sketches.
lipid_svg_backbone_gallery <- function() {
    items <- list(
        c("glycerophospholipid",  "Glycerophospholipid (PC, PE, PS, PI, PG, PA)"),
        c("lyso",                 "Lyso-glycerophospholipid (LPC, LPE, ...)"),
        c("ether",                "Ether lipid, plasmanyl (PC O-, PE O-)"),
        c("plasmalogen",          "Plasmalogen, plasmenyl (PE P-, PC P-)"),
        c("cardiolipin",          "Cardiolipin (CL)"),
        c("sphingolipid",         "Sphingolipid (Cer, SM, HexCer, gangliosides)"),
        c("sphingoid_base",       "Sphingoid base (SPB, SPBP, LSM)"),
        c("glycerolipid",         "Glycerolipid (MG, DG, TG)"),
        c("glycosylglycerolipid", "Glycosyl-diacylglycerol (MGDG, DGDG, SQDG)"),
        c("sterol_ester",         "Sterol ester (CE, SE)"),
        c("fatty_acyl",           "Fatty acyl (FA, CAR, NAE, WE)"))
    cells <- vapply(items, function(it) sprintf(
        '<div style="border:1px solid #e3e3e3;border-radius:6px;padding:4px;background:#fff;text-align:center">%s<div style="font-size:12px;font-weight:600;color:#333">%s</div></div>',
        lipid_svg_backbone(it[1]), it[2]), character(1))
    paste0('<div style="display:grid;grid-template-columns:repeat(auto-fill,minmax(350px,1fr));gap:10px;margin:8px 0 6px">',
           paste(cells, collapse = ""), "</div>")
}


#' What the shapes in the sketches stand for
#'
#' @return HTML table: one symbol per row with its meaning.
lipid_svg_symbol_legend <- function() {
    rows <- list(
        c(.svg_wrap(70, 44, .svg_head(35, 22, "Head")),
          "<b>Head group</b>: the polar part (choline, ethanolamine, serine, inositol, glycerol, a sugar, ...). It defines the lipid class (PC, PE, PS, ...). See the <i>Head groups</i> tab."),
        c(.svg_wrap(70, 44, .svg_p(35, 22)),
          "<b>Phosphate</b>: links the head group to the backbone in phospholipids (PC, PE, SM, ...); negatively charged near neutral pH."),
        c(.svg_wrap(70, 44, .svg_box(22, 4, 26, 36, "Gly")),
          "<b>Glycerol backbone</b>: a three-carbon alcohol. Its positions <i>sn</i>-1, <i>sn</i>-2 and <i>sn</i>-3 carry the fatty chains and the phosphate or head group (glycerolipids and glycerophospholipids)."),
        c(.svg_wrap(70, 44, .svg_box(8, 6, 54, 32, "sphingoid", "#B3D4EC", "#2c5d8f")),
          "<b>Sphingoid base</b>: an amino-alcohol backbone (for example sphingosine) that carries its own hydrocarbon tail (grey line). A fatty acid can be bound to its nitrogen (N-acyl). Backbone of the sphingolipids."),
        c(.svg_wrap(70, 44, .svg_chain(6, 22, 58)),
          "<b>Fatty acyl chain</b>: written C:DB (18:1 = 18 carbons, 1 double bond); bound through an ester, or through an amide in sphingolipids."),
        c(.svg_wrap(70, 44, .svg_chain(6, 22, 58, "#7f8c8d")),
          "<b>Tail of the sphingoid base</b>: the hydrocarbon chain that is part of the sphingoid base itself, not a separate fatty acid."),
        c(.svg_wrap(70, 44, paste0(.svg_txt(14, 27, "O-", 12, "#c0392b", bold = TRUE), .svg_chain(26, 22, 40))),
          "<b>Ether bond</b> at <i>sn</i>-1 (O- alkyl ether or P- vinyl ether) in place of the usual ester. See <i>Ether vs plasmalogen</i>."),
        c(.svg_wrap(70, 44, .svg_hex(35, 22, 15)),
          "<b>Sugar</b>: one or more hexoses (HexCer, Hex2Cer), with sialic acid in gangliosides; galactose or sulfoquinovose in MGDG, DGDG and SQDG."),
        c(.svg_wrap(70, 44, paste0(.svg_hex(22, 24, 9), .svg_hex(37, 16, 9), .svg_hex(52, 24, 9))),
          "<b>Sterol ring system</b>: the fused rings of cholesterol and other sterols (free: ST; esterified to a fatty acid: CE, SE)."))
    cells <- vapply(rows, function(x) sprintf(
        "<tr><td style='width:80px;vertical-align:middle'>%s</td><td style='vertical-align:middle'>%s</td></tr>",
        x[1], x[2]), character(1))
    paste0("<table class='table table-condensed' style='max-width:900px'><tbody>",
           paste(cells, collapse = ""), "</tbody></table>")
}


#' The sn-1 linkage: ester, alkyl ether (O-) and vinyl ether (P-)
#'
#' @return SVG string (640 x 330).
lipid_svg_ether_types <- function() {
    linkage <- function(y, text, col) sprintf(
        '<text x="126" y="%s" font-size="13" fill="%s" font-weight="bold" font-family="%s">%s</text>',
        y + 3, col, .svg_font, text)
    row <- function(y, title, link_text, example, col, extra = "") paste0(
        .svg_txt(10, y - 18, title, 12, col, "start", TRUE),
        .svg_head(30, y + 8, "Head", r = 16), .svg_bond(46, y + 8, 62, y + 8), .svg_p(72, y + 8),
        .svg_bond(83, y + 8, 98, y + 8), .svg_box(98, y - 10, 24, 44, "Gly"),
        linkage(y, link_text, col), extra, .svg_zig(244, y - 6, 13),
        .svg_chain(122, y + 26, 330, w = 3.5),
        .svg_txt(470, y + 30, "sn-2 acyl", 9, "#555", "start"),
        .svg_txt(475, y - 6, example, 10, "#333", "start"))
    .svg_wrap(640, 330, paste0(
        row(30, "Diacyl (ester): the usual form", "&#8211;O&#8211;C(=O)&#8211;CH&#8322;&#8211;",
            "PC 16:0/18:1", "#2c3e50"),
        row(140, "Ether, plasmanyl (O-)", "&#8211;O&#8211;CH&#8322;&#8211;CH&#8322;&#8211;",
            "PC O-16:0/18:1", "#c0392b"),
        row(250, "Plasmalogen, plasmenyl (P-)", "&#8211;O&#8211;CH=CH&#8211;",
            "PE P-18:0/22:6", "#8e44ad",
            extra = .svg_txt(130, 266, "vinyl-ether double bond, next to the oxygen", 9, "#8e44ad", "start"))),
        scale = TRUE)
}


#' Sphingoid bases with one, two or three hydroxyl groups (m, d, t)
#'
#' @return SVG string (740 x 150).
lipid_svg_sphingoid_bases <- function() {
    one <- function(x0, title, sub, c1_label, c4_oh, db45) {
        xs <- x0 + c(0, 26, 52, 78, 104, 130)
        ys <- c(70, 84, 70, 84, 70, 84)
        paste0(
            .svg_txt(x0 + 75, 18, title, 12, "#2c3e50", bold = TRUE),
            .svg_txt(x0 + 75, 33, sub, 9, "#555"),
            sprintf('<polyline fill="none" stroke="#2c3e50" stroke-width="2.4" points="%s"/>',
                    paste(xs, ys, sep = ",", collapse = " ")),
            .svg_chain(xs[6], 84, 60, "#7f8c8d", 3),
            if (db45) .svg_bond(xs[4] + 3, ys[4] - 6, xs[5] + 1, ys[5] - 4, "#c0392b", 2.4) else "",
            .svg_txt(xs[1] - 4, 62, c1_label, 11,
                     if (grepl("HO", c1_label)) "#c0392b" else "#7f8c8d", "end", TRUE),
            .svg_txt(xs[1], 98, "C1", 8, "#888"), .svg_txt(xs[2] - 10, 100, "C2", 8, "#888"),
            .svg_txt(xs[3], 98, "C3", 8, "#888"), .svg_txt(xs[4] - 10, 100, "C4", 8, "#888"),
            .svg_bond(xs[2], ys[2], xs[2], 122),
            .svg_txt(xs[2] + 4, 136, "NH&#8211;fatty acyl", 10, "#2c5d8f", "middle", TRUE),
            .svg_bond(xs[3], ys[3], xs[3], 50), .svg_txt(xs[3], 46, "OH", 11, "#c0392b", bold = TRUE),
            if (c4_oh) paste0(.svg_bond(xs[4], ys[4], xs[4] + 14, 104),
                              .svg_txt(xs[4] + 26, 112, "OH", 11, "#c0392b", bold = TRUE)) else "")
    }
    .svg_wrap(740, 150, paste0(
        one(40,  "m (;O1): one hydroxyl",    "e.g. m18:0 = 18:0;O1 (1-deoxysphinganine)", "H&#8323;C", FALSE, FALSE),
        one(290, "d (;O2): two hydroxyls",   "e.g. d18:1 = 18:1;O2 (sphingosine)",        "HO&#8211;", FALSE, TRUE),
        one(540, "t (;O3): three hydroxyls", "e.g. t18:0 = 18:0;O3 (phytosphingosine)",   "HO&#8211;", TRUE,  FALSE)),
        scale = TRUE)
}


#' How a fatty chain is attached, and what saturation means
#'
#' Panel A: the chain types the chain-level analyses tell apart. Panel B: SFA,
#' MUFA and PUFA as the number of double bonds in one chain.
#'
#' @return SVG string (900 x 300).
lipid_svg_chain_types <- function() {
    link_row <- function(y, link, name, example) paste0(
        sprintf('<rect x="15" y="%s" width="70" height="26" rx="5" fill="#eaf2fb" stroke="#7aa6d6"/>', y),
        .svg_txt(50, y + 17, "backbone", 11, "#2c5d8f"),
        .svg_txt(92, y + 17, link, 12, "#c0392b", "start", TRUE),
        .svg_zig(205, y + 5, 11, dx = 11, dy = 8, col = "#333", w = 2),
        .svg_txt(340, y + 14, name, 12, "#222", "start", TRUE),
        .svg_txt(340, y + 29, example, 11, "#555", "start"))
    # Double bonds are drawn as a second, red stroke over a zigzag segment.
    chain <- function(x0, n, double_at, label, note) {
        y0 <- 235
        seg <- function(i) {
            x1 <- x0 + (i - 1) * 14; x2 <- x0 + i * 14
            y1 <- y0 + if (i %% 2 == 1) 0 else 9
            y2 <- y0 + if (i %% 2 == 1) 9 else 0
            paste0(.svg_bond(x1, y1, x2, y2, "#c0392b", 2.4),
                   .svg_bond(x1 + 4, y1 - 4, x2 + 1, y2 - 4, "#c0392b", 2))
        }
        paste0(.svg_zig(x0, y0, n, dx = 14, dy = 9, col = "#333", w = 2),
               paste(vapply(double_at, seg, character(1)), collapse = ""),
               .svg_txt(x0, y0 + 32, label, 12, "#222", "start", TRUE),
               .svg_txt(x0, y0 + 48, note, 11, "#555", "start"))
    }
    .svg_wrap(900, 300, paste0(
        .svg_txt(15, 22, "A. How a fatty chain is attached (chain type)", 13, "#222", "start", TRUE),
        link_row(33,  "O&#8211;C(=O)&#8211;",  "acyl (ester)",
                 "e.g. PC 16:0_18:1: a fatty acid esterified to the backbone"),
        link_row(73,  "O&#8211;CH&#8322;&#8211;", "ether, written O-",
                 "e.g. PE O-18:1/20:4: alkyl ether bond"),
        link_row(113, "O&#8211;CH=CH&#8211;",  "plasmalogen, written P-",
                 "e.g. PE P-18:0/22:6: vinyl ether bond"),
        link_row(153, "NH&#8211;C(=O)&#8211;", "acyl (amide), in sphingolipids",
                 "e.g. Cer 18:1;O2/16:0: the N-linked 16:0 is an acyl chain; the base 18:1;O2 is not a fatty chain"),
        .svg_txt(15, 213, "B. Saturation of a chain (number of C=C double bonds)", 13, "#222", "start", TRUE),
        chain(15,  15, integer(0),       "SFA, e.g. 16:0",  "saturated: no double bond"),
        chain(310, 17, 9L,               "MUFA, e.g. 18:1", "monounsaturated: one double bond"),
        chain(605, 17, c(4L, 7L, 10L, 13L), "PUFA, e.g. 20:4", "polyunsaturated: two or more"),
        .svg_txt(890, 213, "red = double bond; positions are illustrative", 10, "#c0392b", "end")),
        scale = TRUE)
}


#' How to read a volcano plot
#'
#' @return SVG string (340 x 200).
lipid_svg_volcano <- function() {
    dots <- function(points, col) paste(vapply(strsplit(points, ","), function(p) {
        sprintf('<circle cx="%s" cy="%s" r="4" fill="%s"/>', p[1], p[2], col)
    }, character(1)), collapse = "")
    grey <- c("60,150", "75,142", "90,155", "120,158", "150,160", "170,159", "200,157",
              "230,152", "255,145", "100,150", "185,150", "140,152", "215,148",
              "280,150", "35,148", "150,90", "175,70")
    up   <- c("265,60", "280,85", "300,40", "275,110")
    down <- c("40,70", "25,95", "55,105")
    dash <- function(x1, y1, x2, y2) sprintf(
        '<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="#888" stroke-dasharray="4,3"/>', x1, y1, x2, y2)
    .svg_wrap(340, 200, paste0(
        .svg_bond(20, 170, 330, 170, "#333", 1), .svg_bond(160, 10, 160, 170, "#bbb", 1),
        dash(20, 125, 330, 125), dash(105, 10, 105, 170), dash(215, 10, 215, 170),
        dots(grey, "#bbbbbb"), dots(up, "#c0392b"), dots(down, "#2471a3"),
        .svg_txt(175, 192, "log2 fold change (left: lower, right: higher in the first group)", 10),
        .svg_txt(270, 22, "UP", 11, "#c0392b", bold = TRUE),
        .svg_txt(50, 22, "DOWN", 11, "#2471a3", bold = TRUE),
        .svg_txt(325, 120, "p-value cutoff", 9, "#666", "end"),
        .svg_txt(105, 8, "-FC cutoff", 8, "#666"), .svg_txt(215, 8, "+FC cutoff", 8, "#666"),
        sprintf('<text x="12" y="100" font-size="10" fill="#333" transform="rotate(-90 12 100)" text-anchor="middle" font-family="%s">-log10 p (higher = smaller p)</text>',
                .svg_font)))
}
