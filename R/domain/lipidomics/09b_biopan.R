# R/domain/lipidomics/09b_biopan.R
#
# BioPAN-style lipid pathway analysis (Gaud et al. 2021, F1000Research 10:4,
# LIPID MAPS BioPAN), 2026-10-01. Extends the class-level product/reactant
# scoring of 09_lipid_pathway.R to:
#   1. SPECIES-level reactions: individual lipids linked by the reaction rules
#      (e.g. PE 16:0_18:1 -> PC 16:0_18:1 by PEMT; DG 16:0_18:1 -> TG
#      16:0_18:1_18:2 by DGAT; PC 16:0_20:4 -> LPC 16:0 by PLA2;
#      SPB 18:1;O2 -> Cer 18:1;O2/24:0 by CerS2). Resolved chains are matched
#      exactly; sum-composition names (e.g. "TG 52:3") are linked by their
#      totals (carbon / double-bond arithmetic), as BioPAN does.
#   2. FATTY-ACID level: elongation (c:d -> c+2:d) and desaturation
#      (c:d -> c:d+1) between chains, from the chain totals.
#   3. PATHWAYS: BioPAN's search -- from every subclass, follow reactions while
#      the combined Z (sum / sqrt(n)) of the chain stays beyond 1.645; the
#      longest such chains are reported (active / suppressed).
#
# Reaction database (2026-10-01): the 67 subclass reactions and 30 fatty-acid
# reactions of the BioPAN database (OSF archive 10.17605/OSF.IO/PKD6B,
# GPL-3.0; database/insert_gene_table.sql), with BioPAN's subclasses (ether
# O-/P- and dihydro dh- lipids are their own subclasses), plus a few pipeline
# extensions (glycosylceramides, MG -> FA, FA -> CAR, dhCer -> dhSPB). Gene
# symbols are not taken from BioPAN (human only) but from KEGG Orthology for
# the configured organism (09c_lipid_enzymes.R).
#
# Statistic for every reaction: log2(product / reactant) per sample (sample-
# normalised intensities), limma per configured contrast "A - B" (optionally
# paired: automatic when the metadata has the DE pairing column (pair_id / pair /
# pairing, as in the DE step); override with pathway$paired_by = <column> or none);
# the p-value becomes a signed Z = sign(t) * qnorm(1 - p/2), identical to
# BioPAN's one-sided Z = qnorm(1 - p_one_sided) in the direction of the
# change. Z > 0 = the conversion is favoured in A. BH FDR within each contrast
# and level.
#
# Plain ASCII (sourced in the native codepage on Windows).


# ==== Reaction rules ==========================================================

#' Subclass-level reaction rules used at class and species level
#'
#' kind: "same"    product has the same chains (head-group change)
#'       "add1"    product = reactant + one fatty acyl chain (acylation)
#'       "add2"    product = reactant + two chains (cardiolipin)
#'       "remove1" product = reactant - one acyl chain (hydrolysis)
#'       "base"    sphingoid base -> ceramide (N-acylation, CerS)
#'       "debase"  ceramide / SM -> sphingoid base / lyso-SM (N-deacylation)
#'       "desat_base" dihydro- -> sphingoid base d:0 -> d:1 (DEGS)
#'       "ether"   plasmanyl (O-) -> plasmalogen (P-) on the ether chain
#' source: "BioPAN #<id>" (reaction id in the BioPAN database) or "extension".
biopan_reaction_rules <- function() {
    r <- function(id, reactant, product, kind, enzyme, group, desc)
        data.frame(reactant = reactant, product = product, kind = kind, enzyme = enzyme,
                   group = group, description = desc,
                   source = if (is.na(id)) "extension" else paste0("BioPAN #", id),
                   stringsAsFactors = FALSE)
    rbind(
        # ---- glycerolipids ----
        r(24, "LPA", "PA",  "add1",    "AGPAT", "Glycerolipid", "Lysophosphatidate acyltransferase"),
        r(2,  "PA",  "DG",  "same",    "PAP",   "Glycerolipid", "Phosphatidate phosphatase (lipin / LPP)"),
        r(1,  "DG",  "PA",  "same",    "DGK",   "Glycerolipid", "Diacylglycerol kinase"),
        r(39, "MG",  "DG",  "add1",    "MGAT",  "Glycerolipid", "Monoacylglycerol acyltransferase"),
        r(11, "DG",  "TG",  "add1",    "DGAT",  "Glycerolipid", "Diacylglycerol acyltransferase"),
        r(10, "TG",  "DG",  "remove1", "ATGL",  "Glycerolipid", "Triacylglycerol lipase (lipolysis)"),
        r(40, "DG",  "MG",  "remove1", "HSL",   "Glycerolipid", "Diacylglycerol lipase (lipolysis)"),
        r(NA, "MG",  "FA",  "same",    "MAGL",  "Glycerolipid", "Monoacylglycerol lipase (releases the fatty acid)"),
        # ---- glycerophospholipid head groups ----
        r(37, "DG",  "PC",  "same",    "CPT",   "Glycerophospholipid", "CDP-choline:DAG cholinephosphotransferase (Kennedy)"),
        r(38, "DG",  "PE",  "same",    "EPT",   "Glycerophospholipid", "CDP-ethanolamine:DAG ethanolaminephosphotransferase (Kennedy)"),
        r(8,  "PE",  "PC",  "same",    "PEMT",  "Glycerophospholipid", "PE N-methyltransferase"),
        r(9,  "PC",  "PS",  "same",    "PSS1",  "Glycerophospholipid", "PS synthase 1 (base exchange with PC)"),
        r(7,  "PE",  "PS",  "same",    "PSS2",  "Glycerophospholipid", "PS synthase 2 (base exchange with PE)"),
        r(5,  "PA",  "PS",  "same",    "CDS/PSS", "Glycerophospholipid", "via CDP-DAG: CDP-DAG-serine phosphatidyltransferase"),
        r(6,  "PS",  "PE",  "same",    "PSD",   "Glycerophospholipid", "PS decarboxylase (mitochondria)"),
        r(4,  "PA",  "PI",  "same",    "CDS/PIS", "Glycerophospholipid", "via CDP-DAG: PI synthase"),
        r(3,  "PA",  "PG",  "same",    "CDS/PGS", "Glycerophospholipid", "via CDP-DAG: PGP synthase / PGP phosphatase"),
        r(12, "PG",  "CL",  "add2",    "CLS",   "Glycerophospholipid", "Cardiolipin synthase (PG + CDP-DAG)"),
        r(44, "PC",  "CL",  "add2",    "TAZ",   "Glycerophospholipid", "Tafazzin (acyl transfer PC -> cardiolipin)"),
        r(34, "PC",  "PA",  "same",    "PLD",   "Glycerophospholipid", "Phospholipase D"),
        r(36, "PC",  "DG",  "same",    "PC-PLC", "Glycerophospholipid", "PC-specific phospholipase C"),
        r(51, "LPC", "LPA", "same",    "ATX",   "Glycerophospholipid", "Autotaxin (lysophospholipase D)"),
        # ---- phosphoinositides ----
        r(45, "PI",   "PIP",  "same",  "PI4K",  "Phosphoinositide", "PI 4-kinase"),
        r(46, "PIP",  "PI",   "same",  "PIP-Pase", "Phosphoinositide", "PIP phosphatase"),
        r(47, "PIP",  "PIP2", "same",  "PIPK",  "Phosphoinositide", "PIP kinase"),
        r(48, "PIP2", "PIP",  "same",  "PIP2-Pase", "Phosphoinositide", "PIP2 5-phosphatase"),
        r(49, "PIP2", "PIP3", "same",  "PI3K",  "Phosphoinositide", "PI3-kinase"),
        r(50, "PIP3", "PIP2", "same",  "PTEN/SHIP", "Phosphoinositide", "PIP3 phosphatase"),
        r(35, "PIP2", "DG",   "same",  "PI-PLC", "Phosphoinositide", "PI-specific phospholipase C"),
        # ---- Lands cycle (deacylation / reacylation) ----
        r(23, "PC",  "LPC", "remove1", "PLA2",  "Lands cycle", "Phospholipase A2 (PC)"),
        r(22, "LPC", "PC",  "add1",    "LPCAT", "Lands cycle", "LPC acyltransferase"),
        r(27, "PE",  "LPE", "remove1", "PLA2",  "Lands cycle", "Phospholipase A2 (PE)"),
        r(26, "LPE", "PE",  "add1",    "LPEAT", "Lands cycle", "LPE acyltransferase"),
        r(31, "PS",  "LPS", "remove1", "PLA2",  "Lands cycle", "Phospholipase A2 (PS)"),
        r(30, "LPS", "PS",  "add1",    "LPSAT", "Lands cycle", "LPS acyltransferase"),
        r(29, "PI",  "LPI", "remove1", "PLA2",  "Lands cycle", "Phospholipase A2 (PI)"),
        r(28, "LPI", "PI",  "add1",    "LPIAT", "Lands cycle", "LPI acyltransferase (MBOAT7)"),
        r(33, "PG",  "LPG", "remove1", "PLA2",  "Lands cycle", "Phospholipase A2 (PG)"),
        r(32, "LPG", "PG",  "add1",    "LPGAT", "Lands cycle", "LPG acyltransferase"),
        r(25, "PA",  "LPA", "remove1", "PLA2",  "Lands cycle", "Phospholipase A2 (PA)"),
        # ---- ether lipids (BioPAN subclasses O- / P-) ----
        r(82, "O-DG",  "O-PC",  "same",    "CPT",   "Ether lipid", "Cholinephosphotransferase (alkyl-DG)"),
        r(83, "O-DG",  "O-PE",  "same",    "EPT",   "Ether lipid", "Ethanolaminephosphotransferase (alkyl-DG)"),
        r(84, "O-PE",  "P-PE",  "ether",   "PEDS1", "Ether lipid", "Plasmanyl-PE desaturase (O- -> P-)"),
        r(85, "P-PE",  "P-PC",  "same",    "PLD/LPP/CPT", "Ether lipid", "Plasmalogen head-group exchange"),
        r(86, "O-PC",  "O-LPC", "remove1", "PLA2",  "Ether lipid", "Phospholipase A2 (O-PC)"),
        r(87, "P-PC",  "P-LPC", "remove1", "PLA2",  "Ether lipid", "Phospholipase A2 (P-PC)"),
        r(88, "O-PE",  "O-LPE", "remove1", "PLA2",  "Ether lipid", "Phospholipase A2 (O-PE)"),
        r(89, "P-PE",  "P-LPE", "remove1", "PLA2",  "Ether lipid", "Phospholipase A2 (P-PE)"),
        r(94, "O-LPC", "O-PC",  "add1",    "LPCAT", "Ether lipid", "Lyso-PAF / LPC acyltransferase"),
        r(90, "O-LPC", "O-LPA", "same",    "lysoPLD", "Ether lipid", "Lysophospholipase D (O-LPC)"),
        r(91, "O-LPE", "O-LPA", "same",    "lysoPLD", "Ether lipid", "Lysophospholipase D (O-LPE)"),
        r(92, "P-LPC", "P-LPA", "same",    "lysoPLD", "Ether lipid", "Lysophospholipase D (P-LPC)"),
        r(93, "P-LPE", "P-LPA", "same",    "lysoPLD", "Ether lipid", "Lysophospholipase D (P-LPE)"),
        # ---- sphingolipids (BioPAN subclasses incl. dihydro dh-) ----
        r(95, "dhSPB", "dhCer", "base",    "CerS",  "Sphingolipid", "Ceramide synthase (sphinganine N-acylation, de novo)"),
        r(21, "dhCer", "Cer",   "desat_base", "DES", "Sphingolipid", "Dihydroceramide desaturase"),
        r(16, "SPB",   "Cer",   "base",    "CerS",  "Sphingolipid", "Ceramide synthase (salvage)"),
        r(15, "Cer",   "SPB",   "debase",  "CDase", "Sphingolipid", "Ceramidase"),
        r(NA, "dhCer", "dhSPB", "debase",  "dhCDase", "Sphingolipid", "Dihydroceramidase (ACER3)"),
        r(17, "Cer",   "SM",    "same",    "SMS",   "Sphingolipid", "Sphingomyelin synthase"),
        r(18, "SM",    "Cer",   "same",    "SMase", "Sphingolipid", "Sphingomyelinase"),
        r(19, "dhCer", "dhSM",  "same",    "SMS",   "Sphingolipid", "Sphingomyelin synthase (dihydro)"),
        r(20, "dhSM",  "dhCer", "same",    "SMase", "Sphingolipid", "Sphingomyelinase (dihydro)"),
        r(43, "SM",    "LysoSM", "debase", "SM-deacylase", "Sphingolipid", "SM deacylase (-> sphingosylphosphocholine)"),
        r(41, "Cer",   "Cer1P", "same",    "CERK",  "Sphingolipid", "Ceramide kinase"),
        r(42, "Cer1P", "Cer",   "same",    "C1PP",  "Sphingolipid", "Ceramide-1-phosphate phosphatase"),
        r(14, "SPB",   "SPBP",  "same",    "SPHK",  "Sphingolipid", "Sphingosine kinase"),
        r(13, "SPBP",  "SPB",   "same",    "SGPP",  "Sphingolipid", "Sphingosine-1-phosphate phosphatase"),
        r(96, "dhSPB", "dhSPBP", "same",   "SPHK",  "Sphingolipid", "Sphingosine kinase (sphinganine)"),
        r(97, "dhSPBP", "dhSPB", "same",   "SGPP",  "Sphingolipid", "S1P phosphatase (sphinganine-1-P)"),
        r(NA, "Cer",   "HexCer", "same",   "GCS",   "Sphingolipid", "Glucosylceramide synthase"),
        r(NA, "HexCer", "Hex2Cer", "same", "LacCerS", "Sphingolipid", "Lactosylceramide synthase"),
        r(NA, "Hex2Cer", "Hex3Cer", "same", "Gb3S", "Sphingolipid", "Gb3 synthase"),
        # ---- fatty acyls ----
        r(NA, "FA",  "CAR", "same",    "CPT1",  "Fatty acyl", "Carnitine palmitoyltransferase 1")
    )
}

#' BioPAN's 30 curated fatty-acid reactions (reaction ids 52-81), "from>to"
.biopan_fa_reactions <- c(
    "16:0>16:1", "16:1>18:1", "16:1>16:2", "18:2>18:3", "18:3>20:3", "16:0>18:0", "18:0>18:1",
    "18:1>18:2", "18:2>20:2", "20:2>20:3", "18:1>20:1", "20:1>22:1", "22:1>24:1", "18:0>20:0",
    "20:0>22:0", "22:0>24:0", "24:0>26:0", "26:0>28:0", "28:0>30:0", "20:3>20:4", "20:4>22:4",
    "22:4>24:4", "24:4>24:5", "18:3>18:4", "18:4>20:4", "20:4>20:5", "20:5>22:5", "22:5>24:5",
    "24:5>24:6", "24:6>34:6")

#' BioPAN's predefined pathways (database table biopan_pathway)
biopan_named_pathways <- function() {
    data.frame(name = c("Triglycerol catabolism", "Triglycerol biosynthesis", "Kennedy pathway",
                        "Biosynthesis of PC", "Biosynthesis of PC", "Biosynthesis of PE",
                        "Biosynthesis of PE", "Biosynthesis of PS", "Biosynthesis of PI",
                        "Biosynthesis of PI", "Biosynthesis of PG", "Biosynthesis of PG",
                        "Biosynthesis of Sphingomyelin", "Biosynthesis of Sphingosine-1-Phosphate",
                        "Biosynthesis of PIPs", "Biosynthesis of PIPs"),
               chain = c("TG>DG>MG", "MG>DG>TG", "LPA>PA>DG", "LPA>PA>DG>PC", "LPA>PA>DG>PE>PC",
                         "LPA>PA>DG>PE", "LPA>PA>DG>PC>PS>PE", "LPA>PA>DG>PC>PS", "LPA>PA>PI",
                         "DG>PA>PI", "LPA>PA>PG", "DG>PA>PG", "dhCer>Cer>SM", "dhCer>Cer>SPB>SPBP",
                         "PI>PIP>PIP2>PIP3", "PIP3>PIP2>PIP>PI"),
               stringsAsFactors = FALSE)
}

# (gene symbols: KEGG Orthology per organism, see 09c_lipid_enzymes.R)


# ==== Subclasses =============================================================

# class-name aliases of the different annotation tools -> BioPAN subclass
.biopan_class_alias <- c(
    Sph = "SPB", So = "SPB", SphP = "SPBP", S1P = "SPBP", SPB1P = "SPBP",
    dhSph = "dhSPB", Sa = "dhSPB", dhS1P = "dhSPBP", SaP = "dhSPBP",
    CerP = "Cer1P", C1P = "Cer1P", LSM = "LysoSM", SPBPC = "LysoSM", SPC = "LysoSM",
    GlcCer = "HexCer", GalCer = "HexCer", LacCer = "Hex2Cer",
    "PC-O" = "O-PC", "PC-P" = "P-PC", "PE-O" = "O-PE", "PE-P" = "P-PE", ePC = "O-PC", ePE = "O-PE",
    "LPC-O" = "O-LPC", "LPE-O" = "O-LPE", "LPC-P" = "P-LPC", "LPE-P" = "P-LPE")

#' BioPAN subclass of one lipid
#'
#' Ether lipids get an "O-" / "P-" prefix (PC O-16:0_18:1 -> O-PC); sphingolipids
#' with a saturated ;O2 base become dihydro (Cer 18:0;O2/16:0 -> dhCer) and
#' 1-deoxy bases (;O / ;O1) "deoxy" (no BioPAN reactions).
biopan_subclass <- function(cls, name, ch) {
    b <- if (cls %in% names(.biopan_class_alias)) .biopan_class_alias[[cls]] else cls
    if (grepl("^[OP]-", b)) return(b)
    ty <- ch$type
    eth <- if (any(ty == "plasmalogen (P-)")) "P-" else if (any(ty == "ether (O-)")) "O-"
           else if (grepl("[ _/(]P-[0-9]", name)) "P-" else if (grepl("[ _/(]O-[0-9]", name)) "O-" else ""
    if (nzchar(eth)) return(paste0(eth, b))
    k <- which(ty == "sphingoid base")
    if (length(k) && b %in% c("Cer", "SM", "SPB", "SPBP", "HexCer", "Cer1P", "LysoSM")) {
        k <- k[1]
        if (ch$mod[k] %in% c(";O", ";O1")) return(paste0("deoxy", b))
        if (ch$db[k] == 0 && ch$mod[k] == ";O2" && b %in% c("Cer", "SM", "SPB", "SPBP")) return(paste0("dh", b))
    }
    b
}


# ==== Species table ==========================================================

#' Per-lipid structure used for matching
#' @return data.frame(feature_id, cls (BioPAN subclass), lipid_class (input),
#'   C, DB, ether (character signature), resolved, chains (list of
#'   "type|C:DB" keys), base, acyl_C)
biopan_species <- function(row_data) {
    ids <- as.character(row_data$feature_id)
    nms <- as.character(row_data$Name %||% row_data$feature_id)
    cls <- as.character(row_data$lipid_class)
    out <- lapply(seq_along(ids), function(i) {
        ch <- parse_shorthand_chains(nms[i], cls[i])
        res <- isTRUE(attr(ch, "resolved")) && nrow(ch) > 0
        Cs <- row_data$total_carbons[i]; Ds <- row_data$total_double_bonds[i]
        if (res) { Cs <- sum(ch$carbons); Ds <- sum(ch$db) }
        eth <- if (res) paste(sort(paste0(ch$type[ch$type %in% c("ether (O-)", "plasmalogen (P-)")],
                                          ch$chain[ch$type %in% c("ether (O-)", "plasmalogen (P-)")])), collapse = ",")
               else if (grepl(" O-", nms[i], fixed = TRUE)) "O?" else if (grepl(" P-", nms[i], fixed = TRUE)) "P?" else ""
        keys <- if (res) paste(ch$type, ch$chain, sep = "|") else character(0)
        base <- if (res && any(ch$type == "sphingoid base")) ch$chain[ch$type == "sphingoid base"][1] else NA_character_
        acylC <- if (res && any(ch$type == "acyl")) ch$carbons[ch$type == "acyl"][1] else NA_integer_
        list(feature_id = ids[i], cls = biopan_subclass(cls[i], nms[i], ch), C = as.integer(Cs),
             DB = as.integer(Ds), ether = eth, resolved = res, chains = keys, base = base, acyl_C = acylC)
    })
    df <- data.frame(feature_id = ids,
                     cls = vapply(out, `[[`, character(1), "cls"),
                     lipid_class = cls,
                     C = vapply(out, function(x) x$C %||% NA_integer_, integer(1)),
                     DB = vapply(out, function(x) x$DB %||% NA_integer_, integer(1)),
                     ether = vapply(out, `[[`, character(1), "ether"),
                     resolved = vapply(out, `[[`, logical(1), "resolved"),
                     base = vapply(out, `[[`, character(1), "base"),
                     acyl_C = vapply(out, function(x) as.integer(x$acyl_C), integer(1)),
                     stringsAsFactors = FALSE)
    df$chains <- lapply(out, `[[`, "chains")
    df
}

# multiset difference a - b (character vectors); NULL if b is not contained in a
.ms_minus <- function(a, b) {
    for (x in b) { k <- match(x, a); if (is.na(k)) return(NULL); a <- a[-k] }
    a
}
.plausible_fa <- function(c, d) !is.na(c) & !is.na(d) & c >= 2 & c <= 28 & d >= 0 & d <= 6


#' Link individual lipids by the reaction rules
#' @return data.frame(rule_id, reactant, product, extra_chain, resolved_link)
biopan_species_links <- function(sp, rules = biopan_reaction_rules()) {
    links <- list()
    for (k in seq_len(nrow(rules))) {
        ru <- rules[k, ]
        ri <- which(sp$cls == ru$reactant & !is.na(sp$C))
        pj <- which(sp$cls == ru$product  & !is.na(sp$C))
        if (length(ri) == 0 || length(pj) == 0) next
        # vectorised pre-filter on carbon / double-bond arithmetic
        dC <- outer(sp$C[pj], sp$C[ri], "-"); dD <- outer(sp$DB[pj], sp$DB[ri], "-")
        cand <- switch(ru$kind,
            same = dC == 0 & dD == 0,
            add1 = dC >= 2 & dC <= 28 & dD >= 0 & dD <= 6,
            add2 = dC >= 24 & dC <= 48 & dD >= 0 & dD <= 12,
            remove1 = -dC >= 2 & -dC <= 28 & -dD >= 0 & -dD <= 6,
            base = dC >= 2 & dC <= 28 & dD >= 0 & dD <= 6,
            debase = -dC >= 2 & -dC <= 28 & -dD >= 0 & -dD <= 6,
            desat_base = dC == 0 & dD == 1,
            ether = dC == 0 & dD == 0,
            matrix(FALSE, length(pj), length(ri)))
        idx <- which(cand, arr.ind = TRUE)
        if (nrow(idx) == 0) next
        for (m in seq_len(nrow(idx))) {
            i <- ri[idx[m, 2]]; j <- pj[idx[m, 1]]
            if (i == j) next
            rc <- sp$chains[[i]]; pc <- sp$chains[[j]]
            both <- sp$resolved[i] && sp$resolved[j]
            extra <- NA_character_; ok <- FALSE
            if (ru$kind == "same") {
                ok <- if (both) length(rc) == length(pc) && all(sort(rc) == sort(pc)) else sp$ether[i] == sp$ether[j]
            } else if (ru$kind == "add1") {
                if (both) { d <- .ms_minus(pc, rc); ok <- !is.null(d) && length(d) == 1 && grepl("^acyl[|]", d)
                            if (ok) extra <- sub("^acyl[|]", "", d)
                } else ok <- sp$ether[i] == sp$ether[j]
                if (ok && is.na(extra)) extra <- paste0(sp$C[j] - sp$C[i], ":", sp$DB[j] - sp$DB[i])
            } else if (ru$kind == "add2") {
                ok <- if (both) { d <- .ms_minus(pc, rc); !is.null(d) && length(d) == 2 } else TRUE
            } else if (ru$kind == "remove1") {
                # hydrolysis releases an ACYL chain (an ether chain stays on the lyso lipid)
                if (both) { d <- .ms_minus(rc, pc); ok <- !is.null(d) && length(d) == 1 && grepl("^acyl[|]", d)
                            if (ok) extra <- sub("^[^|]*[|]", "", d)
                } else ok <- sp$ether[i] == sp$ether[j] || sp$ether[j] == ""
                if (ok && is.na(extra)) extra <- paste0(sp$C[i] - sp$C[j], ":", sp$DB[i] - sp$DB[j])
            } else if (ru$kind == "base") {
                ok <- both && !is.na(sp$base[j]) && !is.na(sp$base[i]) && sp$base[j] == sp$base[i] && length(pc) == 2
                if (ok) extra <- sub("^acyl[|]", "", setdiff(pc, paste0("sphingoid base|", sp$base[i]))[1])
            } else if (ru$kind == "debase") {
                # N-deacylation: the product is the reactant's sphingoid base alone
                bk <- paste0("sphingoid base|", sp$base[i])
                ok <- !is.na(sp$base[i]) && sp$resolved[i] && length(rc) == 2 &&
                      ((sp$resolved[j] && length(pc) == 1 && pc == bk) ||
                       (!sp$resolved[j] && paste0(sp$C[j], ":", sp$DB[j]) == sp$base[i]))
                if (ok) extra <- sub("^acyl[|]", "", setdiff(rc, bk)[1])
            } else if (ru$kind == "desat_base") {
                if (both && !is.na(sp$base[i]) && !is.na(sp$base[j])) {
                    rb <- as.integer(strsplit(sp$base[i], ":")[[1]]); pb <- as.integer(strsplit(sp$base[j], ":")[[1]])
                    ok <- rb[1] == pb[1] && rb[2] == 0 && pb[2] == 1 &&
                          setequal(setdiff(rc, paste0("sphingoid base|", sp$base[i])),
                                   setdiff(pc, paste0("sphingoid base|", sp$base[j])))
                }
            } else if (ru$kind == "ether") {
                if (both) {
                    ro <- grep("^ether [(]O-[)][|]", rc, value = TRUE)
                    pp <- grep("^plasmalogen [(]P-[)][|]", pc, value = TRUE)
                    ok <- length(ro) == 1 && length(pp) == 1 &&
                          sub(".*[|]", "", ro) == sub(".*[|]", "", pp) &&
                          setequal(setdiff(rc, ro), setdiff(pc, pp))
                } else ok <- TRUE
            }
            if (isTRUE(ok)) links[[length(links) + 1]] <- list(k, sp$feature_id[i], sp$feature_id[j], extra, both)
        }
    }
    if (length(links) == 0) return(NULL)
    data.frame(rule_id = vapply(links, `[[`, numeric(1), 1),
               reactant = vapply(links, `[[`, character(1), 2),
               product = vapply(links, `[[`, character(1), 3),
               extra_chain = vapply(links, function(x) as.character(x[[4]]), character(1)),
               resolved_link = vapply(links, `[[`, logical(1), 5), stringsAsFactors = FALSE)
}


# ==== Statistics ==============================================================

#' limma on rows of a log-ratio matrix, per contrast -> signed Z
#' @param block optional factor (subject / pair id) for a paired design.
.ratio_stats <- function(lr, condition, contrasts, block = NULL) {
    lr <- lr[apply(lr, 1, function(x) sum(is.finite(x)) >= 3 && stats::sd(x, na.rm = TRUE) > 0), , drop = FALSE]
    if (nrow(lr) == 0 || is.null(contrasts) || nrow(contrasts) == 0) return(NULL)
    safe <- make.names(unique(condition))
    f <- factor(make.names(condition), levels = safe)
    if (!is.null(block)) {
        b <- factor(make.names(block))
        design <- stats::model.matrix(~ 0 + f + b)
        colnames(design)[seq_along(safe)] <- safe
    } else {
        design <- stats::model.matrix(~ 0 + f); colnames(design) <- safe
    }
    fit <- limma::lmFit(lr, design)
    do.call(rbind, lapply(seq_len(nrow(contrasts)), function(i) {
        cm <- limma::makeContrasts(contrasts = paste0(make.names(contrasts$num[i]), " - ",
                                                      make.names(contrasts$den[i])), levels = design)
        tt <- limma::topTable(limma::eBayes(limma::contrasts.fit(fit, cm)), coef = 1,
                              number = Inf, sort.by = "none")
        z <- sign(tt$t) * stats::qnorm(1 - tt$P.Value / 2)
        z[!is.finite(z)] <- sign(tt$t[!is.finite(z)]) * 8
        data.frame(id = rownames(tt), contrast = contrasts$label[i], log2_ratio_diff = tt$logFC,
                   z_score = round(z, 3), p_value = tt$P.Value,
                   fdr = stats::p.adjust(tt$P.Value, "BH"), stringsAsFactors = FALSE)
    }))
}

#' Metadata column that defines the pairing for BioPAN, or NULL
#'
#' Same convention as the lipid DE: an explicit \code{pathway$paired_by} wins
#' (\code{none} / \code{false} switch pairing off); otherwise the pairing column
#' of the DE step is used (\code{de$pairing_column}, or an auto-detected
#' \code{pair_id} / \code{pair} / \code{pairing} column in the metadata).
#' @return list(col = column name or NULL, auto = TRUE when taken from the DE)
.biopan_pairing_col <- function(pre, config, pw_cfg) {
    pb <- pw_cfg$paired_by
    if (isFALSE(pb) || (is.character(pb) && tolower(trimws(pb)) %in% c("none", "false", "no")))
        return(list(col = NULL, auto = FALSE))
    if (is.character(pb) && length(pb) == 1 && nzchar(pb)) {
        cols <- colnames(pre$meta)   # same spelling tolerance as the DE step
        ci <- cols[gsub("[^a-z0-9]", "", tolower(cols)) == gsub("[^a-z0-9]", "", tolower(pb))]
        return(list(col = if (pb %in% cols || length(ci) == 0) pb else ci[1], auto = FALSE))
    }
    col <- lipid_resolve_pairing_column_metab(config$modes$lipidomics$de %||% list(), pre$meta)
    list(col = col, auto = !is.null(col))
}

#' Pairing factor for a paired design, or NULL
#' @param quiet TRUE when the column was picked automatically from the DE
#'   settings: an unusable pairing then falls back to unpaired with a message
#'   instead of a warning (the same metadata may serve unpaired contrasts).
.biopan_block <- function(pre, ctx, paired_by, quiet = FALSE) {
    if (is.null(paired_by) || !nzchar(paired_by)) return(NULL)
    note <- function(txt) if (quiet) message(txt) else warning(txt, call. = FALSE)
    meta <- pre$meta[match(colnames(ctx$mat), pre$meta[[ctx$sample_col]]), , drop = FALSE]
    if (!paired_by %in% names(meta)) {
        note(paste0("BioPAN: paired_by column '", paired_by, "' not in metadata -- unpaired analysis"))
        return(NULL)
    }
    b <- as.character(meta[[paired_by]])
    # a pair id must occur in more than one group for at least two pairs
    n_grp <- tapply(ctx$condition, b, function(x) length(unique(x)))
    if (anyNA(b) || sum(n_grp > 1) < 2) {
        note(paste0("BioPAN: '", paired_by, "' does not pair samples across groups -- unpaired analysis"))
        return(NULL)
    }
    b
}

#' BioPAN pathway search on the class-level reactions of one contrast
#'
#' From every subclass, follow the reactions (largest Z first) while the
#' combined Z of the chain (sum / sqrt(n), BioPAN) stays above 1.645 (active)
#' or below -1.645 (suppressed); a chain that is extended replaces its parent,
#' so the longest significant chains are kept. Classes are not revisited.
.biopan_pathway_search <- function(cl, z_cut = stats::qnorm(0.95), max_steps = 6) {
    found <- list()
    for (sgn in c(1, -1)) {
        z <- sgn * cl$z_score
        rec <- list()
        walk <- function(path_rows, node, visited) {
            nb <- which(cl$reactant_class == node & !cl$product_class %in% visited)
            nb <- nb[order(-z[nb])]
            for (e in nb) {
                pr <- c(path_rows, e)
                zc <- sum(z[pr]) / sqrt(length(pr))
                if (zc > z_cut) {
                    key <- paste(pr, collapse = "-")
                    rec[[key]] <<- pr
                    if (length(path_rows)) rec[[paste(path_rows, collapse = "-")]] <<- NULL
                    if (length(pr) < max_steps)
                        walk(pr, cl$product_class[e], c(visited, cl$product_class[e]))
                }
            }
        }
        for (root in unique(cl$reactant_class)) walk(integer(0), root, root)
        for (pr in rec) found[[length(found) + 1]] <- list(rows = pr, sgn = sgn)
    }
    found
}


#' Full BioPAN-style analysis
#'
#' @param pre, config pipeline objects (uses pre$expr_norm_lin, row_data, meta).
#' @param organism   any organism (KEGG code / name; 09c_lipid_enzymes.R).
#' @return list(class = class-level reactions (09_lipid_pathway.R column
#'   layout, per contrast), species, fatty_acid, pathways, links, species_table)
run_biopan <- function(pre, config, organism = "human") {
    ctx <- lipid_class_context(pre, config)
    if (is.null(ctx$contrasts) || nrow(ctx$contrasts) == 0) return(NULL)
    pw_cfg <- config$modes$lipidomics$pathway %||% list()
    rules <- biopan_reaction_rules()
    sp <- biopan_species(pre$row_data)
    sp <- sp[sp$feature_id %in% rownames(ctx$mat), , drop = FALSE]
    lg <- log2(pmax(ctx$mat, 0) + 1)
    pair_cfg <- .biopan_pairing_col(pre, config, pw_cfg)
    block <- .biopan_block(pre, ctx, pair_cfg$col, quiet = pair_cfg$auto)
    if (!is.null(block))
        message("BioPAN: PAIRED design via '", pair_cfg$col, "'",
                if (pair_cfg$auto) " (taken from the DE pairing column)" else "")
    # genes of the configured organism via KEGG Orthology (09c_lipid_enzymes.R)
    org   <- resolve_kegg_org(organism)
    genes <- tryCatch(lipid_enzyme_genes(org), error = function(e) NULL)
    lab   <- function(keys) lipid_enzyme_label(keys, genes, org)
    out <- list(species_table = sp, rules = rules, organism = org, paired = !is.null(block))

    # ---- 1. class level (BioPAN "subclass" level) ----
    tot <- category_totals(ctx$mat, data.frame(feature_id = sp$feature_id, category = sp$cls))
    ltot <- log2(pmax(tot, 0) + 1)
    cr <- rules[rules$reactant %in% rownames(tot) & rules$product %in% rownames(tot) &
                rules$reactant != rules$product, , drop = FALSE]
    if (nrow(cr) > 0) {
        lr <- ltot[cr$product, , drop = FALSE] - ltot[cr$reactant, , drop = FALSE]
        rownames(lr) <- paste0("r", seq_len(nrow(cr)))
        st <- .ratio_stats(lr, ctx$condition, ctx$contrasts, block)
        if (!is.null(st)) {
            k <- as.integer(sub("^r", "", st$id))
            n_sp <- table(sp$cls)
            out$class <- data.frame(
                contrast = st$contrast,
                reaction = paste0(cr$reactant[k], " -> ", cr$product[k], " (", cr$enzyme[k], ")"),
                reactant_class = cr$reactant[k], product_class = cr$product[k],
                enzyme = cr$enzyme[k], reaction_type = cr$kind[k], pathway_group = cr$group[k],
                z_score = st$z_score, p_value = st$p_value, p_adjusted = st$fdr,
                direction = ifelse(st$z_score > 0, "activated", "deactivated"),
                n_reactant_species = as.integer(n_sp[cr$reactant[k]]),
                n_product_species = as.integer(n_sp[cr$product[k]]),
                gene_symbol = lab(cr$enzyme[k]),
                description = cr$description[k], source = cr$source[k], stringsAsFactors = FALSE)
        }
    }

    # ---- 2. species level ----
    links <- biopan_species_links(sp, rules)
    # BioPAN only links acylation / hydrolysis species when the fatty acid
    # (chain) is itself measured; optional here (default: chain arithmetic only)
    if (isTRUE(pw_cfg$require_free_fa) && !is.null(links)) {
        fa_ch <- unique(unlist(sp$chains[sp$cls == "FA"]))
        fa_ch <- sub("^[^|]*[|]", "", fa_ch)
        needs <- rules$kind[links$rule_id] %in% c("add1", "remove1", "base", "debase")
        links <- links[!needs | links$extra_chain %in% fa_ch, , drop = FALSE]
    }
    out$links <- links
    if (!is.null(links) && nrow(links) > 0) {
        lr <- lg[links$product, , drop = FALSE] - lg[links$reactant, , drop = FALSE]
        rownames(lr) <- paste0("s", seq_len(nrow(links)))
        st <- .ratio_stats(lr, ctx$condition, ctx$contrasts, block)
        if (!is.null(st)) {
            k <- as.integer(sub("^s", "", st$id))
            L <- links[k, ]; ru <- rules[L$rule_id, ]
            ekey <- ru$enzyme
            cers <- ru$kind == "base" & !is.na(L$extra_chain)
            if (any(cers)) {   # CerS isoform by N-acyl chain length
                ac <- as.integer(sub(":.*", "", L$extra_chain[cers]))
                ekey[cers] <- ifelse(ac <= 16, "CerS_C14_16", ifelse(ac == 18, "CerS_C18",
                                ifelse(ac <= 24, "CerS_C20_24", "CerS_C26")))
            }
            out$species <- data.frame(
                contrast = st$contrast, reactant = L$reactant, product = L$product,
                reaction = paste0(ru$reactant, " -> ", ru$product), enzyme = ru$enzyme,
                gene_symbol = lab(ekey), chain_change = L$extra_chain,
                matched_by = ifelse(L$resolved_link, "chains", "sum composition"),
                z_score = st$z_score, p_value = st$p_value, fdr = st$fdr,
                direction = ifelse(st$z_score > 0, "activated", "deactivated"),
                source = ru$source, stringsAsFactors = FALSE)
            out$species <- out$species[order(out$species$contrast, -abs(out$species$z_score)), ]
        }
    }

    # ---- 3. fatty-acid level (elongation / desaturation of chains) ----
    chains <- lipid_chain_table(pre$row_data)
    chains <- chains[chains$type == "acyl" & chains$feature_id %in% rownames(ctx$mat), , drop = FALSE]
    if (nrow(chains) > 0) {
        chains$category <- chains$chain
        ft <- category_totals(ctx$mat, chains[, c("feature_id", "category")])
        cc <- do.call(rbind, strsplit(rownames(ft), ":")); cC <- as.integer(cc[, 1]); cD <- as.integer(cc[, 2])
        pairs <- list()
        for (i in seq_along(cC)) {
            e <- which(cC == cC[i] + 2 & cD == cD[i])
            s <- which(cC == cC[i] & cD == cD[i] + 1)
            if (length(e)) pairs[[length(pairs) + 1]] <- data.frame(from = rownames(ft)[i], to = rownames(ft)[e],
                                                                   step = "elongation", enzyme = paste(fa_step_enzymes(cC[i], cD[i], "elongation"), collapse = ","))
            if (length(s)) pairs[[length(pairs) + 1]] <- data.frame(from = rownames(ft)[i], to = rownames(ft)[s],
                                                                   step = "desaturation", enzyme = paste(fa_step_enzymes(cC[i], cD[i], "desaturation"), collapse = ","))
        }
        if (length(pairs)) {
            pr <- do.call(rbind, pairs)
            lft <- log2(pmax(ft, 0) + 1)
            lr <- lft[pr$to, , drop = FALSE] - lft[pr$from, , drop = FALSE]
            rownames(lr) <- paste0("f", seq_len(nrow(pr)))
            st <- .ratio_stats(lr, ctx$condition, ctx$contrasts, block)
            if (!is.null(st)) {
                k <- as.integer(sub("^f", "", st$id))
                out$fatty_acid <- data.frame(contrast = st$contrast,
                    reaction = paste0("FA ", pr$from[k], " -> FA ", pr$to[k]), step = pr$step[k],
                    enzyme = pr$enzyme[k], gene_symbol = lab(pr$enzyme[k]),
                    z_score = st$z_score, p_value = st$p_value, fdr = st$fdr,
                    direction = ifelse(st$z_score > 0, "activated", "deactivated"),
                    in_biopan = paste0(pr$from[k], ">", pr$to[k]) %in% .biopan_fa_reactions,
                    stringsAsFactors = FALSE)
            }
        }
    }

    # ---- 4. pathways: BioPAN pathway search on the class-level reactions ----
    if (!is.null(out$class) && nrow(out$class) > 0) {
        named <- biopan_named_pathways()
        max_steps <- as.integer(pw_cfg$max_pathway_steps %||% 6L)
        pw <- list()
        for (ct in unique(out$class$contrast)) {
            cl <- out$class[out$class$contrast == ct, , drop = FALSE]
            for (fp in .biopan_pathway_search(cl, max_steps = max_steps)) {
                pth <- fp$rows; z <- cl$z_score[pth]
                nodes <- c(cl$reactant_class[pth[1]], cl$product_class[pth])
                chain <- paste(nodes, collapse = ">")
                nm <- named$name[vapply(named$chain, function(x) grepl(x, chain, fixed = TRUE), logical(1))]
                pw[[length(pw) + 1]] <- data.frame(contrast = ct,
                    pathway = paste(nodes, collapse = " -> "),
                    status = if (fp$sgn > 0) "active" else "suppressed",
                    z_score = round(sum(z) / sqrt(length(z)), 3),
                    steps = length(pth), step_z = paste(sprintf("%.2f", z), collapse = " | "),
                    all_steps_agree = all(sign(z) == fp$sgn),
                    enzymes = paste(cl$enzyme[pth], collapse = ", "),
                    biopan_pathway = paste(unique(nm), collapse = "; "),
                    stringsAsFactors = FALSE)
            }
        }
        if (length(pw)) {
            out$pathways <- do.call(rbind, pw)
            out$pathways <- out$pathways[order(out$pathways$contrast, -abs(out$pathways$z_score)), ]
            rownames(out$pathways) <- NULL
        }
    }
    out$contrasts <- ctx$contrasts
    out
}
