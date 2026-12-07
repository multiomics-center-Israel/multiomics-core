# R/domain/lipidomics/09d_fla_indices.R
#
# Functional Lipid Analysis (FLA) -- the 42 functional lipid indices of
# LipidOne (Alabed et al. 2026, Bioinformatics 42(3):btag090; LipidOne FLA core
# v1.0.0, R. M. Pellegrino, Zenodo 10.5281/zenodo.18468230, MIT licence).
# 2026-10-01: port of FLA.R `calculate_indices_full()` -- same index definitions
# and lipid-name rules, so values reproduce LipidOne. Differences from FLA.R:
#   * works on a matrix (lipids x samples) instead of LMS.txt / setwd();
#   * lipid names are first converted to LipidOne's convention (ether classes
#     as "PC-O 16:0_18:1", see fla_lipidone_names());
#   * a ratio with a zero denominator is NA (FLA.R: Inf/NaN for most indices).
# The original's quirks are kept on purpose (documented in fla_index_library()).
#
# Plain ASCII.


# ==== Names ==================================================================

#' Lipid names in LipidOne convention (class prefix decides membership)
#'
#' LipidOne matches indices by the start of the name ("^PC", "^PC-O", ...).
#' Our shorthand writes ether lipids as "PC O-16:0_18:1" / "PE P-18:0/20:4";
#' LipidOne expects "PC-O ..." / "PE-P ..." (else they would count as plain PC).
fla_lipidone_names <- function(names) {
    n <- trimws(as.character(names))
    n <- sub("^([A-Za-z]+) ([OP])-", "\\1-\\2 ", n)   # "PC O-34:1" -> "PC-O 34:1"
    n
}


# ==== Index computation (port of FLA.R) ======================================

#' Compute the 42 FLA indices
#'
#' @param mat numeric matrix, lipids (rows, LipidOne-style names as rownames)
#'   x samples (columns); linear intensities.
#' @return data.frame samples x 42 indices (column names as in LipidOne).
fla_compute_indices <- function(mat) {
    mat <- as.matrix(mat)
    storage.mode(mat) <- "double"
    rn <- rownames(mat)

    chains_in_name <- function(name) unname(unlist(regmatches(name, gregexpr("[0-9]+:[0-9]+", name))))
    decode_chain <- function(name) {
        ch <- chains_in_name(name)
        if (length(ch) == 0) return(data.frame(C = integer(0), DB = integer(0)))
        p <- do.call(rbind, strsplit(ch, ":"))
        data.frame(C = as.numeric(p[, 1]), DB = as.numeric(p[, 2]))
    }
    safe_div <- function(num, den) ifelse(is.finite(den) & den > 0, num / den, NA_real_)
    rows_starting <- function(prefix) grep(paste0("^", prefix), rn)
    rows_starting_only <- function(prefix, exclude_dash = c("O", "P"))
        grep(paste0("^", prefix, "(?!-", paste(exclude_dash, collapse = "|"), ")"), rn, perl = TRUE)
    rows_starting_any <- function(prefixes) grep(paste0("^(", paste(prefixes, collapse = "|"), ")"), rn)

    chain_str_list <- lapply(rn, chains_in_name)
    LPC_rows <- rows_starting("LPC"); LPE_rows <- rows_starting("LPE")
    PC_rows  <- rows_starting("PC");  PE_rows  <- rows_starting("PE")
    Cer_rows <- rows_starting("Cer"); SM_rows  <- rows_starting("SM")
    TG_rows  <- rows_starting("TG");  DG_rows  <- rows_starting("DG")
    CE_rows  <- rows_starting("CE");  PA_rows  <- rows_starting("PA")
    FA_rows  <- unique(c(grep("^FA(\\b|[_\\s])", rn, perl = TRUE), grep("^FFA(\\b|[_\\s])", rn, perl = TRUE)))
    PL_rows      <- rows_starting_any(c("PC", "PE", "PG", "PI", "PS"))
    Struct_rows  <- rows_starting_any(c("PC", "PE", "SM"))
    Energy_rows  <- rows_starting_any(c("TG", "DG"))
    Polar_rows   <- rows_starting_any(c("PC", "PE", "PG", "PI", "PS", "SM", "LPC", "LPE", "PE-O"))
    Neutral_rows <- rows_starting_any(c("TG", "CE"))
    Lyso_rows    <- rows_starting_any(c("LPC", "LPE"))
    Ether_rows   <- rows_starting_any(c("PE-O", "PC-O", "LPC-O", "LPE-O"))
    OxPL_rows <- which(grepl("^Ox(PC|PE|PG|PI|PS)", rn) | (grepl("^(PC|PE|PG|PI|PS)", rn) & grepl(";O", rn)))
    PL_only_rows <- which(grepl("^(PC|PE|PG|PI|PS)", rn) & !grepl("^(PC-O|PE-O|LPC-O|LPE-O)", rn))
    ferroptosis_rows <- grep("^(PC|PE|PE-P|PC-P).*(_20:4|_22:4|_22:6)", rn, ignore.case = TRUE)
    CL_rows <- rows_starting("CL"); CAR_rows <- rows_starting("CAR"); BMP_rows <- rows_starting("BMP")
    GM3_rows <- rows_starting("GM3"); GM2_rows <- rows_starting("GM2")

    all_chains <- lapply(rn, decode_chain)
    db_per_row <- vapply(all_chains, function(x) if (nrow(x)) sum(x$DB) else 0, numeric(1))
    has <- function(f) which(vapply(all_chains, f, logical(1)))
    chain_20_4 <- has(function(c) any(c$C == 20 & c$DB == 4))
    chain_22_6 <- has(function(c) any(c$C == 22 & c$DB == 6))
    chain_18_2 <- has(function(c) any(c$C == 18 & c$DB == 2))
    chain_18_3 <- has(function(c) any(c$C == 18 & c$DB == 3))
    sat_idx   <- has(function(x) any(x$DB == 0))
    unsat_idx <- has(function(x) any(x$DB > 0))
    mono_idx  <- has(function(x) any(x$DB == 1))
    poly_idx  <- has(function(x) any(x$DB > 1))
    short_idx <- has(function(x) any(x$C <= 14))
    long_idx  <- has(function(x) any(x$C >= 20))
    even_idx  <- has(function(x) all(x$C %% 2 == 0))
    odd_idx   <- has(function(x) any(x$C %% 2 == 1))
    pc_unsat  <- vapply(all_chains, function(c) any(c$DB > 0), logical(1))
    pc_sat    <- vapply(all_chains, function(c) all(c$DB == 0), logical(1))
    Chol_rows <- which(tolower(rn) %in% c("cholesterol", "free cholesterol", "chol", "fc"))
    PC_core <- rows_starting_only("PC"); PE_core <- rows_starting_only("PE")
    PS_core <- rows_starting_only("PS"); PI_core <- rows_starting_only("PI")
    GPL_etherP <- rows_starting_any(c("PC-O", "PC-P", "PE-O", "PE-P", "PS-O", "PS-P", "PI-O", "PI-P"))
    GPL_mem <- setdiff(unique(c(PC_core, PE_core, PS_core, PI_core, GPL_etherP)), OxPL_rows)
    PLmem_with_SM <- unique(c(GPL_mem, SM_rows))
    lyso_O_rows <- rows_starting_any(c("LPC-O", "LPE-O"))
    lyso_P_rows <- rows_starting_any(c("LPC-P", "LPE-P"))
    lyso_acyl_rows <- setdiff(Lyso_rows, c(lyso_O_rows, lyso_P_rows))
    PCPE_acyl_rows <- c(rows_starting_only("PC"), rows_starting_only("PE"))
    PCPE_O_rows <- rows_starting_any(c("PC-O", "PE-O"))
    PCPE_P_rows <- rows_starting_any(c("PC-P", "PE-P"))
    rows_matching_chains <- function(cand, keys) {
        if (!length(keys) || !length(cand)) return(integer(0))
        cand[vapply(cand, function(i) any(chain_str_list[[i]] %in% keys), logical(1))]
    }
    active_lyso_chains <- function(x, rows) {
        if (!length(rows)) return(character(0))
        unique(unlist(chain_str_list[rows[which(x[rows] > 0 & !is.na(x[rows]))]]))
    }
    PI_rows_any <- rows_starting_any(c("PI", "PI-O")); PL4_rows <- rows_starting_any(c("PC", "PE", "PG", "PS"))

    one <- function(x) {
        S <- function(i) sum(x[i], na.rm = TRUE)
        R <- function(a, b) safe_div(a, b)
        tot <- sum(x, na.rm = TRUE)
        oxpl <- S(OxPL_rows); pl <- S(PL_only_rows)
        dacyl <- rows_matching_chains(PCPE_acyl_rows, active_lyso_chains(x, lyso_acyl_rows))
        dO <- rows_matching_chains(PCPE_O_rows, active_lyso_chains(x, lyso_O_rows))
        dP <- rows_matching_chains(PCPE_P_rows, active_lyso_chains(x, lyso_P_rows))
        c("AA/DHA Index"           = R(S(chain_20_4), S(chain_22_6)),
          "omega6/omega3 Index"    = R(S(chain_18_2) + S(chain_20_4), S(chain_18_3) + S(chain_22_6)),
          "Mono/Poly Ratio"        = R(S(mono_idx), S(poly_idx)),
          "Saturation Index"       = R(S(sat_idx), S(unsat_idx)),
          "Long/Medium Chain"      = R(S(long_idx), S(short_idx)),
          "Odd/Even Chain"         = R(S(odd_idx), S(even_idx)),
          "Short/Long Chain"       = R(S(short_idx), S(long_idx)),
          "LPC/PC Index"           = R(S(LPC_rows), S(PC_rows)),
          "LPE/PE Index"           = R(S(LPE_rows), S(PE_rows)),
          "PE/PC Index"            = R(S(PE_rows), S(PC_rows)),
          "Cer/SM Index"           = R(S(Cer_rows), S(SM_rows)),
          "TG/CE Index"            = R(S(TG_rows), S(CE_rows)),
          "DG/TG Index"            = R(S(DG_rows), S(TG_rows)),
          "SM/PC Index"            = R(S(SM_rows), S(PC_rows)),
          "PC Unsat/Sat Index"     = R(S(pc_unsat), S(pc_sat)),
          "Structural/Energetic"   = R(S(Struct_rows), S(Energy_rows)),
          "PI/PL Index"            = R(S(PI_rows_any), S(PL4_rows)),
          "Neutral/Polar"          = R(S(Neutral_rows), S(Polar_rows)),
          "Ether Lipid Fraction"   = R(S(Ether_rows), tot - S(Ether_rows)),
          "Ceramide Fraction"      = R(S(Cer_rows), tot - S(Cer_rows)),
          "Storage Index"          = R(S(TG_rows), tot - S(TG_rows)),
          "OxPL/PL Index"          = R(oxpl, pl - oxpl),
          "PL/SM Index"            = R(S(PL_rows), S(SM_rows)),
          "TG/PL Index"            = R(S(TG_rows), S(PL_rows)),
          "TG/FA Index"            = R(S(TG_rows), S(FA_rows)),
          "CE/Total Index"         = R(S(CE_rows), tot - S(CE_rows)),
          "Energy Load Index"      = R(S(TG_rows) + S(DG_rows) + S(CE_rows), tot - S(TG_rows) - S(DG_rows) - S(CE_rows)),
          "(LPC+LPE)/PL Index"     = R(S(LPC_rows) + S(LPE_rows), S(PL_rows)),
          "Membrane Fluidity Index" = R(S(PC_rows), S(PE_rows) + S(SM_rows)),
          "Double Bond Index"      = sum(x * db_per_row, na.rm = TRUE) / (tot + 1e-12),
          "Cardiolipin Fraction"   = R(S(CL_rows), tot - S(CL_rows)),
          "Acylcarnitine Fraction" = R(S(CAR_rows), tot - S(CAR_rows)),
          "BMP Fraction"           = R(S(BMP_rows), tot - S(BMP_rows)),
          "GM3/GM2 Ratio"          = R(S(GM3_rows), S(GM2_rows)),
          "Ferroptosis Susceptibility Index" = R(S(ferroptosis_rows), tot - S(ferroptosis_rows)),
          "DG/PL Index"            = R(S(DG_rows), S(PL_rows)),
          "PA/PL Index"            = R(S(PA_rows), S(PL_rows)),
          "Lyso/PL (matched)"      = R(S(lyso_acyl_rows), S(dacyl)),
          "Lyso-O/PL-O (matched)"  = R(S(lyso_O_rows), S(dO)),
          "Lyso-P/PL-P (matched)"  = R(S(lyso_P_rows), S(dP)),
          "Chol/PLmem Index"       = R(S(Chol_rows), S(PLmem_with_SM)),
          "Chol/SM Index"          = R(S(Chol_rows), S(SM_rows)))
    }
    out <- t(apply(mat, 2, one))
    out <- as.data.frame(out, check.names = FALSE)
    out[] <- lapply(out, function(v) { v[!is.finite(v)] <- NA_real_; v })
    out
}


# ==== Index library ==========================================================

# Path of a pipeline resource file (project root; found also when the working
# directory is a sub-folder, e.g. while the report renders)
.fla_resource <- function(f) {
    d <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
    for (i in 1:6) {
        cand <- file.path(d, "resources", "lipidomics", f)
        if (file.exists(cand)) return(cand)
        d <- dirname(d)
    }
    NA_character_
}

#' The 42 FLA indices (2026-10-01): LipidOne's Table S1 (supplement of
#' Alabed et al. 2026, CC BY) from resources/lipidomics/fla_index_library.tsv
#' -- function, formula, proteins (human symbols of Table S2), reference,
#' biochemical description and the interpretation sentence for an increase
#' ("up", EXP >> CTRL) / decrease ("down") in the FIRST group of a contrast.
#' Falls back to the built-in table below if the file is missing.
fla_index_library <- function() {
    f <- .fla_resource("fla_index_library.tsv")
    if (!is.na(f)) {
        lib <- utils::read.delim(f, stringsAsFactors = FALSE, fileEncoding = "UTF-8", quote = "\"",
                                 na.strings = character(0), check.names = FALSE)
        if (nrow(lib) == 42 && all(c("index", "fun", "up", "down") %in% names(lib))) return(lib)
    }
    lib <- .fla_index_library_builtin()
    lib$description <- ""; lib$reference <- ""
    lib
}

#' Built-in index table (first version, before Table S1 was available):
#' functional category, formula and proteins (Table 1 of
#' Alabed et al. 2026, CC BY 4.0) and interpretation sentences for an increase
#' ("up") / decrease ("down") in the FIRST group of a contrast (= LipidOne's
#' "experimental group"). Sentences with src "LipidOne" are LipidOne's own
#' (taken from LipidOne output, Ifat, Mercolla/Physiological example); "pipeline"
#' = written here because none was available (LipidOne's full set is in Table
#' S1 of the paper's supplement -- replace when available).
.fla_index_library_builtin <- function() {
    L <- function(index, fun, formula, proteins, up, down, src_up = "LipidOne", src_down = "LipidOne")
        data.frame(index = index, fun = fun, formula = formula, proteins = proteins,
                   up = up, down = down, src_up = src_up, src_down = src_down, stringsAsFactors = FALSE)
    P <- "pipeline"
    rbind(
        # ---- Structural ----
        L("Cardiolipin Fraction", "Structural", "CL / (Total - CL)", "TAFAZZIN, CRLS1, ACAD9",
          "Increased cardiolipins may indicate enhanced mitochondrial membrane content or biogenesis.",
          "Decreased cardiolipins may indicate mitochondrial dysfunction or membrane destabilization.", src_up = P),
        L("CE/Total Index", "Structural", "CE / (Total - CE)", "ACAT1, SOAT1, CETP",
          "Higher cholesteryl-ester fraction suggests increased cholesterol esterification / storage.",
          "Lower cholesteryl-ester fraction suggests reduced cholesterol esterification or increased CE hydrolysis.", P, P),
        L("Chol/PLmem Index", "Structural", "Cholesterol / (PC + PE + PS + PI + SM)",
          "ABCA1, HMGCR, LCAT, LDLR, NPC1, NPC2, SGMS1, SGMS2, SMPD1, SOAT1",
          "Higher cholesterol relative to membrane phospholipids is consistent with more ordered, less fluid membranes.",
          "Lower cholesterol relative to membrane phospholipids is consistent with more fluid membranes.", P, P),
        L("Chol/SM Index", "Structural", "Cholesterol / SM", "ABCA1, HMGCR, SGMS1, SGMS2, SMPD1",
          "Higher cholesterol/SM ratio may reflect altered lipid-raft composition (cholesterol excess over SM).",
          "Lower cholesterol/SM ratio may reflect altered lipid-raft composition (SM excess over cholesterol).", P, P),
        L("Double Bond Index", "Structural", "Sum(intensity x DB) / Sum(intensity)", "FADS1, FADS2, SCD, ELOVL5",
          "Higher double bond index indicates greater unsaturation and membrane fluidity.",
          "Lower double bond index indicates lower unsaturation and more rigid membranes.", src_down = P),
        L("Mono/Poly Ratio", "Structural", "MUFA / PUFA", "FADS1, FADS2, SCD, SCD5, ELOVL5",
          "Increased mono/poly ratio could reflect higher SCD activity or reduced PUFA synthesis / incorporation.",
          "Decreased mono/poly ratio could reflect altered lipid desaturation balance.", src_up = P),
        L("Odd/Even Chain", "Structural", "Odd-chain / Even-chain", "HACL1, ECHDC1, ACAT2, ACAD8, MBOAT1, DHDDS",
          "Odd-chain lipids are elevated - possibly indicating bacterial influence or metabolic disturbance.",
          "Even-chain lipids dominate - consistent with typical biosynthesis."),
        L("OxPL/PL Index", "Structural", "OxPL / (PL - OxPL)", "ALOX15, LTA4H, PLA2G4A, GPX4, PTGS1",
          "Higher oxidised phospholipids suggest increased lipid peroxidation / oxidative stress.",
          "Lower oxidised phospholipids suggest reduced lipid peroxidation or better antioxidant defence.", P, P),
        L("PC Unsat/Sat Index", "Structural", "PC unsaturated / PC saturated", "FADS1, FADS2, SCD, ELOVL5, PPARA",
          "Increased unsaturated/saturated PC ratio suggests enhanced membrane fluidity in the experimental group.",
          "Reduced unsaturated/saturated PC ratio suggests increased membrane rigidity in the experimental group."),
        L("PE/PC Index", "Structural", "PE / PC", "LPCAT3, GPAM, PLD1, GPCPD1, GPX4",
          "Increased PE/PC ratio indicates altered membrane composition (higher curvature / non-bilayer lipid share).",
          "Reduced PE/PC ratio indicates altered membrane composition.", src_up = P),
        L("Membrane Fluidity Index", "Structural", "PC / (PE + SM)", "PCYT1A, CEPT1, PCYT2, SGMS1, SMPD1, PEMT",
          "A higher Membrane Fluidity Index is consistent with greater membrane fluidity and is cholesterol-independent (evaluate CHOL/PL separately).",
          "A lower Membrane Fluidity Index is consistent with lower membrane fluidity (cholesterol-independent; evaluate Chol/PL separately).", src_down = P),
        L("PL/SM Index", "Structural", "PL / SM", "SMPD1, SGMS1, SGMS2",
          "Higher PL/SM ratio suggests a less sphingomyelin-rich, more fluid membrane.",
          "Lower PL/SM ratio suggests sphingomyelin enrichment (more ordered, raft-rich membranes).", P, P),
        L("Saturation Index", "Structural", "Saturated / Unsaturated", "SCD, FADS1, FADS2, ELOVL5, SCD5",
          "Increased saturation index indicates more rigid membranes in experimental group.",
          "Lower saturation index indicates enhanced membrane fluidity in experimental group."),
        L("SM/PC Index", "Structural", "SM / PC", "SMPD1, SCD, FASN, SGMS1, CDIPT",
          "Higher SM/PC ratio suggests more ordered membranes or increased sphingomyelin synthesis.",
          "Lower SM/PC ratio suggests more fluid membranes or increased sphingomyelinase activity.", P, P),
        L("Structural/Energetic", "Structural", "(PC + PE + SM) / (TG + DG)", "CPT1A, SCD, ACADM, PDK1, FASN",
          "Increased structural lipid fraction suggests a membrane-oriented (less storage) profile.",
          "Increased energetic lipid fraction suggests a storage-oriented profile.", src_up = P),
        # ---- Signaling ----
        L("(LPC+LPE)/PL Index", "Signaling", "(LPC + LPE) / PL", "PLA2G4A, LPCAT3, PLD1",
          "Increased lysophospholipids suggest elevated membrane remodeling or inflammation.",
          "Decreased lysophospholipids suggest lower phospholipase A2 activity or faster reacylation.", src_down = P),
        L("AA/DHA Index", "Signaling", "AA (20:4) / DHA (22:6)", "PLA2G4A, ALOX5, PTGS2, PTGDS, CYP1B1",
          "Increased AA/DHA ratio in experimental group suggests a shift toward pro-inflammatory eicosanoid precursors.",
          "Reduced AA/DHA ratio in experimental group indicates a possible anti-inflammatory adaptation.", src_up = P),
        L("BMP Fraction", "Signaling", "BMP / (Total - BMP)", "NPC1, SMPD1, SCARB2",
          "Higher BMP suggests expansion of late endosomes / lysosomes (e.g. lysosomal lipid storage).",
          "Lower BMP suggests reduced late-endosomal / lysosomal membrane content.", P, P),
        L("Cer/SM Index", "Signaling", "Ceramide / Sphingomyelin", "CERS1, CERS2, SGMS1, SGMS2, SPTLC1",
          "Higher Cer/SM ratio suggests sphingomyelinase activation or ceramide accumulation (apoptotic / stress signaling).",
          "Lower Cer/SM ratio suggests reduced ceramide generation or increased SM synthesis.", P, P),
        L("Ceramide Fraction", "Signaling", "Ceramide / (Total - Ceramide)", "CERS1, CERS2, SGMS1, SGMS2",
          "Increased ceramide levels may indicate higher apoptotic / stress signaling through ceramide-sensitive pathways.",
          "Reduced ceramide levels may indicate lower apoptotic signaling through ceramide-sensitive pathways.", src_up = P),
        L("DG/PL Index", "Signaling", "DG / PL", "PLCB1, PLCD1, PLCG1, PRKCA, PRKCB",
          "Increased diacylglycerol relative to phospholipids; consistent with higher PLC activity or slower DG clearance.",
          "Reduced diacylglycerol relative to phospholipids; consistent with lower PLC activity or faster DG clearance.", src_up = P),
        L("Ether Lipid Fraction", "Signaling", "Ether lipids / (Total - Ether)", "ELOVL1, PPARA, PLA2G4A, GPD1L, LPCAT3",
          "Higher ether-lipid fraction suggests increased peroxisomal ether-lipid synthesis (antioxidant / signaling reservoir).",
          "Lower ether-lipid fraction suggests reduced peroxisomal ether-lipid synthesis or increased ether-lipid turnover.", P, P),
        L("Ferroptosis Susceptibility Index", "Signaling", "PL with 20:4 / 22:4 / 22:6 / (Total - same PL)",
          "GPX4, ACSL4, FTH1, TFRC, SLC7A11, ALOX12, NCOA4, AIFM2",
          "Higher PUFA-phospholipid fraction suggests increased susceptibility to lipid peroxidation / ferroptosis.",
          "Lower PUFA-phospholipid fraction suggests reduced susceptibility to lipid peroxidation / ferroptosis.", P, P),
        L("GM3/GM2 Ratio", "Signaling", "GM3 / GM2", "ST3GAL5, HEXA, HEXB",
          "Higher GM3/GM2 ratio may reflect reduced conversion of GM3 to complex gangliosides or increased GM2 catabolism.",
          "Lower GM3/GM2 ratio may reflect GM2 accumulation (e.g. reduced hexosaminidase activity).", P, P),
        L("LPC/PC Index", "Signaling", "LPC / PC", "PLA2G4A, PLD1, LCAT, GPAM, GPCPD1",
          "Increased LPC/PC ratio suggests higher membrane turnover or PLA2 activity.",
          "Decreased LPC/PC ratio suggests lower PLA2 activity or faster LPC reacylation (LPCAT).", src_down = P),
        L("LPE/PE Index", "Signaling", "LPE / PE", "LPCAT3, GPCPD1, PLD2, GPD1, AGPAT1",
          "Elevated LPE/PE ratio suggests mitochondrial membrane turnover - potentially linked to remodeling and mitochondrial signaling.",
          "Reduced LPE/PE ratio suggests lower PE hydrolysis or faster LPE reacylation.", src_down = P),
        L("Lyso-O/PL-O (matched)", "Signaling", "(LPC-O + LPE-O) / (PC-O + PE-O), chain-matched",
          "AGPS, GNPAT, LPCAT2, LPCAT3, PLA2G6, PLA2G7",
          "Higher lyso-ether / ether-phospholipid ratio is consistent with increased PLA2 activity on ether lipids (PAF pathway).",
          "Lower lyso-ether / ether-phospholipid ratio is consistent with lower PLA2 activity or faster reacylation of ether lipids.", P, P),
        L("Lyso-P/PL-P (matched)", "Signaling", "(LPC-P + LPE-P) / (PC-P + PE-P), chain-matched",
          "AGPS, FAR1, GNPAT, PLA2G6, PEDS1",
          "Higher lyso-plasmalogen / plasmalogen ratio is consistent with plasmalogen-selective PLA2 activity.",
          "Lower lyso-plasmalogen / plasmalogen ratio is consistent with lower plasmalogen hydrolysis.", P, P),
        L("Lyso/PL (matched)", "Signaling", "(LPC + LPE) / (PC + PE), chain-matched", "PLA2G4A, LPL, ABCA1, ALOX5",
          "Higher lysophospholipids relative to chain-matched PC+PE; consistent with increased PLA2 activity or slower reacylation.",
          "Lower lysophospholipids relative to chain-matched PC+PE; consistent with lower PLA2 activity or faster reacylation.", src_down = P),
        L("PA/PL Index", "Signaling", "PA / PL", "DGKZ, LPIN1, MTOR, PLD1, PLD2",
          "Elevated phosphatidic acid relative to phospholipids; consistent with increased PLD activity (PA signaling).",
          "Reduced phosphatidic acid relative to phospholipids; consistent with lower PLD / DGK activity or faster PA conversion.", src_down = P),
        L("PI/PL Index", "Signaling", "(PI + PI-O) / (PC + PE + PG + PS)", "PIK3CA, PIK3CB, PLCG1, PLCG2, INPP5D, PTEN",
          "Increased PI/PL ratio may indicate an enlarged phosphoinositide precursor pool for PI3K / PLC signaling.",
          "Reduced PI/PL ratio may indicate impaired phosphoinositide-mediated signaling potentially affecting mTOR or survival signaling.", src_up = P),
        L("omega6/omega3 Index", "Signaling", "(18:2 + 20:4) / (18:3 + 22:6)", "FADS1, FADS2, ELOVL5, ELOVL2, ACAT2, ALOX5",
          "Higher omega6/omega3 ratio in experimental group suggests a shift toward a pro-inflammatory state.",
          "Lower omega6/omega3 ratio in experimental group suggests enhanced anti-inflammatory potential."),
        # ---- Energy ----
        L("Acylcarnitine Fraction", "Energy", "CAR / (Total - CAR)", "CPT1A, CPT2, SLC25A20",
          "Higher acylcarnitines may reflect increased mitochondrial fatty acid transport or incomplete beta-oxidation.",
          "Lower acylcarnitines may reflect reduced mitochondrial fatty acid transport.", src_up = P),
        L("DG/TG Index", "Energy", "DG / TG", "ACSL1, DGAT1, DGAT2, LPL, AGPAT2, LCAT",
          "Higher DG/TG ratio suggests active lipid mobilization.",
          "Lower DG/TG ratio suggests TG synthesis / storage prevails over lipolysis.", src_down = P),
        L("Energy Load Index", "Energy", "(TG + DG + CE) / (Total - TG - DG - CE)", "DGAT1, DGAT2, ACSL4, CPT1A",
          "experimental group show increased energy lipid load (TG+DG+CE) - suggesting lipid accumulation.",
          "Lower energy lipid load may reflect increased lipid turnover or mobilization."),
        L("Long/Medium Chain", "Energy", "Long chains (>= C20) / Medium chains (<= C14)", "CPT1A, ACADM, ACADL, ACAT2, PDK4",
          "experimental group show enrichment in long-chain fatty acids - favoring beta-oxidation.",
          "experimental group show relative enrichment in medium-chain fatty acids.", src_down = P),
        L("Neutral/Polar", "Energy", "(TG + CE) / polar lipids", "ABCA1, NPC1, FABP4, NPC2, AP2M1",
          "Neutral lipids are increased - suggesting enhanced lipid storage.",
          "Higher polar lipids indicate membrane-associated lipid enrichment."),
        L("Short/Long Chain", "Energy", "Short chains (<= C14) / Long chains (>= C20)", "ACSL1, ACADM, ECHDC1, MBOAT1, LPL",
          "Short / medium-chain fatty acids increase relative to long chains.",
          "Long-chain fatty acids prevail - potentially favoring beta-oxidation.", src_up = P),
        L("Storage Index", "Energy", "TG / (Total - TG)", "DGAT1, ACAT1, FASN, ACSL1, LPL",
          "experimental group exhibit greater lipid accumulation.",
          "Reduced storage index suggests increased lipid turnover."),
        L("TG/CE Index", "Energy", "TG / CE", "ACSL1, ACSL4, DGAT1, DGAT2, LPL",
          "Higher TG/CE ratio suggests storage shifted toward triacylglycerols.",
          "Lower TG/CE ratio suggests storage shifted toward cholesteryl esters.", P, P),
        L("TG/FA Index", "Energy", "TG / FA", "ACSL1, DGAT1, DGAT2, LIPE, PNPLA2",
          "Higher triacylglycerols relative to free fatty acids; consistent with increased TG synthesis or reduced lipolysis.",
          "Lower triacylglycerols relative to free fatty acids; consistent with enhanced lipolysis or reduced TG synthesis.", src_up = P),
        L("TG/PL Index", "Energy", "TG / PL", "DGAT1, DGAT2, LPL",
          "Higher TG/PL ratio may reflect increased lipid storage relative to membrane lipids.",
          "Lower TG/PL ratio may reflect increased structural lipid synthesis or reduced lipid storage.", src_up = P)
    )
}

.fla_fun_colors <- c(Structural = "#66C2A5", Signaling = "#FC8D62", Energy = "#8DA0CB")


# ==== Input matrix ===========================================================

#' Per-sample FLA index table for the pipeline's data
#'
#' scale "linear" (default): sample-normalised linear intensities
#'   (pre$expr_norm_lin, as all other lipid class analyses) -- the indices are
#'   ratios of lipid amounts as defined in the paper.
#' scale "lipidone": log10(raw + 1) and sterols (ST) dropped -- reproduces the
#'   LipidOne web results exactly (verified 2026-10-01 on the Mercolla vs
#'   Physiological example: all 28 indices, log2FC within 1e-7, same p).
#' @return list(ix = samples x indices data.frame (all-NA indices dropped),
#'   condition, groups, contrasts, scale, n_lipids)
fla_index_table <- function(pre, config) {
    fcfg <- config$modes$lipidomics$fla %||% list()
    scale <- tolower(fcfg$scale %||% "linear")
    ctx <- lipid_class_context(pre, config)
    nm <- as.character(pre$row_data$Name %||% pre$row_data$feature_id)
    names(nm) <- as.character(pre$row_data$feature_id)
    if (scale == "lipidone") {
        m <- pre$expr_raw %||% pre$expr_filt
        m <- m[, colnames(ctx$mat), drop = FALSE]
        m <- m[rownames(m) %in% names(nm), , drop = FALSE]
        cls <- as.character(pre$row_data$lipid_class)[match(rownames(m), pre$row_data$feature_id)]
        m <- m[!cls %in% "ST", , drop = FALSE]
        m <- log10(pmax(m, 0) + 1)
        rownames(m) <- fla_lipidone_names(nm[rownames(m)])
    } else {
        m <- ctx$mat
        n2 <- nm[rownames(m)]
        # LIPID MAPS sterol names -> the names FLA expects (Chol indices)
        n2[grepl("^ST 27:1;O$", n2)] <- "Cholesterol"
        n2 <- sub("^SE 27:1/", "CE ", n2)          # cholesteryl esters
        rownames(m) <- fla_lipidone_names(n2)
    }
    m[is.na(m)] <- 0
    ix <- fla_compute_indices(m)
    ix <- ix[, colSums(!is.na(ix)) >= 2, drop = FALSE]
    list(ix = ix, condition = ctx$condition, groups = ctx$groups, contrasts = ctx$contrasts,
         scale = scale, n_lipids = nrow(m))
}


# ==== Statistics =============================================================

#' Per-index statistics for one contrast "num - den" (LipidOne Functional Summary)
#'
#' log2FC = log2(mean_num / mean_den); SE by first-order error propagation
#' (delta method); Welch t-test p (raw, as LipidOne) + BH FDR (added here);
#' AUC (polarity-corrected), Cohen's d (pooled SD) for the biomarker ranking.
fla_contrast_stats <- function(ix, condition, num, den) {
    lib <- fla_index_library()
    a <- condition == num; b <- condition == den
    rows <- lapply(colnames(ix), function(k) {
        x <- ix[a, k]; y <- ix[b, k]; x <- x[is.finite(x)]; y <- y[is.finite(y)]
        if (length(x) < 2 || length(y) < 2 || mean(x) <= 0 || mean(y) <= 0) return(NULL)
        l2 <- log2(mean(x) / mean(y))
        se <- sqrt(stats::var(x) / (length(x) * mean(x)^2) + stats::var(y) / (length(y) * mean(y)^2)) / log(2)
        p <- tryCatch(stats::t.test(x, y)$p.value, error = function(e) NA_real_)
        auc <- mean(outer(x, y, ">") + 0.5 * outer(x, y, "=="))
        sp <- sqrt(((length(x) - 1) * stats::var(x) + (length(y) - 1) * stats::var(y)) / (length(x) + length(y) - 2))
        data.frame(index = k, log2FC = l2, SE_log2FC = se, p_value = p,
                   AUC = max(auc, 1 - auc), higher_in = if (auc >= 0.5) num else den,
                   cohens_d = if (sp > 0) (mean(x) - mean(y)) / sp else NA_real_,
                   mean_num = mean(x), mean_den = mean(y), stringsAsFactors = FALSE)
    })
    st <- do.call(rbind, rows)
    if (is.null(st)) return(NULL)
    st$fdr <- stats::p.adjust(st$p_value, "BH")
    li <- lib[match(st$index, lib$index), ]
    st$fun <- li$fun; st$formula <- li$formula; st$proteins <- li$proteins
    st$description <- li$description
    st$direction <- ifelse(st$log2FC > 0, paste(num, ">>", den), paste(num, "<<", den))
    st$interpretation <- ifelse(st$log2FC > 0, li$up, li$down)
    st$phrase_source <- ifelse(st$log2FC > 0, li$src_up, li$src_down)
    st$signif <- ifelse(is.na(st$p_value), "", ifelse(st$p_value < 0.001, "***",
                 ifelse(st$p_value < 0.01, "**", ifelse(st$p_value < 0.05, "*", ""))))
    lev <- lib$index[order(match(lib$fun, names(.fla_fun_colors)), lib$index)]
    st[order(match(st$index, lev)), , drop = FALSE]
}

#' Functional Dominance: per function sum |log2FC| of p < 0.05 indices /
#' number of indices present (LipidOne "Score_norm"), mean log2FC (Dir_mean)
fla_category_summary <- function(st, p_cut = 0.05) {
    do.call(rbind, lapply(names(.fla_fun_colors), function(f) {
        s <- st[st$fun == f, , drop = FALSE]
        sig <- !is.na(s$p_value) & s$p_value < p_cut
        data.frame(Function = f, N_present = nrow(s), N_sig = sum(sig),
                   SumAbs_sig = sum(abs(s$log2FC[sig])),
                   Score_norm = if (nrow(s)) sum(abs(s$log2FC[sig])) / nrow(s) else 0,
                   MeanAbs_all = if (nrow(s)) mean(abs(s$log2FC)) else NA_real_,
                   Dir_mean = if (nrow(s)) mean(s$log2FC) else NA_real_, stringsAsFactors = FALSE)
    }))
}

#' All groups: one-way ANOVA p per index + log2FC of every group vs a reference
#' group (LipidOne bubble heatmap)
fla_group_overview <- function(ix, condition, ref = NULL) {
    grp <- unique(condition); ref <- ref %||% grp[1]
    do.call(rbind, lapply(colnames(ix), function(k) {
        v <- ix[, k]; ok <- is.finite(v)
        if (length(unique(condition[ok])) < 2) return(NULL)
        p <- tryCatch(stats::anova(stats::lm(v[ok] ~ factor(condition[ok])))[["Pr(>F)"]][1], error = function(e) NA_real_)
        mref <- mean(v[ok & condition == ref])
        data.frame(index = k, group = grp,
                   log2FC = vapply(grp, function(g) log2(mean(v[ok & condition == g]) / mref), numeric(1)),
                   anova_p = p, reference = ref, stringsAsFactors = FALSE)
    }))
}

#' Pairwise index correlations for the circos (as LipidOne: Pearson across all
#' samples, pairs WITHIN the same function only, |r| >= r_cut, strongest
#' top_n pairs; LipidOne lists each pair twice, here once)
fla_correlation_links <- function(ix, r_cut = 0.85, top_n = 10, within_function = TRUE) {
    z <- ix[, apply(ix, 2, function(v) sum(is.finite(v)) >= 3 && stats::sd(v, na.rm = TRUE) > 0), drop = FALSE]
    if (ncol(z) < 2) return(NULL)
    cm <- suppressWarnings(stats::cor(z, use = "pairwise.complete.obs"))
    ut <- which(upper.tri(cm), arr.ind = TRUE)
    lk <- data.frame(from = colnames(cm)[ut[, 1]], to = colnames(cm)[ut[, 2]], corr = cm[ut], stringsAsFactors = FALSE)
    lib <- fla_index_library()
    lk$fun_from <- lib$fun[match(lk$from, lib$index)]; lk$fun_to <- lib$fun[match(lk$to, lib$index)]
    if (within_function) lk <- lk[lk$fun_from == lk$fun_to, , drop = FALSE]
    lk <- lk[is.finite(lk$corr) & abs(lk$corr) >= r_cut, , drop = FALSE]
    if (!nrow(lk)) return(lk)
    lk <- utils::head(lk[order(-abs(lk$corr)), , drop = FALSE], top_n)
    rownames(lk) <- NULL
    lk
}


# ==== Plots ==================================================================

#' Functional Summary bar plot: log2FC +/- SE per index, coloured by function
plot_fla_summary <- function(st, num, den) {
    st$index <- factor(st$index, levels = st$index)
    st$fun <- factor(st$fun, levels = names(.fla_fun_colors))
    yl <- max(1, max(abs(st$log2FC) + st$SE_log2FC, na.rm = TRUE) * 1.15)
    st$lab_y <- ifelse(st$log2FC >= 0, st$log2FC + st$SE_log2FC, st$log2FC - st$SE_log2FC) +
                ifelse(st$log2FC >= 0, 0.04, -0.04) * yl
    ggplot2::ggplot(st, ggplot2::aes(x = index, y = log2FC, fill = fun)) +
        ggplot2::geom_col(width = 0.7) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = log2FC - SE_log2FC, ymax = log2FC + SE_log2FC),
                               width = 0.3, colour = "grey40") +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "red") +
        ggplot2::geom_text(ggplot2::aes(y = lab_y, label = signif, vjust = ifelse(log2FC >= 0, 0, 1)), size = 5) +
        ggplot2::scale_fill_manual(values = .fla_fun_colors, drop = FALSE) +
        ggplot2::coord_cartesian(ylim = c(-yl, yl)) +
        ggplot2::labs(x = NULL, y = sprintf("log2FC (%s / %s)", num, den), fill = NULL,
                      title = sprintf("Functional Lipid Index Summary - %s vs %s", num, den)) +
        ggplot2::theme_bw() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, face = "bold"),
                       legend.position = "top", plot.title = ggplot2::element_text(face = "bold", hjust = 0.5))
}

#' Functional Radar: log2FC of every index around a circle (dashed = 0)
plot_fla_radar <- function(st, num, den) {
    st$index <- factor(st$index, levels = st$index)
    st$fun <- factor(st$fun, levels = names(.fla_fun_colors))
    lim <- max(1, max(abs(st$log2FC), na.rm = TRUE) * 1.2)
    ggplot2::ggplot(st, ggplot2::aes(x = index, y = log2FC, group = 1)) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "red") +
        ggplot2::geom_polygon(fill = NA, colour = "black", linewidth = 0.9) +
        ggplot2::geom_point(ggplot2::aes(colour = fun), size = 4) +
        ggplot2::scale_colour_manual(values = .fla_fun_colors, drop = FALSE) +
        ggplot2::scale_y_continuous(limits = c(-lim, lim)) +
        ggplot2::coord_polar() +
        ggplot2::labs(x = NULL, y = "log2FC", colour = "Function type:",
                      title = sprintf("Functional Radar - lipid functions in %s relative to %s", num, den)) +
        ggplot2::theme_minimal() +
        ggplot2::theme(legend.position = "top", axis.text.x = ggplot2::element_text(size = 8),
                       plot.title = ggplot2::element_text(face = "bold", hjust = 0.5))
}

#' Functional Dominance: three bars (normalised sum of significant |log2FC|)
plot_fla_dominance <- function(cs, num, den) {
    cs$Function <- factor(cs$Function, levels = names(.fla_fun_colors))
    cs$label <- sprintf("%.3f\n(n = %d, sig = %d)", cs$Score_norm, cs$N_present, cs$N_sig)
    ggplot2::ggplot(cs, ggplot2::aes(x = Function, y = Score_norm, fill = Function)) +
        ggplot2::geom_col(width = 0.65) +
        ggplot2::geom_text(ggplot2::aes(label = label), vjust = -0.3, size = 3.8) +
        ggplot2::scale_fill_manual(values = .fla_fun_colors, guide = "none") +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.25))) +
        ggplot2::labs(x = NULL, y = "Sum |log2FC| (p < 0.05) / indices present",
                      title = sprintf("Overall lipid function shift (normalised): %s vs %s", num, den)) +
        ggplot2::theme_bw() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(face = "bold", size = 13),
                       plot.title = ggplot2::element_text(face = "bold", hjust = 0.5))
}

#' Functional volcano: one panel per function, thresholds |log2FC| and p
plot_fla_volcano <- function(st, num, den, lfc_cut = 1, p_cut = 0.05) {
    st$fun <- factor(st$fun, levels = names(.fla_fun_colors))
    st$nlp <- -log10(st$p_value)
    st$sig <- !is.na(st$p_value) & st$p_value < p_cut & abs(st$log2FC) >= lfc_cut
    xl <- max(lfc_cut * 1.3, max(abs(st$log2FC), na.rm = TRUE) * 1.1)
    ggplot2::ggplot(st, ggplot2::aes(x = log2FC, y = nlp)) +
        ggplot2::annotate("rect", xmin = -Inf, xmax = -lfc_cut, ymin = -log10(p_cut), ymax = Inf, fill = "#e8f1fa", alpha = 0.7) +
        ggplot2::annotate("rect", xmin = lfc_cut, xmax = Inf, ymin = -log10(p_cut), ymax = Inf, fill = "#fbecee", alpha = 0.7) +
        ggplot2::geom_vline(xintercept = c(-lfc_cut, 0, lfc_cut), linetype = "dashed", colour = "grey50") +
        ggplot2::geom_hline(yintercept = -log10(p_cut), linetype = "dashed", colour = "grey50") +
        ggplot2::geom_point(ggplot2::aes(fill = fun), shape = 21, size = 3.5, colour = "grey40") +
        ggrepel::geom_text_repel(data = st[st$sig, , drop = FALSE], ggplot2::aes(label = index), size = 3,
                                 max.overlaps = 30) +
        ggplot2::facet_wrap(~ fun, nrow = 1, drop = FALSE) +
        ggplot2::scale_fill_manual(values = .fla_fun_colors, drop = FALSE) +
        ggplot2::coord_cartesian(xlim = c(-xl, xl)) +
        ggplot2::labs(x = sprintf("log2 Fold Change (%s / %s)", num, den), y = "-log10 p-value", fill = "Lipid Function",
                      title = "Functional Volcano Plot") +
        ggplot2::theme_bw() +
        ggplot2::theme(strip.text = ggplot2::element_text(face = "bold"),
                       plot.title = ggplot2::element_text(face = "bold"))
}

#' Bubble heatmap of the top indices across all groups (colour = log2FC vs
#' reference group, size = -log10 ANOVA p), with the interpretation sentence
plot_fla_bubble <- function(ov, top_n = 10, size_lab = "-log10(ANOVA p)") {
    lib <- fla_index_library()
    pk <- unique(ov[, c("index", "anova_p")])
    pk <- utils::head(pk[order(pk$anova_p), , drop = FALSE], top_n)
    d <- ov[ov$index %in% pk$index, , drop = FALSE]
    ref <- d$reference[1]
    # sentence: direction of the largest deviation from the reference
    lab <- vapply(pk$index, function(k) {
        s <- d[d$index == k & d$group != ref, , drop = FALSE]
        l2 <- s$log2FC[which.max(abs(s$log2FC))]
        li <- lib[lib$index == k, ]
        paste0(k, " (", li$fun, ")\n", paste(strwrap(if (isTRUE(l2 > 0)) li$up else li$down, 60), collapse = "\n"))
    }, character(1))
    d$label <- factor(lab[match(d$index, pk$index)], levels = rev(lab))
    d$nlp <- -log10(d$anova_p)
    # the reference column would always be white (log2FC = 0): show only the
    # other groups, each labelled "group / reference" (Ifat, 2026-10-01)
    grp_order <- unique(ov$group)
    d <- d[d$group != ref, , drop = FALSE]
    d$column <- factor(paste(d$group, "/", ref), levels = paste(setdiff(grp_order, ref), "/", ref))
    lim <- max(abs(d$log2FC), na.rm = TRUE); if (!is.finite(lim) || lim == 0) lim <- 1
    ggplot2::ggplot(d, ggplot2::aes(x = column, y = label)) +
        ggplot2::geom_point(ggplot2::aes(size = nlp, fill = log2FC), shape = 21, colour = "grey30") +
        ggplot2::scale_fill_gradient2(low = "blue", mid = "white", high = "#e34a33", limits = c(-lim, lim)) +
        ggplot2::scale_size_continuous(range = c(4, 16), name = size_lab) +
        ggplot2::labs(x = NULL, y = NULL, fill = sprintf("log2FC vs %s", ref),
                      title = "Functional Indices - Bubble Heatmap",
                      subtitle = sprintf("Reference group: %s", ref)) +
        ggplot2::theme_bw() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, face = "bold"),
                       axis.text.y = ggplot2::element_text(size = 8),
                       plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
                       plot.subtitle = ggplot2::element_text(hjust = 0.5))
}

#' Correlation circos (circlize chord diagram) -> PNG file
plot_fla_circos_png <- function(lk, file, subtitle = "") {
    if (is.null(lk) || !nrow(lk) || !requireNamespace("circlize", quietly = TRUE)) return(NULL)
    lib <- fla_index_library()
    sec <- unique(c(lk$from, lk$to))
    sec <- sec[order(match(lib$fun[match(sec, lib$index)], names(.fla_fun_colors)), sec)]
    gcol <- stats::setNames(.fla_fun_colors[lib$fun[match(sec, lib$index)]], sec)
    df <- data.frame(from = lk$from, to = lk$to, value = abs(lk$corr))
    lcol <- ifelse(lk$corr > 0, grDevices::adjustcolor(gcol[lk$from], 0.5), grDevices::adjustcolor("grey40", 0.5))
    png_svg(file, width = 2400, height = 2400, res = 300)
    on.exit(dev_off_svg(), add = TRUE)
    circlize::circos.clear()
    circlize::circos.par(start.degree = 90, gap.degree = 3)
    circlize::chordDiagram(df, order = sec, grid.col = gcol, col = lcol, transparency = 0.3,
                           annotationTrack = "grid", preAllocateTracks = list(track.height = 0.12))
    circlize::circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
        circlize::circos.text(circlize::CELL_META$xcenter, circlize::CELL_META$ylim[1],
                              circlize::CELL_META$sector.index, facing = "clockwise", niceFacing = TRUE,
                              adj = c(0, 0.5), cex = 0.6, font = 2)
    }, bg.border = NA)
    graphics::title(main = "Functional Correlation Circoplot", sub = subtitle)
    graphics::legend("bottom", legend = c(names(.fla_fun_colors), "negative r"), horiz = TRUE, bty = "n", cex = 0.7,
                     fill = c(.fla_fun_colors, "grey40"))
    circlize::circos.clear()
    file
}

#' PCA of the z-scored index matrix: scores + loadings
plot_fla_pca <- function(ix, condition, colors = NULL) {
    z <- ix[, apply(ix, 2, function(v) all(is.finite(v)) && stats::sd(v) > 0), drop = FALSE]
    if (ncol(z) < 2 || nrow(z) < 3) return(NULL)
    pc <- stats::prcomp(z, center = TRUE, scale. = TRUE)
    ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
    sc <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], group = condition, sample = rownames(z))
    lib <- fla_index_library()
    ld <- data.frame(PC1 = pc$rotation[, 1], PC2 = pc$rotation[, 2], index = rownames(pc$rotation))
    ld$fun <- factor(lib$fun[match(ld$index, lib$index)], levels = names(.fla_fun_colors))
    p1 <- ggplot2::ggplot(sc, ggplot2::aes(PC1, PC2, colour = group)) +
        ggplot2::stat_ellipse(ggplot2::aes(fill = group), geom = "polygon", alpha = 0.12, colour = NA, level = 0.95) +
        ggplot2::geom_point(size = 3) +
        ggplot2::labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]),
                      title = "Functional PCA - scores") +
        ggplot2::theme_bw()
    if (!is.null(colors)) p1 <- p1 + ggplot2::scale_colour_manual(values = colors) + ggplot2::scale_fill_manual(values = colors)
    p2 <- ggplot2::ggplot(ld, ggplot2::aes(PC1, PC2, colour = fun)) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
        ggplot2::geom_point(size = 2.5) +
        ggrepel::geom_text_repel(ggplot2::aes(label = index), size = 2.6, max.overlaps = 40, show.legend = FALSE) +
        ggplot2::scale_colour_manual(values = .fla_fun_colors, drop = FALSE) +
        ggplot2::labs(colour = "Function", title = "Functional PCA - loadings") +
        ggplot2::theme_bw()
    list(scores = p1, loadings = p2, variance = ve)
}

#' PLS-DA on the z-scored indices (mixOmics): scores + top-20 VIP
plot_fla_plsda <- function(ix, condition) {
    if (!requireNamespace("mixOmics", quietly = TRUE) || length(unique(condition)) < 2) return(NULL)
    z <- ix[, apply(ix, 2, function(v) all(is.finite(v)) && stats::sd(v) > 0), drop = FALSE]
    if (ncol(z) < 2) return(NULL)
    fit <- tryCatch(mixOmics::plsda(scale(z), factor(condition), ncomp = 2), error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    sc <- data.frame(C1 = fit$variates$X[, 1], C2 = fit$variates$X[, 2], group = condition)
    ev <- round(100 * fit$prop_expl_var$X[1:2], 1)
    vip <- mixOmics::vip(fit)
    lib <- fla_index_library()
    vd <- data.frame(index = rownames(vip), VIP = vip[, ncol(vip)])
    vd$fun <- factor(lib$fun[match(vd$index, lib$index)], levels = names(.fla_fun_colors))
    vd <- utils::head(vd[order(-vd$VIP), , drop = FALSE], 20)
    vd$index <- factor(vd$index, levels = rev(vd$index))
    p1 <- ggplot2::ggplot(sc, ggplot2::aes(C1, C2, colour = group)) +
        ggplot2::stat_ellipse(ggplot2::aes(fill = group), geom = "polygon", alpha = 0.12, colour = NA, level = 0.95) +
        ggplot2::geom_point(size = 3) +
        ggplot2::labs(x = sprintf("Comp 1 (%.1f%%)", ev[1]), y = sprintf("Comp 2 (%.1f%%)", ev[2]),
                      title = "Functional PLS-DA - scores") +
        ggplot2::theme_bw()
    p2 <- ggplot2::ggplot(vd, ggplot2::aes(x = VIP, y = index, fill = fun)) +
        ggplot2::geom_col() + ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
        ggplot2::scale_fill_manual(values = .fla_fun_colors, drop = FALSE) +
        ggplot2::labs(y = NULL, fill = "Function", title = "Top VIP scores (component 2)") +
        ggplot2::theme_bw()
    list(scores = p1, vip = p2, vip_table = vd)
}

#' Clustered heatmap of z-scored indices -> PNG file (pheatmap)
plot_fla_heatmap_png <- function(ix, condition, file, colors = NULL) {
    if (!requireNamespace("pheatmap", quietly = TRUE)) return(NULL)
    z <- ix[, apply(ix, 2, function(v) all(is.finite(v)) && stats::sd(v) > 0), drop = FALSE]
    if (ncol(z) < 2 || nrow(z) < 3) return(NULL)
    zm <- t(scale(z))
    lib <- fla_index_library()
    ann_c <- data.frame(Group = condition, row.names = colnames(zm))
    ann_r <- data.frame(Function = lib$fun[match(rownames(zm), lib$index)], row.names = rownames(zm))
    ac <- list(Function = .fla_fun_colors[intersect(names(.fla_fun_colors), ann_r$Function)])
    if (!is.null(colors)) ac$Group <- colors[intersect(names(colors), unique(condition))]
    ph <- pheatmap::pheatmap(zm, annotation_col = ann_c, annotation_row = ann_r, annotation_colors = ac,
                       color = grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(101),
                       breaks = seq(-2.5, 2.5, length.out = 102), border_color = NA, fontsize_row = 8,
                       main = "Functional heatmap (z-scored indices)", silent = TRUE)
    # PNG + same-name SVG (pheatmap(filename=) wrote PNG only; 2026-11-14)
    w <- max(7, 3 + 0.25 * ncol(zm)); h <- max(6, 2 + 0.22 * nrow(zm))
    png_svg(file, width = w, height = h, units = "in", res = 150)
    grid::grid.newpage(); grid::grid.draw(ph$gtable)
    dev_off_svg()
    file
}

#' Proteins of the significant indices in the configured organism
#'
#' Human symbols (Table 1) -> KEGG KO -> genes of `org` (cached:
#' lipid_enzymes/<org>_fla_proteins.tsv). Human: unchanged.
fla_proteins_for_org <- function(symbols, org, cache_dir = "lipid_enzymes") {
    symbols <- unique(trimws(symbols)); symbols <- symbols[nzchar(symbols)]
    if (org == "hsa" || !length(symbols)) return(data.frame(human = symbols, symbol = symbols, stringsAsFactors = FALSE))
    # LipidOne's own orthologs (Table S2, STRING orthology) for its 11 organisms
    s2_col <- c(mmu = "Mus_musculus", rno = "Rattus_norvegicus", cfa = "Canis_lupus_familiaris",
                ssc = "Sus_scrofa", xtr = "Xenopus_tropicalis", ath = "Arabidopsis_thaliana",
                sce = "Saccharomyces_cerevisiae", dme = "Drosophila_melanogaster", dre = "Danio_rerio",
                cel = "Caenorhabditis_elegans")[org]
    f2 <- .fla_resource("fla_orthologs.tsv")
    if (!is.na(s2_col) && !is.na(f2)) {
        s2 <- utils::read.delim(f2, stringsAsFactors = FALSE, fileEncoding = "UTF-8", check.names = FALSE)
        m <- unique(data.frame(human = s2$Homo_sapiens, symbol = s2[[s2_col]], stringsAsFactors = FALSE))
        m <- m[m$human %in% symbols & !is.na(m$symbol) & nzchar(m$symbol) & m$symbol != "NA", , drop = FALSE]
        if (nrow(m)) return(m)
    }
    f <- file.path(cache_dir, paste0(org, "_fla_proteins.tsv"))
    tab <- if (file.exists(f)) utils::read.delim(f, stringsAsFactors = FALSE, colClasses = "character") else NULL
    todo <- setdiff(symbols, tab$human)
    if (length(todo)) {
        ls <- .kegg_get("list/hsa")
        if (!is.null(ls)) {
            p <- strsplit(ls, "\t")
            prim <- vapply(p, function(x) trimws(sub("[,;].*$", "", x[length(x)])), character(1))
            hid <- stats::setNames(vapply(p, `[`, character(1), 1), prim)
            ids <- hid[todo]; ids <- ids[!is.na(ids)]
            new <- list()
            if (length(ids)) {
                lk <- .kegg_get(paste0("link/ko/", paste(ids, collapse = "+")))
                if (!is.null(lk) && length(lk)) {
                    lk <- do.call(rbind, strsplit(lk, "\t"))
                    h2k <- data.frame(human = names(ids)[match(lk[, 1], ids)], ko = sub("^ko:", "", lk[, 2]))
                    og <- .kegg_get(paste0("link/", org, "/", paste(unique(h2k$ko), collapse = "+")))
                    og <- if (!is.null(og) && length(og)) do.call(rbind, strsplit(og, "\t")) else matrix(character(0), 0, 2)
                    k2g <- data.frame(ko = sub("^ko:", "", og[, 1]), gene_id = og[, 2], stringsAsFactors = FALSE)
                    sy <- .kegg_get(paste0("list/", org))
                    smap <- if (!is.null(sy)) { q <- strsplit(sy, "\t")
                        stats::setNames(vapply(q, function(x) trimws(sub("[,;].*$", "", x[length(x)])), character(1)),
                                        vapply(q, `[`, character(1), 1)) } else character(0)
                    mg <- merge(h2k, k2g, by = "ko")
                    if (nrow(mg)) {
                        mg$symbol <- unname(smap[mg$gene_id]); mg$symbol[is.na(mg$symbol)] <- sub("^[a-z]+:", "", mg$gene_id[is.na(mg$symbol)])
                        new[[1]] <- mg[, c("human", "ko", "gene_id", "symbol")]
                    }
                }
            }
            none <- setdiff(todo, unlist(lapply(new, `[[`, "human")))
            if (length(none)) new[[length(new) + 1]] <- data.frame(human = none, ko = "", gene_id = "", symbol = "")
            tab <- rbind(tab, do.call(rbind, new))
            dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
            utils::write.table(tab, f, sep = "\t", row.names = FALSE, quote = FALSE)
        }
    }
    if (is.null(tab)) return(data.frame(human = character(0), symbol = character(0)))
    tab <- tab[tab$human %in% symbols & nzchar(tab$symbol), c("human", "symbol"), drop = FALSE]
    unique(tab)
}
