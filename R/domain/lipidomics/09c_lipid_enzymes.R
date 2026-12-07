# R/domain/lipidomics/09c_lipid_enzymes.R
#
# Organism-independent enzyme annotation for the lipid pathway analysis
# (2026-10-01). Reaction chemistry is universal; only the genes depend on the
# organism. Every reaction / fatty-acid step is tied to KEGG Orthology (KO)
# groups; at run time the KOs are mapped to the genes of the configured
# organism through the KEGG REST API and cached in
#   lipid_enzymes/<kegg_code>_lipid_enzymes.tsv
# (plain TSV: ko, gene_id, symbol -- may be edited by hand, e.g. to add genes of
# a non-model organism that KEGG has not assigned to a KO). Later runs work
# offline from the cache.
#
# KO numbers were taken from KEGG (2026-10-01): human genes -> KO via
# rest.kegg.jp/link/ko/hsa (genes of the BioPAN database for the BioPAN
# reactions); non-mammalian desaturases from C. elegans fat-1/2.
#
# Bacterial enzymes (2026-10-07): the BioPAN rules are human-centred, so a
# reaction whose bacterial enzyme is NOT homologous to the human one (e.g. the
# cardiolipin synthases ClsA/B vs CRLS1) had no KO in the table and the EC
# fallback found nothing either. Bacterial KOs were added next to the human
# ones (verified against KEGG: 0 genes in hsa/mmu/sce/cel, so they never change
# the labels of eukaryotic projects). Same chemistry -> main `ko`; different
# chemistry for the same net conversion -> `alt_ko` ("[alt. route]").
# NOT added on purpose: fabF (K09458) -- it has an OXSM ortholog in human/mouse/
# yeast/worm and would mislabel eukaryotic fatty-acid elongation.
#
# Plain ASCII.


# ==== Reaction -> KO table ====================================================

#' Enzyme key (as used in biopan_reaction_rules()$enzyme and the fatty-acid
#' steps) -> KO list. `alt` = alternative route KOs (different chemistry, same
#' net conversion), reported separately.
lipid_reaction_ko <- function() {
    k <- function(enzyme, ko, alt = "", human = "", ec = "", note = "")
        data.frame(enzyme = enzyme, ko = ko, alt_ko = alt, human_genes = human, ec = ec,
                   note = note, stringsAsFactors = FALSE)
    # KO / EC from KEGG (2026-10-01): human genes of the BioPAN reaction
    # database (Gaud et al. 2021, OSF 10.17605/OSF.IO/PKD6B) -> rest.kegg.jp
    # link/ko/hsa, plus the EC numbers listed on each KO. EC = organism-
    # independent fallback (KEGG links each EC to the KOs of every kingdom).
    rbind(
        # ---- glycerolipids ----
        k("AGPAT",   "K13509,K13523,K19007", human = "AGPAT1-5", ec = "2.3.1.51"),
        k("PAP",     "K15728,K01080",        human = "LPIN1-3, PLPP1-3", ec = "3.1.3.4,3.1.3.81",
          note = "BioPAN lists PLPP1-3; lipins added"),
        k("PAP/Lipin", "K15728,K01080",      human = "LPIN1-3, PLPP1-3", ec = "3.1.3.4,3.1.3.81"),
        k("DGK",     "K00901",               human = "DGKA..DGKZ", ec = "2.7.1.107"),
        k("MGAT",    "K14457,K14458",        human = "MOGAT1-3", ec = "2.3.1.22",
          note = "BioPAN lists 'MGAT' (= MOGAT; KEGG MGAT1 is an unrelated glycosyltransferase)"),
        k("DGAT",    "K11155,K11160",        human = "DGAT1, DGAT2", ec = "2.3.1.20"),
        k("ATGL",    "K16816,K11157,K16814", human = "PNPLA2 (ATGL), PNPLA4, PNPLA5", ec = "3.1.1.3",
          note = "TG lipase; BioPAN lists PNPLA4/5, ATGL added"),
        k("HSL",     "K07188,K16816,K13534", human = "LIPE (HSL), PNPLA2, PNPLA3", ec = "3.1.1.79",
          note = "DG lipase; BioPAN lists PNPLA2/3, HSL added"),
        k("MAGL",    "K01054",               human = "MGLL", ec = "3.1.1.23"),
        # ---- glycerophospholipid head groups ----
        k("CPT",     "K00994,K13644",        human = "CHPT1, CEPT1", ec = "2.7.8.2"),
        k("EPT",     "K00993,K13644",        human = "SELENOI, CEPT1", ec = "2.7.8.1"),
        k("PEMT",    "K00551", alt = "K05929", human = "PEMT", ec = "2.1.1.17,2.1.1.71",
          note = "alternative route: phosphoethanolamine N-methyltransferase (PMT/NMT; plants, nematodes)"),
        k("PSS1",    "K08729",               human = "PTDSS1", ec = "2.7.8.29"),
        k("PSS2",    "K08730",               human = "PTDSS2", ec = "2.7.8.29"),
        k("CDS/PSS", "K00981,K00998", alt = "K08729", human = "CDS1/2 (+ PTDSS1)", ec = "2.7.7.41,2.7.8.8",
          note = "CDP-DAG route (yeast CHO1 / bacterial pssA = K00998); mammals: base exchange"),
        k("PSD",     "K01613",               human = "PISD", ec = "4.1.1.65"),
        k("CDS/PIS", "K00981,K00999",        human = "CDS1/2, CDIPT", ec = "2.7.7.41,2.7.8.11"),
        k("CDS/PGS", "K00981,K00995,K14165,K01095,K01096", human = "CDS1/2, PGS1, PTPMT1", ec = "2.7.7.41,2.7.8.5",
          note = "bacteria: pgsA (K00995) + PGP phosphatases pgpA/pgpB (K01095/K01096)"),
        k("CLS",     "K08744", alt = "K06131,K06132", human = "CRLS1", ec = "2.7.8.41",
          note = "bacterial cardiolipin synthases ClsA/ClsB (K06131) and ClsC (K06132) are NOT homologous to CRLS1: PG + PG -> CL + glycerol"),
        k("TAZ",     "K13511",               human = "TAFAZZIN",
          note = "cardiolipin remodelling (PC -> CL acyl transfer)"),
        k("PLD",     "K01115",               human = "PLD1, PLD2", ec = "3.1.4.4"),
        k("PI-PLC",  "K05858,K05857,K05860,K01116,K05859", human = "PLCB1-4, PLCD1/3/4, PLCE1, PLCG1/2",
          ec = "3.1.4.11"),
        k("PC-PLC",  "K01114,K16619", alt = "K04714", human = "(no cloned mammalian PC-PLC)", ec = "3.1.4.3",
          note = "BioPAN: no gene; alt. route: sphingomyelin synthase (PC + Cer -> SM + DG)"),
        k("PLD/LPP/CPT", "K01115,K01080,K00994,K13644", alt = "K00551",
          human = "PLD1/2, PLPP1/2, CEPT1, CHPT1",
          note = "plasmalogen head-group exchange P-PE -> P-PC (BioPAN genes)"),
        # ---- Lands cycle ----
        k("PLA2",    "K01047,K16342,K16343,K01058", human = "sPLA2 (PLA2G1B/2x), cPLA2 (PLA2G4x), iPLA2 (PLA2G6)",
          ec = "3.1.1.4"),
        k("PLA1/2",  "K01047,K16342,K16343,K01058", human = "sPLA2, cPLA2, iPLA2", ec = "3.1.1.4,3.1.1.32"),
        k("LPCAT",   "K13510,K13515,K13517", human = "LPCAT1-4", ec = "2.3.1.23"),
        k("LPEAT",   "K13517,K13515,K05939", human = "MBOAT1/2, LPCAT3",
          note = "bacteria: aas (2-acyl-GPE acyltransferase, K05939)"),
        k("LPIAT",   "K13516",               human = "MBOAT7"),
        k("LPSAT",   "K13517,K13515",        human = "MBOAT1, LPCAT3"),
        k("LPGAT",   "K13514,K13513",        human = "LPGAT1, LCLAT1"),
        k("ATX",     "K01122",               human = "ENPP2 (autotaxin)", ec = "3.1.4.39"),
        k("lysoPLD", "K01122,K22387", alt = "K01115", human = "ENPP2, GDPD1/3 (BioPAN: PLD1/2)",
          ec = "3.1.4.39"),
        # ---- phosphoinositides ----
        k("PI4K",    "K00888,K13711,K19801", human = "PI4KA, PI4K2A/B, PI4KB", ec = "2.7.1.67"),
        k("PIP-Pase", "K21797,K18081,K18082,K18083,K18086,K20279,K01110",
          human = "SACM1L, MTMRs, SYNJ1/2, PTEN"),
        k("PIPK",    "K00889,K00920,K00921", human = "PIP5K1A-C, PIP4K2A-C, PIKFYVE",
          ec = "2.7.1.68,2.7.1.149,2.7.1.150"),
        k("PIP2-Pase", "K22913,K01099,K20278,K20279,K01110", human = "FIG4, OCRL/INPP5B, INPP5E, SYNJ, PTEN"),
        k("PI3K",    "K00922,K21289",        human = "PIK3CA/B/D, PIK3CG", ec = "2.7.1.153"),
        k("PTEN/SHIP", "K01110,K03084,K24222", human = "PTEN, INPP5D, INPP5J/K", ec = "3.1.3.67,3.1.3.86"),
        # ---- ether lipids ----
        k("PEDS1",   "K20656",               human = "PEDS1 (TMEM189)", ec = "1.14.19.77"),
        # ---- sphingolipids ----
        k("CerS",    "K04710,K24621,K24622,K23727", human = "CERS1-6",
          ec = "2.3.1.24,2.3.1.291,2.3.1.297,2.3.1.298,2.3.1.299"),
        k("CerS_C14_16", "K23727", human = "CERS5/6", ec = "2.3.1.24,2.3.1.291"),
        k("CerS_C18",    "K04710", human = "CERS1",   ec = "2.3.1.24,2.3.1.299"),
        k("CerS_C20_24", "K24621", human = "CERS2/4", ec = "2.3.1.24,2.3.1.297"),
        k("CerS_C26",    "K24622", human = "CERS3",   ec = "2.3.1.24,2.3.1.298"),
        k("DES",     "K04712",               human = "DEGS1/2", ec = "1.14.19.17"),
        k("SMS",     "K04714",               human = "SGMS1/2", ec = "2.7.8.27"),
        k("SMase",   "K12350,K12351,K12352", human = "SMPD1-3", ec = "3.1.4.12"),
        k("CDase",   "K12348,K12349,K01441", human = "ASAH1, ASAH2, ACER1/2", ec = "3.5.1.23"),
        k("dhCDase", "K04711",               human = "ACER3 (dihydroceramidase)"),
        k("SPHK",    "K04718",               human = "SPHK1/2", ec = "2.7.1.91"),
        k("SGPP",    "K04716,K04717",        human = "SGPP1/2"),
        k("CERK",    "K04715",               human = "CERK", ec = "2.7.1.138"),
        k("C1PP",    "K01080",               human = "PLPP1-3",
          note = "lipid phosphate phosphatases; BioPAN lists PTPA (a PP2A activator, not a lipid phosphatase)"),
        k("SM-deacylase", "K12351",          human = "SMPD2 (as in BioPAN)"),
        k("GCS",     "K00720",               human = "UGCG", ec = "2.4.1.80"),
        k("LacCerS", "K07553,K09905",        human = "B4GALT6, B4GALT5", ec = "2.4.1.274"),
        k("Gb3S",    "K01988",               human = "A4GALT", ec = "2.4.1.228"),
        # ---- fatty acyls ----
        k("CPT1",    "K08765,K19523",        human = "CPT1A, CPT1B", ec = "2.3.1.21"),
        k("ELOVL_SFA_short", "K10203", alt = "K00647", human = "ELOVL6", ec = "2.3.1.199",
          note = "C12-C16 saturated / monounsaturated; bacterial FAS II chain extension: fabB (K00647)"),
        k("ELOVL_SFA_long",  "K10247,K10248,K10250", human = "ELOVL1/3/7", ec = "2.3.1.199",
          note = "C18-C24 saturated / monounsaturated"),
        k("ELOVL_PUFA_18_20", "K10244",      human = "ELOVL5", ec = "2.3.1.199"),
        k("ELOVL_PUFA_20_22", "K10205,K10244", human = "ELOVL2/5", ec = "2.3.1.199"),
        k("ELOVL_VLC",   "K10249",           human = "ELOVL4", ec = "2.3.1.199", note = ">= C24"),
        k("SCD",         "K00507", alt = "K01716,K00647", human = "SCD (delta-9)", ec = "1.14.19.1",
          note = "bacteria make unsaturated FA anaerobically: fabA (K01716, trans-2-decenoyl-ACP isomerase) + fabB (K00647)"),
        k("D12",         "K10256,K10257",    human = "(none in mammals)", ec = "1.14.19.6",
          note = "delta-12 / omega-6 desaturase (FAD2; nematode fat-2 is annotated to K10257)"),
        k("D6",          "K10226",           human = "FADS2 (delta-6)", ec = "1.14.19.3"),
        k("D5",          "K10224",           human = "FADS1 (delta-5)", ec = "1.14.19.44"),
        k("W3",          "K10257",           human = "(none in mammals)", ec = "1.14.19.25,1.14.19.35,1.14.19.36",
          note = "omega-3 desaturase (FAD3 / fat-1)")
    )
}

#' Candidate enzyme keys for a fatty-acid conversion (substrate C:D)
fa_step_enzymes <- function(c, d, step) {
    if (step == "elongation") {
        if (d >= 2) return(if (c >= 24) "ELOVL_VLC" else if (c <= 18) "ELOVL_PUFA_18_20" else "ELOVL_PUFA_20_22")
        if (c <= 16) return("ELOVL_SFA_short")
        if (c >= 24) return("ELOVL_VLC")
        return("ELOVL_SFA_long")
    }
    # desaturation C:D -> C:D+1 (double-bond position unknown from shorthand ->
    # all plausible desaturases for that substrate are listed)
    if (d == 0) return("SCD")
    if (c == 18 && d == 1) return("D12")
    if (c == 18 && d == 2) return(c("D6", "W3"))
    if (c == 20 && d == 3) return(c("D5", "W3"))
    if (c == 20 && d == 4) return("W3")
    if (c %in% c(22, 24) && d %in% c(4, 5)) return(c("D6", "W3"))
    c("SCD", "D12", "D6", "D5", "W3")
}


# ==== Organism ===============================================================

#' Organism name / KEGG code -> KEGG organism code
#' Accepts the LipidOne list (names), common names, or a KEGG code directly.
resolve_kegg_org <- function(organism) {
    x <- tolower(trimws(organism %||% "hsa"))
    map <- c("homo sapiens" = "hsa", human = "hsa", "mus musculus" = "mmu", mouse = "mmu",
             "rattus norvegicus" = "rno", rat = "rno", "canis lupus familiaris" = "cfa", dog = "cfa",
             "sus scrofa" = "ssc", pig = "ssc", "xenopus tropicalis" = "xtr",
             "arabidopsis thaliana" = "ath", "saccharomyces cerevisiae" = "sce", yeast = "sce",
             "drosophila melanogaster" = "dme", "danio rerio" = "dre", zebrafish = "dre",
             "caenorhabditis elegans" = "cel", "c. elegans" = "cel", "c.elegans" = "cel",
             "oreochromis niloticus" = "onl", "nile tilapia" = "onl", tilapia = "onl",
             "giardia lamblia" = "gla", "giardia intestinalis" = "gla")
    if (x %in% names(map)) return(unname(map[x]))
    if (grepl("^[a-z]{3,4}$", x) && !x %in% c("auto", "none", "null", "other"))
        return(x)                                 # assume a KEGG organism code
    warning("resolve_kegg_org: organism '", organism, "' not recognised; using human (hsa)")
    "hsa"
}

.kegg_get <- function(path) {
    url <- paste0("https://rest.kegg.jp/", path)
    txt <- tryCatch(readLines(url(url), warn = FALSE), error = function(e) NULL)
    txt
}

#' EC -> KO map for all ECs of the table (cached in <cache_dir>/ec_ko.tsv)
lipid_ec_ko <- function(cache_dir = "lipid_enzymes") {
    f <- file.path(cache_dir, "ec_ko.tsv")
    ecs <- unique(unlist(strsplit(lipid_reaction_ko()$ec, ","))); ecs <- ecs[nzchar(ecs)]
    old <- if (file.exists(f)) utils::read.delim(f, stringsAsFactors = FALSE, colClasses = "character") else NULL
    # ECs already queried (an EC with no KO is stored with ko = "")
    todo <- setdiff(ecs, old$ec)
    if (!length(todo)) return(old[!is.na(old$ko) & nzchar(old$ko), , drop = FALSE])
    rows <- lapply(todo, function(e) {
        t <- .kegg_get(paste0("link/ko/ec:", e))
        if (is.null(t)) return(NULL)                      # offline: retry next run
        if (!length(t)) return(data.frame(ec = e, ko = "", stringsAsFactors = FALSE))
        data.frame(ec = e, ko = sub("^ko:", "", vapply(strsplit(t, "\t"), `[`, character(1), 2)),
                   stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, c(list(old), rows))
    if (is.null(out)) return(NULL)
    if (length(rows) && !all(vapply(rows, is.null, logical(1)))) {
        dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
        utils::write.table(out, f, sep = "\t", row.names = FALSE, quote = FALSE)
    }
    out[!is.na(out$ko) & nzchar(out$ko), , drop = FALSE]
}

#' KO -> genes of one organism (cached)
#'
#' @param org KEGG organism code.
#' @param cache_dir directory for the cache TSV (project-relative).
#' @return data.frame(ko, gene_id, symbol) or NULL (no network and no cache).
lipid_enzyme_genes <- function(org, cache_dir = "lipid_enzymes") {
    f  <- file.path(cache_dir, paste0(org, "_lipid_enzymes.tsv"))
    fq <- file.path(cache_dir, paste0(org, "_queried_kos.txt"))   # KOs already looked up
    kos <- unique(unlist(strsplit(c(lipid_reaction_ko()$ko, lipid_reaction_ko()$alt_ko), ",")))
    eck <- tryCatch(lipid_ec_ko(cache_dir), error = function(e) NULL)
    kos <- unique(c(kos[nzchar(kos)], eck$ko))
    kos <- kos[!is.na(kos) & nzchar(kos)]     # (an NA here made the cache look incomplete -> refetch every run)
    old <- if (file.exists(f)) utils::read.delim(f, stringsAsFactors = FALSE, colClasses = "character") else NULL
    queried <- if (file.exists(fq)) readLines(fq) else unique(old$ko)
    # cache complete for the current reaction table -> use it (offline)
    if (!is.null(old) && all(kos %in% queried)) return(old)
    lk <- .kegg_get(paste0("link/", org, "/ko"))
    if (is.null(lk) || length(lk) == 0) {
        if (!is.null(old)) {
            message("lipid enzymes: KEGG not reachable -- using the existing (older) cache for '", org, "'")
            return(old)
        }
        message("lipid enzymes: KEGG not reachable and no cache for '", org, "' -- genes not annotated")
        return(NULL)
    }
    lk <- do.call(rbind, strsplit(lk, "\t"))
    lk <- data.frame(ko = sub("^ko:", "", lk[, 1]), gene_id = lk[, 2], stringsAsFactors = FALSE)
    lk <- lk[lk$ko %in% kos, , drop = FALSE]
    sym <- character(0)
    if (nrow(lk) > 0) {
        ls <- .kegg_get(paste0("list/", org))
        if (!is.null(ls)) {
            p <- strsplit(ls, "\t")
            ids <- vapply(p, `[`, character(1), 1)
            desc <- vapply(p, function(x) x[length(x)], character(1))
            s <- trimws(sub("[,;].*$", "", desc))
            sym <- stats::setNames(s, ids)
        }
    }
    lk$symbol <- if (length(sym)) unname(sym[lk$gene_id]) else NA_character_
    lk$symbol[is.na(lk$symbol) | !nzchar(lk$symbol)] <- sub("^[a-z]+:", "", lk$gene_id[is.na(lk$symbol) | !nzchar(lk$symbol)])
    # keep the rows of an existing cache (incl. genes added by hand), add new KOs
    if (!is.null(old)) {
        lk <- rbind(old[, c("ko", "gene_id", "symbol")], lk[!lk$ko %in% queried, c("ko", "gene_id", "symbol")])
        lk <- lk[!duplicated(lk[, c("ko", "gene_id")]), , drop = FALSE]
    }
    dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
    utils::write.table(lk, f, sep = "\t", row.names = FALSE, quote = FALSE)
    writeLines(sort(unique(c(queried, kos))), fq)
    message("lipid enzymes: cached ", nrow(lk), " gene(s) for '", org, "' -> ", f)
    lk
}

#' Gene label for enzyme keys in one organism
#'
#' @param keys character vector; each element may be a "," / "|" separated
#'   list of enzyme keys (alternatives).
#' @param genes output of lipid_enzyme_genes() (NULL = not available).
#' @param max_genes cap per label.
#' @return character vector: "DGAT1, DGAT2" / "no annotated enzyme (org)" /
#'   "pmt-1, pmt-2 [alt. route]".
lipid_enzyme_label <- function(keys, genes, org, max_genes = 4) {
    tab <- lipid_reaction_ko()
    vapply(keys, function(key) {
        ks <- trimws(unlist(strsplit(key, "[,|]")))
        row <- tab[tab$enzyme %in% ks, , drop = FALSE]
        if (nrow(row) == 0) return(NA_character_)
        if (is.null(genes)) return(paste0("(", paste(unique(row$human_genes), collapse = "; "), " - genes not annotated)"))
        pick <- function(kos) {
            kos <- unique(unlist(strsplit(kos, ","))); kos <- kos[nzchar(kos)]
            g <- unique(genes$symbol[genes$ko %in% kos])
            if (length(g) > max_genes) g <- c(g[seq_len(max_genes)], "...")
            g
        }
        main <- pick(row$ko); alt <- pick(row$alt_ko)
        by_ec <- character(0)
        if (!length(main)) {
            ecs <- unique(unlist(strsplit(row$ec, ","))); ecs <- ecs[nzchar(ecs)]
            eck <- tryCatch(lipid_ec_ko(), error = function(e) NULL)
            if (!is.null(eck) && length(ecs)) by_ec <- pick(paste(eck$ko[eck$ec %in% ecs], collapse = ","))
        }
        if (length(main))       out <- paste(main, collapse = ", ")
        else if (length(by_ec)) out <- paste0(paste(by_ec, collapse = ", "), " [by EC]")
        else                    out <- ""
        if (length(alt)) {
            alt_txt <- paste0(paste(alt, collapse = ", "), " [alt. route]")
            # no gene on the main route: show only the alternative one
            out <- if (nzchar(out)) paste0(out, " | ", alt_txt) else alt_txt
        }
        if (!nzchar(out)) out <- paste0("no annotated enzyme (", org, ")")
        out
    }, character(1), USE.NAMES = FALSE)
}

#' NCBI taxonomy id of a KEGG organism (for STRING); NA if unknown
kegg_org_taxid <- function(org) {
    known <- c(hsa = 9606, mmu = 10090, rno = 10116, cfa = 9615, ssc = 9823, xtr = 8364,
               ath = 3702, sce = 4932, dme = 7227, dre = 7955, cel = 6239)
    if (org %in% names(known)) return(unname(known[org]))
    info <- .kegg_get(paste0("info/", org))
    if (is.null(info)) return(NA_integer_)
    tnum <- regmatches(info[2], regexpr("T[0-9]+", info[2]))
    if (!length(tnum)) return(NA_integer_)
    gn <- .kegg_get(paste0("get/gn:", tnum))
    tx <- grep("TAX:[0-9]+", gn, value = TRUE)
    if (!length(tx)) return(NA_integer_)
    as.integer(sub(".*TAX:([0-9]+).*", "\\1", tx[1]))
}
