# make_kegg_org_filtered_gmt.R  (2026-11-23)
# Organism-filtered KEGG compound GMT.
#
# Problem: in KEGG, an organism pathway (e.g. kpn00999) exists as soon as the
# organism has >=1 gene on the map, and its compound list is the FULL reference
# map (all 159 compounds of "plant secondary metabolites", etc.).
#
# Fix: keep in each pathway only compounds that take part in a reaction that
#   (a) belongs to that pathway map, AND
#   (b) is catalysed by an enzyme (KO) the organism actually has,
# intersected with the compounds drawn on the map (drops stray cofactors).
#
#   org genes --link/ko/<org>--> KOs --link/reaction/ko--> reactions
#   reactions ∩ link/reaction/pathway(map) --link/compound/reaction--> compounds
#   compounds ∩ link/compound/pathway(map)
#
# Usage (Windows R, from the pipeline root - needs internet to rest.kegg.jp):
#   Rscript tools/make_kegg_org_filtered_gmt.R kpn
#   Rscript tools/make_kegg_org_filtered_gmt.R kpn 3      # min set size (default 3)
# Output:
#   gmt/kegg_compounds_<org>_orgfiltered.gmt
#   gmt/kegg_compounds_<org>_orgfiltered_summary.tsv  (before/after per pathway)
# Then in config:  gmt_file: "gmt/kegg_compounds_kpn_orgfiltered.gmt"

kegg_get <- function(path, tries = 3) {
    for (i in seq_len(tries)) {
        x <- tryCatch(readLines(url(paste0("https://rest.kegg.jp/", path)), warn = FALSE),
                      error = function(e) NULL)
        if (length(x)) return(x)
        Sys.sleep(2 * i)
    }
    stop("KEGG REST failed: ", path)
}
two_col <- function(x) {
    m <- do.call(rbind, strsplit(x, "\t", fixed = TRUE))
    data.frame(a = m[, 1], b = m[, 2], stringsAsFactors = FALSE)
}
strip <- function(x) sub("^[a-z]+:", "", x)

build_org_filtered_gmt <- function(org, min_size = 3, gmt_dir = "gmt",
                                   metabolism_only = TRUE) {
    message("Downloading KEGG tables for '", org, "' ...")
    pw    <- two_col(kegg_get(paste0("list/pathway/", org)))
    pcpd  <- two_col(kegg_get("link/compound/pathway"))   # path:mapNNNNN  cpd:C...
    gko   <- two_col(kegg_get(paste0("link/ko/", org)))  # org:gene      ko:K...
    korn  <- two_col(kegg_get("link/reaction/ko"))       # ko:K...       rn:R...
    prn   <- two_col(kegg_get("link/reaction/pathway"))  # path:rnNNNNN / mapNNNNN  rn:R...
    rncpd <- two_col(kegg_get("link/compound/reaction")) # rn:R...       cpd:C...

    ids <- strip(pw$a)
    num <- sub("^[a-z]+", "", ids)
    nms <- sub(" - [^-]*$", "", pw$b)
    keep <- if (metabolism_only) as.integer(num) < 1100 else !grepl("^01[12]", num)

    org_ko  <- unique(strip(gko$b))
    org_rn  <- unique(strip(korn$b[strip(korn$a) %in% org_ko]))
    message(length(org_ko), " KOs, ", length(org_rn), " reactions with an ", org, " enzyme")

    map_cpd <- split(strip(pcpd$b), sub("^path:map", "", pcpd$a))
    prn     <- prn[grepl("^path:map", prn$a), ]
    map_rn  <- split(strip(prn$b), sub("^path:map", "", prn$a))
    rn_cpd  <- split(strip(rncpd$b), strip(rncpd$a))

    lines <- character(0)
    summ  <- list()
    for (i in which(keep)) {
        n    <- num[i]
        full <- unique(map_cpd[[n]])
        rxn  <- intersect(map_rn[[n]], org_rn)
        cpd  <- intersect(unique(unlist(rn_cpd[rxn], use.names = FALSE)), full)
        summ[[length(summ) + 1]] <- data.frame(
            pathway = ids[i], name = nms[i], full_size = length(full),
            org_reactions = length(rxn), filtered_size = length(cpd),
            kept = length(cpd) >= min_size)
        if (length(cpd) >= min_size)
            lines <- c(lines, paste(c(ids[i], nms[i], sort(cpd)), collapse = "\t"))
    }
    summ <- do.call(rbind, summ)
    dir.create(gmt_dir, showWarnings = FALSE, recursive = TRUE)
    out  <- file.path(gmt_dir, paste0("kegg_compounds_", org, "_orgfiltered.gmt"))
    writeLines(lines, out)
    write.table(summ, sub("\\.gmt$", "_summary.tsv", out), sep = "\t",
                row.names = FALSE, quote = FALSE)
    message("Wrote ", length(lines), " of ", nrow(summ), " pathways -> ", out,
            "  (compounds: ", sum(summ$full_size), " -> ", sum(summ$filtered_size), ")")
    invisible(out)
}

if (sys.nframe() == 0L) {
    a <- commandArgs(trailingOnly = TRUE)
    if (!length(a)) stop("usage: Rscript tools/make_kegg_org_filtered_gmt.R <kegg_org> [min_size]")
    build_org_filtered_gmt(a[1], if (length(a) > 1) as.integer(a[2]) else 3)
}
