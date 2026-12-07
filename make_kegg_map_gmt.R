# Build KEGG *reference* (map) compound GMTs - organism-independent pathways,
# covering bacterial + mammalian metabolism. Use for mixed / microbiome samples.
#
# Run from anywhere:  source("C:/Metabolomics Report Pipeline/multiomics-core_for_ifat/make_kegg_map_gmt.R")
# Writes (absolute paths, independent of your working directory):
#   <root>/gmt/kegg_compounds_map_metabolism_only.gmt   <- used by organism: "map" + gmt_file: "auto"
#   <root>/gmt/kegg_compounds_map.gmt
PIPE_ROOT <- "C:/Metabolomics Report Pipeline/multiomics-core_for_ifat"

gmt_dir <- file.path(PIPE_ROOT, "gmt")
if (!dir.exists(PIPE_ROOT)) stop("PIPE_ROOT not found: ", PIPE_ROOT)
dir.create(gmt_dir, showWarnings = FALSE, recursive = TRUE)

rd <- function(p) readLines(url(paste0("https://rest.kegg.jp/", p)), warn = FALSE)
message("Downloading KEGG reference pathways ...")
pw <- do.call(rbind, strsplit(rd("list/pathway"), "\t"))
ids <- sub("^path:", "", pw[, 1]); num <- sub("^map", "", ids)
lk  <- do.call(rbind, strsplit(rd("link/compound/pathway"), "\t"))
lk  <- lk[grepl("^path:map", lk[, 1]), , drop = FALSE]
sets <- split(sub("^cpd:", "", lk[, 2]), sub("^path:map", "", lk[, 1]))

write_set <- function(keep, f) {
  lines <- character(0)
  for (i in which(keep)) {
    s <- unique(sets[[num[i]]])
    if (length(s) >= 2) lines <- c(lines, paste(c(ids[i], pw[i, 2], s), collapse = "\t"))
  }
  writeLines(lines, f)
  message(f, "  ->  ", length(lines), " pathways")
}
write_set(as.integer(num) < 1100, file.path(gmt_dir, "kegg_compounds_map_metabolism_only.gmt"))
write_set(!grepl("^01[12]", num),  file.path(gmt_dir, "kegg_compounds_map.gmt"))
message("Done.")
