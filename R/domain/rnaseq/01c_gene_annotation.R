# R/domain/rnaseq/01c_gene_annotation.R
#
# Gene annotation export: Enrichment/gene_annotation.csv
#
# The report and de_integration read gene symbols from
# Enrichment/gene_annotation.csv (gene_id, symbol, description, entrez_id).
# The annotation layer writes it from the configured annotation file, so
# symbols do not depend on pathway enrichment being enabled or on which
# enrichment route ran.
#
# The same file fills feature_annot in the Shiny payload, through
# prepare_rna_feature_annot().
#
# Reuses: %||%, strip_ensembl_version(), ensure_dir(), build_feature_annot().

#' Annotation file columns for a configured annotation source
#'
#' @param source The configured \code{annotation.source}.
#' @return list(gene_id, symbol, description) of column names, or NULL for a
#'   source whose columns are not fixed.
#' @keywords internal
rna_annotation_columns <- function(source) {
    switch(source %||% "",
        Ensembl = list(gene_id = "Ensembl_ID", symbol = "Gene_Symbol",
                       description = "Gene_Title"),
        Generic = list(gene_id = "Gene", symbol = "gene_name",
                       description = c("description", "protein_name")),
        NULL
    )
}


#' Which ids are Ensembl gene ids, with or without a version suffix
#'
#' @param ids Character vector.
#' @return Logical vector.
#' @keywords internal
is_ensembl_gene_id <- function(ids) {
    grepl("^ENS[A-Z]*G[0-9]+(\\.[0-9]+)?$", ids)
}


#' Reduce the loaded RNA annotation to gene id, symbol and description
#'
#' The columns are fixed per \code{annotation.source}; nothing is guessed from
#' the file. \code{"Ensembl"} is the BioMart export as
#' \code{process_annotation_data()} renames it. \code{"Generic"} is the
#' \code{Annotation.tab} that multiomics-annotation-prep publishes next to its
#' enrichment tables: \code{Gene}, \code{gene_name}, and \code{description} or
#' \code{protein_name} when present. Any other source, or a file without those
#' columns, yields no lookup and a message saying which columns were expected.
#'
#' @param annot Annotation data.frame from \code{load_and_process_annotation()},
#'   or NULL.
#' @param source The configured \code{annotation.source}.
#' @return Data frame with character columns \code{gene_id}, \code{symbol} and
#'   \code{description}, one row per annotation row that has both an id and a
#'   symbol; or NULL when no symbols can be read.
#' @examples
#' annot <- data.frame(Gene = c("g1", "g2"), gene_name = c("ABC1", "XYZ2"))
#' rna_annotation_lookup(annot, "Generic")
rna_annotation_lookup <- function(annot, source) {
    if (is.null(annot)) return(NULL)
    source <- source %||% ""

    wanted <- rna_annotation_columns(source)
    if (is.null(wanted)) {
        message("[annotation] gene symbols are read for annotation.source ",
                "'Ensembl' or 'Generic' only (configured: '", source,
                "'); gene_annotation.csv is not written.")
        return(NULL)
    }
    required <- c(wanted$gene_id, wanted$symbol)
    if (!all(required %in% colnames(annot))) {
        message("[annotation] the annotation file has no ",
                paste0("'", setdiff(required, colnames(annot)), "'", collapse = " / "),
                " column, which annotation.source '", source,
                "' needs for gene symbols; gene_annotation.csv is not written.")
        return(NULL)
    }

    desc_col <- intersect(wanted$description, colnames(annot))
    lookup <- data.frame(
        gene_id     = trimws(as.character(annot[[wanted$gene_id]])),
        symbol      = trimws(as.character(annot[[wanted$symbol]])),
        description = if (length(desc_col) > 0) {
            as.character(annot[[desc_col[1]]])
        } else {
            NA_character_
        },
        stringsAsFactors = FALSE
    )
    has_both <- !is.na(lookup$gene_id) & nzchar(lookup$gene_id) &
        !is.na(lookup$symbol) & nzchar(lookup$symbol)
    lookup[has_both, , drop = FALSE]
}


#' Keep the annotation rows whose key names exactly one symbol
#'
#' @param lookup Data frame with \code{symbol} and \code{description}.
#' @param key Character vector, one per row of \code{lookup}: the id each row
#'   is matched on.
#' @return list(table, ambiguous): \code{table} has one row per key that names a
#'   single symbol (with a \code{key} column); \code{ambiguous} holds the keys
#'   whose rows disagree on the symbol.
#' @keywords internal
.unambiguous_annotation <- function(lookup, key) {
    lookup$key <- key
    distinct <- lookup[!duplicated(lookup[, c("key", "symbol")]), , drop = FALSE]
    ambiguous <- unique(distinct$key[duplicated(distinct$key)])
    keep <- !distinct$key %in% ambiguous
    list(table = distinct[keep, , drop = FALSE], ambiguous = ambiguous)
}


#' Build the gene annotation table for a set of DE feature ids
#'
#' One row per feature id, in the order given, with the id unchanged (apart
#' from the \code{Gene:} prefix the report also removes before matching). The
#' symbol is found in two steps:
#' \enumerate{
#'   \item an exact match of the feature id on the annotation's gene id;
#'   \item for a feature id still unmatched that is an Ensembl gene id, and
#'     against annotation ids that are Ensembl gene ids, a match with the
#'     version suffix removed on both sides.
#' }
#' No other identifier has anything stripped. An id whose annotation rows name
#' more than one symbol is ambiguous: it gets no symbol, is not retried in step
#' 2, and is counted in a warning. A feature without a symbol carries its own
#' id as \code{symbol}, which is how the report recognises "no symbol".
#'
#' @param feature_ids Character vector of DE feature ids.
#' @param lookup Output of \code{rna_annotation_lookup()}.
#' @return Data frame with \code{gene_id}, \code{symbol}, \code{description} and
#'   \code{entrez_id} (always NA: the annotation file carries none), the schema
#'   of \code{Enrichment/gene_annotation.csv}.
#' @examples
#' lookup <- data.frame(gene_id = c("ENSG00000000001", "g2"),
#'                      symbol = c("ABC1", "XYZ2"),
#'                      description = c("example one", "example two"))
#' build_rna_gene_annotation(c("ENSG00000000001.4", "g2", "g3"), lookup)
build_rna_gene_annotation <- function(feature_ids, lookup) {
    ids <- unique(sub("^Gene:", "", as.character(feature_ids)))
    ids <- ids[!is.na(ids) & nzchar(ids)]

    exact <- .unambiguous_annotation(lookup, lookup$gene_id)
    hit <- match(ids, exact$table$key)
    symbol      <- exact$table$symbol[hit]
    description <- exact$table$description[hit]
    ambiguous   <- ids %in% exact$ambiguous

    retry <- is.na(hit) & !ambiguous & is_ensembl_gene_id(ids)
    n_fallback <- 0L
    if (any(retry)) {
        from_ensembl <- lookup[is_ensembl_gene_id(lookup$gene_id), , drop = FALSE]
        unversioned <- .unambiguous_annotation(
            from_ensembl, strip_ensembl_version(from_ensembl$gene_id))
        base <- strip_ensembl_version(ids[retry])
        hit2 <- match(base, unversioned$table$key)
        symbol[retry]      <- unversioned$table$symbol[hit2]
        description[retry] <- unversioned$table$description[hit2]
        ambiguous[retry]   <- base %in% unversioned$ambiguous
        n_fallback <- sum(!is.na(hit2))
    }

    message(sprintf(
        "[annotation] gene symbols: %d of %d features matched exactly, %d by Ensembl id without version",
        sum(!is.na(hit)), length(ids), n_fallback))
    if (any(ambiguous)) {
        warning(sprintf(
            paste0("[annotation] %d feature id(s) match annotation rows that name ",
                   "different gene symbols (for example '%s'). They are left ",
                   "without a symbol; remove the conflicting rows from the ",
                   "annotation file to resolve them."),
            sum(ambiguous), ids[ambiguous][1]), call. = FALSE)
    }

    no_symbol <- is.na(symbol)
    data.frame(
        gene_id     = ids,
        symbol      = ifelse(no_symbol, ids, symbol),
        description = description,
        entrez_id   = NA_character_,
        stringsAsFactors = FALSE
    )
}


#' Write Enrichment/gene_annotation.csv
#'
#' The only writer of the file. An existing copy is removed first, so a report
#' never shows symbols from an earlier run, and the table comes from one of two
#' sources:
#' \itemize{
#'   \item the online enrichment route's own annotation, when it produced one
#'     (\code{pathway_res$annotation$annotation}). It is written as that route
#'     returned it, which is what the route used to save itself; this source
#'     goes away with the route (#339).
#'   \item otherwise the configured annotation file, through
#'     \code{rna_annotation_lookup()} and \code{build_rna_gene_annotation()}.
#' }
#' Writing from the enrichment result, rather than inside the enrichment module,
#' is what keeps the file right when that module returns early (no gene sets
#' loaded) or is not rerun at all: this target reads its stored result.
#'
#' @param de_res Result of \code{mod_rnaseq_de()}; its \code{tables} supply the
#'   feature ids.
#' @param annot \code{rna_annot}: the loaded annotation, or NULL.
#' @param config Full pipeline config.
#' @param out_dir RNA output directory.
#' @param pathway_res Result of \code{mod_rnaseq_pathway()}.
#' @return Path of \code{gene_annotation.csv} when one was written, otherwise
#'   \code{character(0)}. The target is \code{format = "file"}, so a copy
#'   deleted or edited after the run is rebuilt.
write_rna_gene_annotation <- function(de_res, annot, config, out_dir,
                                      pathway_res = NULL) {
    anno_file <- file.path(out_dir, "Enrichment", "gene_annotation.csv")
    unlink(anno_file)

    online <- pathway_res$annotation$annotation
    if (is.data.frame(online) && nrow(online) > 0) {
        table <- online
        message("[annotation] gene symbols from the online enrichment route's annotation")
    } else {
        lookup <- rna_annotation_lookup(annot, config$modes$rna$annotation$source)
        feature_ids <- unlist(lapply(de_res$tables, function(x) x$FeatureID),
                              use.names = FALSE)
        if (is.null(lookup) || length(feature_ids) == 0) return(character(0))
        table <- build_rna_gene_annotation(feature_ids, lookup)
    }

    ensure_dir(dirname(anno_file))
    utils::write.csv(table, anno_file, row.names = FALSE)
    message("[annotation] Saved gene annotation to: ", anno_file)
    anno_file
}


#' Build the payload's feature_annot from the annotation file
#'
#' Puts the annotation rows in the order of the payload's genes and hands them
#' to \code{build_feature_annot()}, so the row names are the gene ids of
#' \code{expr_norm}. The gene id column is the one \code{annotation.source}
#' fixes, else the configured \code{id_columns$gene_id}; it is never guessed.
#'
#' Genes are matched as in \code{build_rna_gene_annotation()}: exactly, then for
#' Ensembl gene ids without the version suffix. A gene with no annotation row,
#' or with several that differ, keeps its row with \code{NA} values.
#'
#' @param annot Annotation data.frame from \code{load_and_process_annotation()}.
#' @param feature_ids Row names of \code{expr_norm}.
#' @param source The configured \code{annotation.source}.
#' @param gene_id_col The configured \code{id_columns$gene_id}.
#' @return Data frame with one row per feature id, in the order given; or NULL,
#'   with a warning, when no id column is found or no gene matches.
#' @examples
#' annot <- data.frame(Gene = c("g1", "g2"), gene_name = c("ABC1", "XYZ2"))
#' prepare_rna_feature_annot(annot, c("g2", "g1", "g3"), "Generic")
prepare_rna_feature_annot <- function(annot, feature_ids, source, gene_id_col = NULL) {
    # read.delim() made the file's headers syntactic, so the configured name is
    # also looked up in that form.
    candidates <- unique(c(rna_annotation_columns(source)$gene_id, gene_id_col,
                           make.names(gene_id_col %||% character(0))))
    id_col <- intersect(candidates, colnames(annot))[1]
    if (is.na(id_col)) {
        warning("[annotation] the annotation file has no gene id column (looked for ",
                paste0("'", candidates, "'", collapse = " / "),
                "); it is not used for feature_annot in the Shiny payload.",
                call. = FALSE)
        return(NULL)
    }

    annot[[id_col]] <- trimws(as.character(annot[[id_col]]))
    has_id <- !is.na(annot[[id_col]]) & nzchar(annot[[id_col]])
    annot <- unique(annot[has_id, , drop = FALSE])
    keys <- annot[[id_col]]
    ids <- sub("^Gene:", "", feature_ids)

    hit <- match(ids, keys)
    ambiguous <- ids %in% keys[duplicated(keys)]
    retry <- is.na(hit) & is_ensembl_gene_id(ids)
    if (any(retry)) {
        base_keys <- ifelse(is_ensembl_gene_id(keys), strip_ensembl_version(keys), NA)
        base <- strip_ensembl_version(ids[retry])
        hit[retry] <- match(base, base_keys)
        ambiguous[retry] <- base %in% base_keys[duplicated(base_keys)]
    }
    if (all(is.na(hit))) {
        warning("[annotation] none of the ids in annotation column '", id_col,
                "' match the genes of this run; the file is not used for ",
                "feature_annot in the Shiny payload.", call. = FALSE)
        return(NULL)
    }
    if (any(ambiguous)) {
        warning(sprintf(
            paste0("[annotation] %d gene(s) match several different annotation ",
                   "rows (for example '%s'). They are left without annotation in ",
                   "the Shiny payload; keep one row per gene to resolve them."),
            sum(ambiguous), feature_ids[ambiguous][1]), call. = FALSE)
        hit[ambiguous] <- NA
    }
    message(sprintf("[annotation] feature_annot: %d of %d genes annotated",
                    sum(!is.na(hit)), length(ids)))

    aligned <- annot[hit, , drop = FALSE]
    aligned[[id_col]] <- feature_ids
    build_feature_annot(aligned, id_col)
}
