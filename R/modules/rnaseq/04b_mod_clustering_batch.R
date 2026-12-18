#' RNA-seq clustering of the uncorrected values, kept for comparison
#'
#' When the batch-corrected values are canonical
#' ([resolve_rna_batch_canonical()]), the canonical clustering
#' (`rna_clustering_obj`, under `Clustering/`) runs on them, and behind it the
#' Excel order, the cluster-based enrichment and the Shiny payload. This
#' module then runs [mod_rnaseq_clustering()] once more on the uncorrected
#' matrix, with the same DE genes, config and code, into
#' `Uncorrected_comparison/Clustering/`, titled "Uncorrected (comparison)", and
#' puts both sets of cluster assignments side by side.
#'
#' When the correction ran but does not protect the clustering group, the
#' corrected values are not canonical and were not clustered: nothing is run
#' here, and the reason is recorded (the correction itself warns). That is a
#' property of the design, not a failure.
#'
#' What happened is written to `Datasets/clustering_batch_correction.tsv`
#' ([rna_batch_clustering_record()]), which the report reads. Nothing is
#' recorded when no correction ran or clustering is disabled. This module's
#' files of an earlier run are removed first in every case, so they never
#' outlive their run.
#'
#' @param pre List returned by `preprocess_rna()` (the uncorrected values).
#' @param batch_corrected Output of [compute_rna_batch_correction()].
#' @param de_res DE results list from `mod_rnaseq_de()`.
#' @param clustering_res The canonical clustering ([mod_rnaseq_clustering()]).
#' @param config Full config list.
#' @param out_dir RNA output directory.
#' @return A list with `status` (`"not_run"`, `"completed"` or `"skipped"`),
#'   `record` (the written record, or `NULL` when not run), `clustering` (the
#'   result of [mod_rnaseq_clustering()] on the uncorrected matrix, or `NULL`),
#'   `comparison` (see [compare_rna_cluster_assignments()], or `NULL`) and
#'   `files` (paths written, existing on disk; `character(0)` when not run).
mod_rnaseq_clustering_batch_corr <- function(pre, batch_corrected, de_res,
                                             clustering_res, config, out_dir) {
    stopifnot(is.character(out_dir), length(out_dir) == 1)
    datasets_dir <- create_legacy_output_dirs(out_dir, create = TRUE)$datasets
    comparison_file <- file.path(datasets_dir, "clustering_batch_comparison.tsv")
    record_file <- file.path(datasets_dir, "clustering_batch_correction.tsv")
    remove_rna_batch_clustering_outputs(out_dir, c(comparison_file, record_file))

    cl <- config$modes$rna$clustering
    if (!isTRUE(batch_corrected$ran) || is.null(cl) || isFALSE(cl$enabled)) {
        message("[rnaseq clustering] No batch correction ran, or clustering is disabled -- ",
                "no comparison clustering.")
        return(list(status = "not_run", record = NULL, clustering = NULL,
                    comparison = NULL, files = character(0)))
    }

    rec <- batch_corrected$record
    finish <- function(status, reason, clustering = NULL, comparison = NULL,
                       files = character(0)) {
        record <- rna_batch_clustering_record(
            status, reason, rec$method, rec$group_col, rec$clustering_group_col,
            rec$clustering_relation, strsplit(rec$batch_cols, ";", fixed = TRUE)[[1]])
        files <- unique(c(files, save_tsv(record, datasets_dir, basename(record_file))))
        list(status = status, record = record, clustering = clustering,
             comparison = comparison, files = files[file.exists(files)])
    }

    if (!isTRUE(batch_corrected$canonical)) {
        skipped <- finish("skipped", rec$clustering_relation)
        message("[rnaseq clustering] ", rna_batch_clustering_note(skipped$record))
        return(skipped)
    }

    uncorrected_res <- mod_rnaseq_clustering(
        pre       = pre,
        de_res    = de_res,
        config    = config,
        out_dir   = file.path(out_dir, "Uncorrected_comparison"),
        title_tag = rna_clustering_title_tag(rec, comparison = TRUE)
    )
    if (length(uncorrected_res$files) == 0) {
        skipped <- finish("skipped", "no_output", clustering = uncorrected_res)
        message("[rnaseq clustering] ", rna_batch_clustering_note(skipped$record))
        return(skipped)
    }

    comparison <- compare_rna_cluster_assignments(
        uncorrected_res$objects$clusters, clustering_res$objects$clusters
    )
    files <- uncorrected_res$files
    if (!is.null(comparison)) {
        files <- c(files, save_tsv(comparison, datasets_dir, basename(comparison_file)))
    }
    finish("completed", NA_character_, clustering = uncorrected_res,
           comparison = comparison, files = files)
}

#' Remove what an earlier comparison clustering left behind
#'
#' Removes the files inside this module's own `Uncorrected_comparison`
#' directory and the given files, then the directories that this leaves
#' empty. An emptied `Partition_clustering_<k>_clusters` directory of an
#' earlier run with another `k` would otherwise stay next to the new one.
#' Nothing outside that directory is touched, and a directory that still
#' holds a file is kept.
#'
#' @param out_dir RNA output directory.
#' @param files Further files of this module to remove (its tables).
#' @return `invisible(NULL)`.
remove_rna_batch_clustering_outputs <- function(out_dir, files = character(0)) {
    own_root <- file.path(out_dir, "Uncorrected_comparison")
    own_roots <- own_root[dir.exists(own_root)]
    stale <- c(list.files(own_roots, recursive = TRUE, full.names = TRUE, all.files = TRUE),
               files)
    stale <- stale[file.exists(stale) & !dir.exists(stale)]
    if (length(stale) > 0) file.remove(stale)

    # Deepest first, so a parent emptied by its children goes too.
    dirs <- c(list.dirs(own_roots, recursive = TRUE, full.names = TRUE))
    dirs <- unique(dirs[order(nchar(dirs), decreasing = TRUE)])
    for (d in dirs) {
        if (length(list.files(d, all.files = TRUE, no.. = TRUE)) == 0) {
            unlink(d, recursive = TRUE)
        }
    }
    invisible(NULL)
}

#' Put two cluster assignments of the same genes side by side
#'
#' Cluster numbers are arbitrary in each run, so equal numbers do not mean the
#' same cluster; the table is meant to be cross-tabulated.
#'
#' @param uncorrected,corrected Named cluster vectors (gene -> cluster) from
#'   the clustering of the uncorrected and of the batch-corrected matrix, or
#'   `NULL` when that run assigned no clusters.
#' @return A data.frame with `gene`, `cluster_uncorrected` and
#'   `cluster_batch_corrected` (`NA` where a run did not assign the gene),
#'   ordered by gene; `NULL` when either run assigned no clusters.
#' @examples
#' compare_rna_cluster_assignments(c(g1 = 1, g2 = 2), c(g2 = 1, g1 = 1))
compare_rna_cluster_assignments <- function(uncorrected, corrected) {
    if (length(uncorrected) == 0 || length(corrected) == 0 ||
        is.null(names(uncorrected)) || is.null(names(corrected))) {
        return(NULL)
    }
    genes <- sort(union(names(uncorrected), names(corrected)))
    data.frame(
        gene                    = genes,
        cluster_uncorrected     = unname(uncorrected[genes]),
        cluster_batch_corrected = unname(corrected[genes]),
        stringsAsFactors = FALSE
    )
}
