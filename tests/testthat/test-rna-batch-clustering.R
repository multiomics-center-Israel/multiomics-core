# Tests for the RNA clustering under a batch correction: the canonical
# decision, the uncorrected comparison (R/modules/rnaseq/04b_mod_clustering_batch.R)
# and the titles
# test-rna-batch-clustering.R
#
# All data here is synthetic; the fixtures are in helper-rna-batch.R.

bc_clustering_config <- function(enabled = TRUE, group_col = "Condition") {
    cfg <- bc_config()
    cfg$modes$rna$clustering <- list(
        enabled   = enabled,
        group_col = group_col,
        steps = list(
            hierarchical    = list(enabled = TRUE, k = 3),
            partition       = list(enabled = FALSE),
            binary_patterns = list(enabled = FALSE)
        )
    )
    cfg
}

test_that("compare_rna_cluster_assignments lines the two runs up by gene", {
    cmp <- compare_rna_cluster_assignments(c(g2 = 2, g1 = 1, g3 = 2), c(g1 = 1, g2 = 1, g4 = 3))
    expect_identical(cmp$gene, c("g1", "g2", "g3", "g4"))
    expect_identical(cmp$cluster_uncorrected, c(1, 2, 2, NA))
    expect_identical(cmp$cluster_batch_corrected, c(1, 1, NA, 3))

    expect_null(compare_rna_cluster_assignments(NULL, c(g1 = 1)))
    expect_null(compare_rna_cluster_assignments(c(g1 = 1), NULL))
    expect_null(compare_rna_cluster_assignments(c(1, 2), c(g1 = 1)))
})

test_that("no correction ran: nothing is clustered and this module's outputs are removed", {
    out_dir <- withr::local_tempdir()
    old_dir <- file.path(out_dir, "Uncorrected_comparison", "Clustering", "Hierarchical")
    dir.create(old_dir, recursive = TRUE)
    dir.create(file.path(out_dir, "Datasets"))
    stale <- c(file.path(old_dir, "Hierarchical_DE_heatmap.png"),
               file.path(out_dir, "Datasets", "clustering_batch_comparison.tsv"))
    file.create(stale)
    # The canonical clustering directory is not this module's to clean, and
    # neither is a directory of another layout.
    dir.create(file.path(out_dir, "Clustering"))
    canonical <- file.path(out_dir, "Clustering", "Hierarchical_DE_heatmap.png")
    file.create(canonical)
    other <- file.path(out_dir, "Batch_corrected_limma", "Clustering", "kept.png")
    dir.create(dirname(other), recursive = TRUE)
    file.create(other)

    pre <- make_bc_pre()
    res <- suppressMessages(mod_rnaseq_clustering_batch_corr(
        pre, list(ran = FALSE), list(tables = list()), list(objects = list()),
        bc_clustering_config(), out_dir))
    expect_identical(res$status, "not_run")
    expect_null(res$record)
    expect_identical(res$files, character(0))
    expect_false(any(file.exists(stale)))
    # The emptied directories go too, so an old one cannot stand in for a new.
    expect_false(dir.exists(file.path(out_dir, "Uncorrected_comparison")))
    expect_true(file.exists(canonical))
    expect_true(file.exists(other))
    expect_false(file.exists(file.path(out_dir, "Datasets", "clustering_batch_correction.tsv")))
})

test_that("clustering disabled: no comparison is clustered or recorded", {
    out_dir <- withr::local_tempdir()
    pre <- make_bc_pre()
    cfg <- bc_clustering_config(enabled = FALSE)
    corrected <- compute_rna_batch_correction(pre, cfg)
    # With nothing clustered, a correction that ran is canonical.
    expect_true(corrected$canonical)
    res <- suppressMessages(mod_rnaseq_clustering_batch_corr(
        pre, corrected, list(tables = list()), list(objects = list()), cfg, out_dir))
    expect_identical(res$status, "not_run")
    expect_null(res$comparison)
    expect_length(res$files, 0)
    expect_length(list.files(file.path(out_dir, "Datasets")), 0)
})

test_that("canonical correction: the corrected values are clustered, the uncorrected kept to compare", {
    skip_if_not_installed("pheatmap")
    out_dir <- withr::local_tempdir()
    pre <- make_bc_pre()
    before <- pre
    cfg <- bc_clustering_config()
    de_res <- suppressMessages(mod_rnaseq_de(pre, list(contrasts = pre$contrasts), cfg))
    corrected <- compute_rna_batch_correction(pre, cfg)
    expect_true(corrected$canonical)

    # What the pipeline does for rna_clustering_obj.
    canonical_pre <- select_rna_canonical(pre, rna_corrected_pre(pre, corrected), corrected)
    canonical <- suppressMessages(mod_rnaseq_clustering(
        canonical_pre, de_res, cfg, out_dir,
        title_tag = rna_clustering_title_tag(corrected$record)))
    canonical_files <- canonical$files[file.exists(canonical$files)]
    expect_gt(length(canonical_files), 0)
    expect_true(all(startsWith(canonical_files, file.path(out_dir, "Clustering"))))
    md5_before <- tools::md5sum(canonical_files)

    # The z-scores behind the Excel and the payload come from the corrected values.
    z <- canonical$excel_order$zscore_mat
    ids <- intersect(canonical$excel_order$ordered_ids, rownames(z))
    expect_gt(length(ids), 1)
    expect_equal(unname(z[ids, ]), unname(zscore_rows(corrected$expr_work[ids, ])))

    res <- suppressMessages(mod_rnaseq_clustering_batch_corr(
        pre, corrected, de_res, canonical, cfg, out_dir))
    expect_identical(pre, before)
    expect_identical(res$status, "completed")
    expect_identical(res$record$relation, "same")
    expect_true(is.na(res$record$reason))

    # The comparison clusters the uncorrected values, in its own directory,
    # with the same file names; the canonical files are not rewritten.
    comparison_root <- file.path(out_dir, "Uncorrected_comparison", "Clustering")
    clustering_files <- res$files[!startsWith(res$files, file.path(out_dir, "Datasets"))]
    expect_setequal(basename(setdiff(res$files, clustering_files)),
                    c("clustering_batch_comparison.tsv", "clustering_batch_correction.tsv"))
    expect_true(all(startsWith(clustering_files, comparison_root)))
    expect_setequal(basename(clustering_files), basename(canonical$files))
    expect_identical(tools::md5sum(canonical_files), md5_before)
    z_unc <- res$clustering$excel_order$zscore_mat
    expect_equal(unname(z_unc[ids, ]), unname(zscore_rows(pre$expr_work[ids, ])))

    # Both assignments are kept, for the same genes.
    cmp <- res$comparison
    expect_named(cmp, c("gene", "cluster_uncorrected", "cluster_batch_corrected"))
    expect_setequal(cmp$gene, names(canonical$objects$clusters))
    expect_false(anyNA(cmp))
    written <- read.delim(file.path(out_dir, "Datasets", "clustering_batch_comparison.tsv"),
                          stringsAsFactors = FALSE)
    expect_identical(written$gene, cmp$gene)
})

# --- The clustering group and what the correction kept ------------------------

test_that("classify_rna_clustering_group tells the five relations apart", {
    meta <- bc_meta()
    classify <- function(kept, clustering, kept_col, clustering_col, batch_cols = "Batch") {
        classify_rna_clustering_group(kept, clustering, lapply(batch_cols, function(b) meta[[b]]),
                                      kept_col, clustering_col, batch_cols)
    }

    same <- classify(meta$Condition, meta$Condition, "Condition", "Condition")
    expect_identical(same, list(relation = "same", protected = TRUE))

    # A coarser column: every kept group lies in one clustering group.
    fine <- paste(meta$Condition, meta$Run)
    determined <- classify(fine, meta$Condition, "Fine", "Condition")
    expect_identical(determined$relation, "determined_by_kept_group")
    expect_true(determined$protected)

    batch_col <- classify(meta$Condition, meta$Batch, "Condition", "Batch")
    expect_identical(batch_col, list(relation = "batch_column", protected = FALSE))
    second_batch <- classify(meta$Condition, meta$Run, "Condition", "Run",
                             batch_cols = c("Batch", "Run"))
    expect_identical(second_batch$relation, "batch_column")

    # Within each condition, this column is the batch under another name.
    site <- paste(meta$Condition, meta$Batch)
    confounded <- classify(meta$Condition, site, "Condition", "Site")
    expect_identical(confounded, list(relation = "confounded_with_batch", protected = FALSE))

    # Crossed with batch: identifiable, but not in the correction's model.
    crossed <- classify(meta$Condition, meta$Run, "Condition", "Run")
    expect_identical(crossed, list(relation = "not_protected", protected = FALSE))

    # Imbalance is not confounding: this column follows the batch except for
    # one sample, so it is heavily unbalanced yet still identifiable.
    nearly_batch <- meta$Batch
    nearly_batch[1] <- "B2"
    unbalanced <- classify(meta$Condition, nearly_batch, "Condition", "NearlyBatch")
    expect_identical(unbalanced$relation, "not_protected")
})

test_that("rna_batch_clustering_note says why the corrected values were not clustered", {
    rec <- function(status, reason, relation, clustering_col = "Line") {
        rna_batch_clustering_record(status, reason, "limma", "Condition", clustering_col,
                                    relation, "Batch")
    }
    expect_null(rna_batch_clustering_note(NULL))
    expect_null(rna_batch_clustering_note(rec("completed", NA_character_, "same")))
    expect_null(rna_batch_clustering_note(
        rec("completed", NA_character_, "determined_by_kept_group")))

    skipped <- rna_batch_clustering_note(rec("skipped", "batch_column", "batch_column",
                                             clustering_col = "Batch"))
    expect_match(skipped, "based on the uncorrected values", fixed = TRUE)
    expect_match(skipped, "'Batch' is a batch column", fixed = TRUE)
    confounded <- rna_batch_clustering_note(
        rec("skipped", "confounded_with_batch", "confounded_with_batch"))
    expect_match(confounded, "cannot be told apart from batch", fixed = TRUE)
    expect_match(confounded, "within the groups of 'Condition'", fixed = TRUE)
    unprotected <- rna_batch_clustering_note(rec("skipped", "not_protected", "not_protected"))
    expect_match(unprotected, "not explicitly protected", fixed = TRUE)
    # Identifiable or balanced does not mean preserved.
    expect_match(unprotected, "also where it is balanced across batches", fixed = TRUE)
    no_output <- rna_batch_clustering_note(rec("skipped", "no_output", "same"))
    expect_match(no_output, "based on the batch-corrected values", fixed = TRUE)
    expect_match(no_output, "kept for comparison, produced no output", fixed = TRUE)
})

test_that("an unprotected clustering group skips the corrected clustering without failing", {
    pre <- make_bc_pre()
    pre$meta$Site <- paste(pre$meta$Condition, pre$meta$Batch)
    cases <- list(Batch = "batch_column", Site = "confounded_with_batch",
                  Run = "not_protected")
    for (group_col in names(cases)) {
        out_dir <- withr::local_tempdir()
        cfg <- bc_clustering_config(group_col = group_col)
        expect_warning(corrected <- compute_rna_batch_correction(pre, cfg),
                       "not used as the canonical expression")
        expect_false(corrected$canonical)
        expect_identical(rna_clustering_title_tag(corrected$record), "Uncorrected")
        expect_message(
            res <- mod_rnaseq_clustering_batch_corr(
                pre, corrected, list(tables = list()), list(objects = list()), cfg, out_dir),
            "were not clustered")
        expect_identical(res$status, "skipped")
        expect_identical(res$record$reason, cases[[group_col]])
        expect_null(res$clustering)

        # The skip is on record, with its reason, and nothing was clustered.
        record_file <- file.path(out_dir, "Datasets", "clustering_batch_correction.tsv")
        expect_identical(res$files, record_file)
        written <- read.delim(record_file, stringsAsFactors = FALSE)
        expect_identical(written$status, "skipped")
        expect_identical(written$reason, cases[[group_col]])
        expect_identical(written$kept_group_col, "Condition")
        expect_identical(written$clustering_group_col, group_col)
        expect_false(dir.exists(file.path(out_dir, "Uncorrected_comparison")))
    }
})

# --- Titles -------------------------------------------------------------------

test_that("clustering titles say which values were clustered, from the record", {
    expect_null(rna_clustering_title_tag(NULL))
    expect_identical(rna_clustering_title_tag(data.frame(canonical = TRUE)), "Batch-corrected")
    expect_identical(rna_clustering_title_tag(data.frame(canonical = FALSE)), "Uncorrected")
    expect_identical(rna_clustering_title_tag(data.frame(canonical = TRUE), comparison = TRUE),
                     "Uncorrected (comparison)")
    # A record written before the field existed describes uncorrected values.
    expect_identical(rna_clustering_title_tag(data.frame(method = "limma")), "Uncorrected")

    expect_identical(tag_plot_title("Partition clustering (k=3)", NULL),
                     "Partition clustering (k=3)")
    expect_identical(tag_plot_title("Partition clustering (k=3)", "Batch-corrected"),
                     "Partition clustering (k=3) — Batch-corrected")

    skip_if_not_installed("ggplot2")
    long_df <- data.frame(Gene = c("g1", "g2", "g1", "g2"), Name = c("g1", "g2", "g1", "g2"),
                          Exp = c(1, 2, 3, 4), Group = c("A", "A", "B", "B"), Cluster = 1L)
    expect_identical(build_cluster_profile_plots(long_df)[["1"]]$labels$title,
                     "Cluster 1 (n=2)")
    expect_identical(
        build_cluster_profile_plots(long_df, title_tag = "Batch-corrected")[["1"]]$labels$title,
        "Cluster 1 (n=2) — Batch-corrected")
})

# --- Stale directories and report discovery -----------------------------------

test_that("the directory of an earlier K does not survive or stand in for the new one", {
    out_dir <- withr::local_tempdir()
    root <- file.path(out_dir, "Uncorrected_comparison", "Clustering")
    old_k <- file.path(root, "Partition_clustering", "Partition_clustering_7_clusters")
    dir.create(old_k, recursive = TRUE)
    file.create(file.path(old_k, "Partition_clustering_heatmap.png"))
    file.create(file.path(old_k, "partition_clusters.tsv"))

    # Cleanup: the old K's files and its directory go.
    remove_rna_clustering_outputs(file.path(out_dir, "Uncorrected_comparison"))
    expect_false(dir.exists(old_k))
    expect_false(dir.exists(file.path(out_dir, "Uncorrected_comparison")))

    # Discovery: an empty directory left by anything else is not picked.
    new_k <- file.path(root, "Partition_clustering", "Partition_clustering_4_clusters")
    dir.create(old_k, recursive = TRUE)
    expect_identical(rna_partition_heatmap_dir(root), NA_character_)
    dir.create(new_k)
    file.create(file.path(new_k, "Partition_clustering_heatmap.png"))
    expect_identical(rna_partition_heatmap_dir(root), new_k)

    # A directory that still holds a file of someone else's is kept.
    foreign <- file.path(out_dir, "Clustering", "Partition_clustering")
    dir.create(foreign, recursive = TRUE)
    file.create(file.path(foreign, "kept.txt"))
    remove_rna_clustering_outputs(file.path(out_dir, "Uncorrected_comparison"))
    expect_true(file.exists(file.path(foreign, "kept.txt")))
    expect_false(dir.exists(root))
})

test_that("the report view of the comparison does not depend on the canonical clustering", {
    rna_dir <- withr::local_tempdir()
    rec <- function(status, reason, relation) {
        rna_batch_clustering_record(status, reason, "limma", "Condition", "Run", relation, "Batch")
    }
    expect_false(rna_batch_clustering_view(NULL, rna_dir)$show)

    # A skip is shown, with its reason, although there is no figure at all.
    skipped <- rna_batch_clustering_view(rec("skipped", "not_protected", "not_protected"), rna_dir)
    expect_true(skipped$show)
    expect_match(skipped$note, "were not clustered", fixed = TRUE)
    expect_identical(skipped$binary_heatmaps, character(0))

    # Completed without any figure on disk: nothing to show.
    completed <- rec("completed", NA_character_, "same")
    expect_false(rna_batch_clustering_view(completed, rna_dir)$show)

    # Completed with figures of the comparison only.
    root <- file.path(rna_dir, "Uncorrected_comparison", "Clustering")
    dir.create(file.path(root, "Binary_patterns"), recursive = TRUE)
    file.create(file.path(root, "Binary_patterns", "Heatmap_01.png"))
    dir.create(file.path(root, "Hierarchical"))
    file.create(file.path(root, "Hierarchical", "Hierarchical_DE_heatmap.png"))
    view <- rna_batch_clustering_view(completed, rna_dir)
    expect_true(view$show)
    expect_identical(basename(view$binary_heatmaps), "Heatmap_01.png")
    expect_identical(basename(view$hierarchical_heatmap), "Hierarchical_DE_heatmap.png")
    expect_true(is.na(view$partition_heatmap))
    expect_null(view$note)

    # The template discovers the view on its own and takes the headings from
    # the record of the correction.
    rmd <- file.path(root_dir, "R", "domain", "rnaseq", "report_template.Rmd")
    skip_if_not(file.exists(rmd), "report_template.Rmd not found")
    src <- readLines(rmd, warn = FALSE)
    discover <- find_rmd_chunk_lines(rmd, "clustering-discover-rna")
    discover <- paste(src[seq(discover[1], discover[2])], collapse = "\n")
    expect_match(discover, "rna_batch_clustering_view(bc_clust_record, rna_dir)", fixed = TRUE)
    expect_match(discover, "clust_tag_rna <- rna_clustering_title_tag(bc_record)", fixed = TRUE)
    expect_match(discover, "has_part_rna || has_binary_rna || bc_clust_show_rna", fixed = TRUE)
    expect_true(any(grepl("{r clustering-batch-corrected-rna, eval=bc_clust_show_rna,", src,
                          fixed = TRUE)))
    expect_true(any(grepl('clust_heading_rna("Partition", "Partition Clustering")', src,
                          fixed = TRUE)))
    expect_true(any(grepl('clust_heading_rna("Hierarchical", "Hierarchical Clustering")', src,
                          fixed = TRUE)))
    # Only the hierarchical step gives the Excel its clustering and z-score
    # columns, so the text claims corrected Excel z-scores only when it ran.
    expect_match(discover, "hier_ran_rna <- file.exists(hier_hm_rna)", fixed = TRUE)
    expect_equal(sum(grepl("hier_ran_rna", src, fixed = TRUE)), 3L)
})

# --- Target tracking ----------------------------------------------------------

test_that("the pipeline tracks the comparison clustering files and keeps the clustering object", {
    skip_if_not_installed("targets")
    withr::local_package("targets")
    formats <- vapply(pipe_rnaseq(), function(t) t$settings$format, character(1))
    names(formats) <- vapply(pipe_rnaseq(), function(t) t$settings$name, character(1))
    expect_identical(formats[["rna_clustering_batch_corr_files"]], "file")
    # The canonical clustering target is still an ordinary object target.
    expect_false(identical(formats[["rna_clustering_obj"]], "file"))
})

test_that("a deleted comparison-clustering file is rebuilt, and no correction tracks no files", {
    skip_if_not_installed("targets")
    skip_if_not_installed("pheatmap")
    sandbox <- withr::local_tempdir()
    withr::local_dir(sandbox)
    out_dir <- file.path(sandbox, "rna")
    input <- file.path(sandbox, "bc_clustering_input.rds")
    pre <- make_bc_pre()
    cfg <- bc_clustering_config()
    de_res <- suppressMessages(mod_rnaseq_de(pre, list(contrasts = pre$contrasts), cfg))
    args <- list(pre = pre, corrected = compute_rna_batch_correction(pre, cfg), de_res = de_res,
                 original = suppressMessages(mod_rnaseq_clustering(pre, de_res, cfg, out_dir)),
                 config = cfg)
    saveRDS(args, input)

    # The functions come from the session (helper.R sourced R/), as tar_make()
    # is run in this process.
    writeLines(c(
        "library(targets)",
        "list(",
        sprintf("  tar_target(input_file, %s, format = \"file\"),", deparse(input)),
        "  tar_target(x, readRDS(input_file)),",
        "  tar_target(",
        "    clustering_files,",
        "    mod_rnaseq_clustering_batch_corr(x$pre, x$corrected, x$de_res, x$original,",
        sprintf("                                     x$config, %s)$files,", deparse(out_dir)),
        "    format = \"file\"",
        "  )",
        ")"
    ), "_targets.R")
    make <- function() {
        suppressMessages(targets::tar_make(callr_function = NULL, reporter = "silent"))
    }
    outdated <- function() {
        suppressMessages(targets::tar_outdated(callr_function = NULL, reporter = "silent"))
    }

    make()
    files <- targets::tar_read(clustering_files)
    record <- file.path(out_dir, "Datasets", "clustering_batch_correction.tsv")
    expect_true(record %in% files)
    expect_true(any(startsWith(files, file.path(out_dir, "Uncorrected_comparison"))))
    expect_true(all(file.exists(files)))
    expect_length(outdated(), 0)

    # The record is what the report reads: losing it must rebuild the target.
    file.remove(record)
    expect_true("clustering_files" %in% outdated())
    make()
    expect_true(all(file.exists(files)))

    args$corrected <- list(ran = FALSE)
    saveRDS(args, input)
    make()
    expect_identical(targets::tar_read(clustering_files), character(0))
    expect_false(any(file.exists(files)))
})
