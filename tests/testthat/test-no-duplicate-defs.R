# Guard against duplicate top-level function definitions anywhere in R/.
#
# R/ files are source()d into one environment in filename order (see helper.R
# / _targets.R), so a second top-level definition of the same name silently
# shadows the first -- a latent divergence hazard (see issues #137 and #142).
# This test fails loudly if any function name is defined more than once.

test_that("no function is defined more than once in R/", {
    root_dir <- normalizePath(if (dir.exists("R")) "." else "../..")
    r_dir <- file.path(root_dir, "R")
    skip_if_not(dir.exists(r_dir), "R/ directory not found")

    # Collect every top-level `name <- function(...)` and the file(s) it's in.
    # Parse-based (not regex) so commented-out or string occurrences don't
    # count, and operators such as `%||%` are caught like any other name.
    # recursive = TRUE to match production: _targets.R / helper.R source R/
    # recursively.
    r_files <- list.files(r_dir, pattern = "\\.[Rr]$", full.names = TRUE,
                          recursive = TRUE)
    defs <- list()
    for (f in r_files) {
        for (e in parse(f, keep.source = FALSE)) {
            if (is.call(e) && length(e) == 3L &&
                as.character(e[[1L]]) %in% c("<-", "=") &&
                is.name(e[[2L]]) &&
                is.call(e[[3L]]) &&
                identical(as.character(e[[3L]][[1L]]), "function")) {
                nm <- as.character(e[[2L]])
                # Relative paths: file names repeat across omics folders.
                defs[[nm]] <- c(defs[[nm]], sub(paste0(root_dir, "/"), "", f, fixed = TRUE))
            }
        }
    }

    dup <- defs[vapply(defs, length, integer(1L)) > 1L]

    detail <- paste(vapply(names(dup), function(nm) {
        sprintf("  %s: %s", nm, paste(dup[[nm]], collapse = ", "))
    }, character(1L)), collapse = "\n")

    expect(
        length(dup) == 0L,
        sprintf(paste0(
            "Duplicate top-level function definitions in R/ ",
            "(a later-sorted file silently shadows the earlier one):\n%s\n",
            "Keep a single definition per name."),
            detail)
    )
})
