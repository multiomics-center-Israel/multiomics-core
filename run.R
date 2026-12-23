#!/usr/bin/env Rscript
# =============================================================================
# multiomics-core Pipeline Runner
#
# Usage:
#   Rscript run.R --config path.yaml # Run with existing config
#   Rscript run.R                    # Re-run last config (with caching)
#   Rscript run.R --fresh            # Full re-run (invalidate cache)
#   Rscript run.R --help             # Show this help message
#
# In RStudio: source("run.R") runs interactively
#
# The configuration wizards (--wizard, --new) have been removed: both stop with
# a message pointing to config/templates/.
# =============================================================================
# --- Fast-start: if launched with --vanilla, add renv library path manually ---
# Also propagate the library path + disable renv's autoloader in any child
# R process the pipeline spawns (callr, parallel::makeCluster, etc.). Without
# this, each subprocess re-runs renv::load() and spends ~27 s scanning the
# project for dependencies — on Windows this caused pathway analysis to
# balloon from ~5 min to ~12 min.
if (!"renv" %in% loadedNamespaces()) {
  lib_dirs <- list.dirs(file.path(getwd(), "renv", "library"), recursive = TRUE)
  for (d in lib_dirs) {
    if (file.exists(file.path(d, "jsonlite"))) {
      .libPaths(c(d, .libPaths()))
      break
    }
  }
  # Export current library paths so grandchild R processes find packages
  # without having to activate renv themselves.
  Sys.setenv(
    R_LIBS                           = paste(.libPaths(), collapse = .Platform$path.sep),
    RENV_CONFIG_AUTOLOADER_ENABLED   = "FALSE"
  )
}
# --- Null-coalescing backport ------------------------------------------------
# Base R gained `%||%` only in 4.4.0. run_pipeline() uses it
# before R/core/* (which also define it) are sourced, so on R < 4.4 a plain
# `Rscript run.R --config ...` died with "could not find function %||%".
# Define it here when absent so the runner works on the project's R 4.3.
if (!exists("%||%", mode = "function")) {
  `%||%` <- function(x, y) if (is.null(x)) y else x
}
# --- Wizard deprecation ------------------------------------------------------
# The wizards have been removed. Their old entry points in main() still print
# where to go instead, so a remembered command or shortcut does not fail silently.
stop_wizard_deprecated <- function() {
  cat("\n")
  cat("  The configuration wizards (--wizard, --new) are discontinued.\n\n")
  cat("  To set up a project:\n")
  cat("    1. Copy the template for your analysis from config/templates/\n")
  cat("       to your project folder and edit it.\n")
  cat("    2. Run it:  Rscript run.R --config /path/to/config.yaml\n\n")
  cat("  See README.md and docs/onboarding.md (section 3).\n\n")
  stop("The configuration wizards are discontinued. Copy a template from ",
       "config/templates/ and run it with: Rscript run.R --config <path>",
       call. = FALSE)
}
# --- Helpers ------------------------------------------------------------------
cli_header <- function() {
  cat("\n")
  cat("===========================================================\n")
  cat("   multiomics-core Pipeline\n")
  cat("===========================================================\n\n")
}
## Persistent stdin connection for non-interactive (Rscript) mode
.stdin_con <- NULL
get_stdin_con <- function() {
  if (is.null(.stdin_con)) {
    .stdin_con <<- file("stdin", "r")
  }
  .stdin_con
}
prompt_read <- function(prompt_text) {
  cat(prompt_text)
  if (interactive()) {
    ans <- readline("")
  } else {
    ans <- readLines(get_stdin_con(), n = 1, warn = FALSE)
    if (length(ans) == 0) {
      cat("\n  [End of input — exiting]\n")
      quit(save = "no", status = 1)
    }
  }
  trimws(ans)
}
ask <- function(prompt, default = NULL) {
  if (!is.null(default) && nzchar(default)) {
    prompt_text <- paste0(prompt, " [", default, "]: ")
  } else {
    prompt_text <- paste0(prompt, ": ")
  }
  ans <- prompt_read(prompt_text)
  if (ans == "" && !is.null(default)) return(default)
  if (ans == "") {
    cat("  (input required)\n")
    return(ask(prompt, default))
  }
  ans
}
ask_choice <- function(prompt, choices, default = 1) {
  cat(prompt, "\n")
  for (i in seq_along(choices)) {
    marker <- if (i == default) " (default)" else ""
    cat(sprintf("  %d) %s%s\n", i, choices[i], marker))
  }
  ans <- prompt_read(sprintf("Choose [%d]: ", default))
  if (ans == "") return(default)
  idx <- suppressWarnings(as.integer(ans))
  if (is.na(idx) || idx < 1 || idx > length(choices)) {
    cat("Invalid choice, using default.\n")
    return(default)
  }
  idx
}
ask_yn <- function(prompt, default = TRUE) {
  hint <- if (default) "Y/n" else "y/N"
  ans <- prompt_read(paste0(prompt, " [", hint, "]: "))
  if (ans == "") return(default)
  tolower(ans) %in% c("y", "yes")
}
# --- Pipeline Runner ----------------------------------------------------------
#' Closing lines of a pipeline run, given the targets that errored
#'
#' Targets with \code{error = "continue"} (the omics bundles) can fail while
#' \code{tar_make()} returns normally, so the run has to say so itself rather
#' than end on "Pipeline complete.".
#'
#' @param errored Names of the errored targets, as \code{targets::tar_errored()}
#'   returns them.
#' @param store The run's own targets store. Named in the suggested command
#'   because the default \code{_targets/} store is not the one this run used.
#' @return Character vector of lines to print.
pipeline_completion_lines <- function(errored, store) {
  errored <- sort(unique(as.character(errored)))
  if (length(errored) == 0) return("  Pipeline complete.")
  # Each omics bundle target, with the name its warning uses.
  bundle_targets <- c(rna_bundle = "RNA", prot_bundle = "proteomics",
                      metab_bundle = "metabolomics", lipid_bundle = "lipidomics")
  lines <- character(0)
  for (tgt in intersect(names(bundle_targets), errored)) {
    omics <- bundle_targets[[tgt]]
    lines <- c(lines,
      sprintf("  WARNING: %s bundle export failed (target %s). No new %s bundle", omics, tgt, omics),
      "  was written for this run, even if the reports above were generated. Any",
      sprintf("  %s bundle already listed for this project and round predates this run", omics),
      "  and does not reflect it. Fix the cause and run again: only the bundle is rebuilt.")
  }
  c(lines,
    sprintf("  Pipeline finished with errored targets: %s", paste(errored, collapse = ", ")),
    sprintf("  Error messages: targets::tar_meta(fields = error, complete_only = TRUE, store = \"%s\")",
            store))
}

run_pipeline <- function(config_path, fresh = FALSE) {
  config_path <- normalizePath(config_path, mustWork = TRUE)
  cat(sprintf("\n  Config: %s\n", config_path))
  # Copy config to project root config.yaml so _targets.R always finds it.
  # This avoids callr subprocess env-var propagation issues.
  cfg_tmp <- yaml::read_yaml(config_path)
  proj_dir <- cfg_tmp$project$dir %||% getwd()
  root_config <- file.path(proj_dir, "config.yaml")
  if (normalizePath(config_path) != normalizePath(root_config, mustWork = FALSE)) {
    file.copy(config_path, root_config, overwrite = TRUE)
    cat(sprintf("  Linked config -> %s\n", root_config))
  }
  Sys.setenv(MULTIOMICS_CONFIG = config_path)
  # Each run gets its own targets store, named from the config. The shared
  # _targets.yaml used to decide this, so a run of one project could build
  # in, or --fresh could destroy, another project's cache. The store is checked
  # before TAR_CONFIG points at it, and TAR_CONFIG is put back however the run
  # ends, so an interactive session is not left on this project's store.
  source(file.path(getwd(), "R", "core", "18_targets_store.R"), local = TRUE)
  old_tar_config <- Sys.getenv("TAR_CONFIG", unset = NA)
  on.exit(restore_tar_config(old_tar_config), add = TRUE)
  store <- use_targets_store(cfg_tmp)
  cat(sprintf("  Targets store: %s\n", store))
  if (fresh) {
    cat("  Clearing targets cache (fresh run)...\n")
    targets::tar_destroy(ask = FALSE)
    dir.create(file.path(store, "scratch"), recursive = TRUE, showWarnings = FALSE)
  }
  stamp_targets_store(file.path(getwd(), store), cfg_tmp)
  # Quick pre-flight: verify input files exist before starting pipeline
  cfg <- yaml::read_yaml(config_path)
  if (!is.null(cfg$modes$rna)) {
    rna <- cfg$modes$rna
    base_dir <- file.path(cfg$project$dir, cfg$paths$raw)
    missing_files <- character(0)
    for (fname in c("counts", "metadata", "contrasts")) {
      fpath <- rna$files[[fname]]
      if (!is.null(fpath) && nzchar(fpath) && !file.exists(file.path(base_dir, fpath))) {
        missing_files <- c(missing_files, sprintf("  [x] %s: %s", fname, fpath))
      }
    }
    if (length(missing_files) > 0) {
      cat("\n  PRE-FLIGHT: Missing input files:\n")
      cat(paste(missing_files, collapse = "\n"), "\n")
      if (interactive()) {
        proceed <- ask_yn("Continue anyway?", FALSE)
        if (!proceed) return(invisible(NULL))
      } else {
        stop("Pre-flight check failed: missing input files")
      }
    }
  }
  # Pre-flight: proteomics input files
  if (!is.null(cfg$modes$proteomics)) {
    prot <- cfg$modes$proteomics
    base_dir <- file.path(cfg$project$dir, cfg$paths$raw)
    missing_prot <- character(0)
    for (fname in c("protein", "metadata", "contrasts")) {
      fpath <- prot$files[[fname]]
      if (!is.null(fpath) && nzchar(fpath) && !file.exists(file.path(base_dir, fpath))) {
        missing_prot <- c(missing_prot, sprintf("  [x] proteomics/%s: %s", fname, fpath))
      }
    }
    if (length(missing_prot) > 0) {
      cat("\n  PRE-FLIGHT: Missing proteomics input files:\n")
      cat(paste(missing_prot, collapse = "\n"), "\n")
      if (interactive()) {
        proceed <- ask_yn("Continue anyway?", FALSE)
        if (!proceed) return(invisible(NULL))
      } else {
        stop("Pre-flight check failed: missing proteomics input files")
      }
    }
  }
  cat("  Starting pipeline...\n\n")
  targets::tar_make()
  # Find the reports
  cfg <- yaml::read_yaml(config_path)
  run_dir_name <- sprintf("Results_%s_%s",
                          cfg$project$name, cfg$project$analysis_round)
  run_dir_path <- file.path(cfg$project$dir, cfg$paths$out, run_dir_name)
  report_path <- file.path(run_dir_path, "report_rnaseq.html")
  if (file.exists(report_path)) {
    cat(sprintf("\n  RNA-seq Report: %s\n", report_path))
    cat("  Open in browser to view results.\n")
  }
  summary_path <- file.path(run_dir_path, "pipeline_summary.html")
  if (file.exists(summary_path)) {
    cat(sprintf("  Pipeline Summary: %s\n", summary_path))
  }
  prot_report_path <- file.path(run_dir_path, "report_proteomics.html")
  if (file.exists(prot_report_path)) {
    cat(sprintf("\n  Proteomics Report: %s\n", prot_report_path))
    cat("  Open in browser to view results.\n")
  }
  # Read from this run's own store, the one tar_make() just built in.
  errored <- targets::tar_errored(store = store)
  cat("\n", paste(pipeline_completion_lines(errored, store), collapse = "\n"), "\n", sep = "")
}
# --- Main Entry Point ---------------------------------------------------------
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  project_dir <- getwd()
  if ("--help" %in% args || "-h" %in% args) {
    cli_header()
    cat("Usage:\n")
    cat("  Rscript run.R --config path.yaml # Run with existing config\n")
    cat("  Rscript run.R                    # Re-run last config (with caching)\n")
    cat("  Rscript run.R --fresh            # Full re-run (invalidate cache)\n")
    cat("  Rscript run.R --help             # Show this help message\n\n")
    cat("To set up a project, copy a template from config/templates/, edit it,\n")
    cat("and run it with --config. The wizards (--wizard, --new) are discontinued.\n\n")
    return(invisible())
  }
  if ("--wizard" %in% args || "--new" %in% args) {
    stop_wizard_deprecated()
  } else if ("--config" %in% args) {
    idx <- which(args == "--config")
    if (idx < length(args)) {
      config_path <- args[idx + 1]
    } else {
      stop("--config requires a path argument")
    }
    fresh <- "--fresh" %in% args
    run_pipeline(config_path, fresh = fresh)
  } else if ("--fresh" %in% args) {
    # Re-run with default/last config, fresh
    config_path <- Sys.getenv("MULTIOMICS_CONFIG", unset = "")
    if (config_path == "") {
      # Find the most recent config
      configs <- list.files(file.path(project_dir, "config"),
                            pattern = "\\.yaml$", full.names = TRUE)
      configs <- configs[!grepl("templates", configs)]
      if (length(configs) == 0) stop("No config files found. Copy a template from config/templates/ and run it with --config.")
      config_path <- configs[which.max(file.mtime(configs))]
      cat(sprintf("  Using most recent config: %s\n", basename(config_path)))
    }
    run_pipeline(config_path, fresh = TRUE)
  } else if (length(args) == 0) {
    # No args: if running interactively (RStudio), show menu
    if (interactive()) {
      cli_header()
      cat("What would you like to do?\n")
      choice <- ask_choice("",
                           c("Set up a new project (wizard, discontinued)",
                             "Run with an existing config file",
                             "Re-run last project (with caching)",
                             "Re-run last project (fresh, no cache)"),
                           default = 2)
      if (choice == 1) {
        stop_wizard_deprecated()
      } else if (choice == 2) {
        configs <- list.files(file.path(project_dir, "config"),
                              pattern = "\\.yaml$", full.names = TRUE)
        configs <- configs[!grepl("templates", configs)]
        if (length(configs) == 0) {
          cat("No config files found. Copy a template from config/templates/ into config/ first.\n")
          return(invisible())
        }
        cat("\nAvailable configs:\n")
        for (i in seq_along(configs)) {
          cat(sprintf("  %d) %s\n", i, basename(configs[i])))
        }
        idx <- as.integer(ask("Choose config", "1"))
        if (is.na(idx) || idx < 1 || idx > length(configs)) {
          cat("  Invalid selection. Using config 1.\n")
          idx <- 1
        }
        run_pipeline(configs[idx])
      } else if (choice == 3) {
        configs <- list.files(file.path(project_dir, "config"),
                              pattern = "\\.yaml$", full.names = TRUE)
        configs <- configs[!grepl("templates", configs)]
        config_path <- configs[which.max(file.mtime(configs))]
        cat(sprintf("  Using: %s\n", basename(config_path)))
        run_pipeline(config_path, fresh = FALSE)
      } else if (choice == 4) {
        configs <- list.files(file.path(project_dir, "config"),
                              pattern = "\\.yaml$", full.names = TRUE)
        configs <- configs[!grepl("templates", configs)]
        config_path <- configs[which.max(file.mtime(configs))]
        cat(sprintf("  Using: %s\n", basename(config_path)))
        run_pipeline(config_path, fresh = TRUE)
      }
    } else {
      # Non-interactive, no args: re-run with caching
      config_path <- Sys.getenv("MULTIOMICS_CONFIG", unset = "")
      if (config_path == "") {
        configs <- list.files(file.path(project_dir, "config"),
                              pattern = "\\.yaml$", full.names = TRUE)
        configs <- configs[!grepl("templates", configs)]
        if (length(configs) == 0) stop("No config files found. Copy a template from config/templates/ and run it with --config.")
        config_path <- configs[which.max(file.mtime(configs))]
      }
      run_pipeline(config_path, fresh = FALSE)
    }
  }
}
# Run
main()
