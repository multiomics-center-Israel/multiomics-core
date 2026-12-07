library(targets)

# ------------------------------------------------------------------------------
# Point reticulate at the active conda env's Python so MOFA2 (mofapy2) trains
# instead of silently failing. `conda activate <env>` sets CONDA_PREFIX (the
# documented workflow). We deliberately do NOT derive the env from R.home(): on
# this setup an env's bin/Rscript can run another env's R, so R.home() may point
# at the wrong Python. If CONDA_PREFIX is unset (e.g. running <env>/bin/Rscript
# directly without activating), set RETICULATE_PYTHON yourself. Never override an
# explicit RETICULATE_PYTHON.
# ------------------------------------------------------------------------------
if (!nzchar(Sys.getenv("RETICULATE_PYTHON"))) {
  .prefix <- Sys.getenv("CONDA_PREFIX", unset = "")
  if (nzchar(.prefix)) {
    .py <- file.path(.prefix, "bin", "python")
    if (file.exists(.py)) Sys.setenv(RETICULATE_PYTHON = .py)
    rm(.py)
  }
  rm(.prefix)
}

# ------------------------------------------------------------------------------
# Source R files in a strict dependency order:
# 1) core     – generic utilities, no domain knowledge
# 2) services – external-facing helpers (AI commentary, etc.)
# 3) domain   – omics-specific logic (proteomics / rnaseq)
# 4) modules  – target-ready wrappers (qc, de, clustering, etc.)
# 5) pipeline – targets orchestration only
# ------------------------------------------------------------------------------

core_files <- sort(list.files(
  "R/core",
  pattern = "\\.R$",
  full.names = TRUE,
  recursive = TRUE
))

service_files <- sort(list.files(
  "R/services",
  pattern = "\\.R$",
  full.names = TRUE,
  recursive = TRUE
))

domain_files <- sort(list.files(
  "R/domain",
  pattern = "\\.R$",
  full.names = TRUE,
  recursive = TRUE
))

module_files <- sort(list.files(
  "R/modules",
  pattern = "\\.R$",
  full.names = TRUE,
  recursive = TRUE
))

# Source core -> services -> domain -> modules
invisible(lapply(c(core_files, service_files, domain_files, module_files), tar_source))

# Source pipelines LAST (they depend on everything above)
pipeline_files <- sort(list.files(
  "R/pipeline",
  pattern = "\\.R$",
  full.names = TRUE,
  recursive = TRUE
))

invisible(lapply(pipeline_files, tar_source))

# ------------------------------------------------------------------------------
# Global targets options
# ------------------------------------------------------------------------------

required_pkgs <- c(
  "limma", "dplyr", "yaml", "pheatmap", "cluster", "ggplot2",
  "openxlsx", "readr", "readxl", "tidyr", "tibble",
  "edgeR", "DESeq2", "SummarizedExperiment",
  "impute"   # Bioconductor: KNN imputation for metabolomics MAR features
)
# Only require packages that are actually installed (allows running a
# subset of pipelines when some omics-specific packages are absent).
available_pkgs <- required_pkgs[vapply(required_pkgs, requireNamespace,
                                       logical(1), quietly = TRUE)]

tar_option_set(packages = available_pkgs)

# Resolve config path once at plan-definition time so the literal path is
# baked into the target command.  This ensures {targets} detects a change
# when MULTIOMICS_CONFIG points to a different file between runs.
config_path <- Sys.getenv("MULTIOMICS_CONFIG", unset = "")
if (!nzchar(config_path)) config_path <- file.path(getwd(), "config.yaml")
config_path <- normalizePath(config_path, mustWork = TRUE)

# ------------------------------------------------------------------------------
# Targets definition
# ------------------------------------------------------------------------------

list(
  # Configuration file (tracked as a file dependency)
  # Override with: Sys.setenv(MULTIOMICS_CONFIG = "/path/to/config.yaml")
  tar_target(
    config_file,
    !!config_path,
    format = "file"
  ),
  
  # Load and validate configuration. validate_config() applies defaults (e.g.
  # multiomics integration methods) and returns the updated config, so all
  # downstream targets that depend on `config` receive the defaulted values.
  tar_target(
    config,
    assign_group_colors(validate_config(load_config(config_file)))
  ),

  # Resolve run output directory
  tar_target(
    run_dir,
    get_run_out_dir(config)
  ),

  # Write execution metadata (run info, config snapshot, etc.)
  tar_target(
    execution_info_files,
    write_execution_info(
      config       = config,
      run_dir      = run_dir,
      config_path  = config_file,
      targets_file = "_targets.R"
    ),
    format = "file"
  ),

  # Copy the run's input files (data + sample metadata) into <run_dir>/input_used/
  # with checksums.tsv. Runs every time (cue "always") so the copy always matches
  # what this run read, even if a data file changed while the config did not.
  # Nothing depends on it, so it never triggers other targets.
  tar_target(
    input_snapshot_files,
    snapshot_input_files(config = config, run_dir = run_dir),
    format = "file",
    cue = tar_cue(mode = "always")
  ),

  # Mode-specific pipelines — only included when the mode is present in config.
  # Read config at plan-definition time so {targets} can detect mode changes.
  {
    cfg_path <- Sys.getenv("MULTIOMICS_CONFIG", unset = "")
    if (cfg_path == "") cfg_path <- file.path(getwd(), "config.yaml")
    cfg_raw <- yaml::read_yaml(cfg_path)
    mode_targets <- list()

    # Bundle mode: multiomics reads explicitly selected omics bundles written by
    # earlier single-omics runs, not this run's single-omics targets. The two
    # input routes are not mixed, so no single-omics mode may be configured --
    # which also leaves every branch below without targets to add.
    if (!is.null(cfg_raw$modes$multiomics$bundles)) {
      single <- intersect(c("rna", "proteomics", "metabolomics"), names(cfg_raw$modes))
      if (length(single) > 0) {
        stop("modes.multiomics.bundles reads finished bundles, so it cannot be combined ",
             "with single-omics modes (found: ", paste(single, collapse = ", "), "). ",
             "Remove them, or remove 'bundles' to use the legacy input route.",
             call. = FALSE)
      }
      mode_targets <- c(mode_targets, pipe_multiomics_bundle_inputs())
    }

    # Single-omics pipelines — when multiomics is active, only run core
    # targets (load + preprocess + DE) needed by the integration pipeline;
    # skip all single-omics outputs (QC, reports, exports, etc.)
    has_multiomics <- !is.null(cfg_raw$modes$multiomics)
    if (!is.null(cfg_raw$modes$rna))          mode_targets <- c(mode_targets, pipe_rnaseq(skip_outputs = has_multiomics))
    if (!is.null(cfg_raw$modes$proteomics))   mode_targets <- c(mode_targets, pipe_proteomics(skip_outputs = has_multiomics))
    
    if (!is.null(cfg_raw$modes$metabolomics)) {
      met_chosen <- cfg_raw$modes$metabolomics$preprocessing$chosen_norm
      met_mcg    <- isTRUE(cfg_raw$modes$metabolomics$enrichment$mummichog$enabled)
      # Checked while the plan is built, so a config asking for the removed
      # python engine stops before any target runs. A disabled config is not
      # checked: it runs no engine.
      mmc_check_engine(cfg_raw)
      # Fingerprint the enrichment reference files now, so that an edited or
      # newly present GMT / mapping file changes the plan and reruns its readers.
      met_refs   <- metab_reference_fingerprints(cfg_raw)
      mode_targets <- c(mode_targets, pipe_metabolomics(chosen_norm = met_chosen, skip_outputs = has_multiomics, mummichog_enabled = met_mcg, reference_files = met_refs))
    }
    
    

    # Multi-omics integration pipeline (runs AFTER single-omics pipelines)
    # Only enabled if ≥2 omics modes are present AND multiomics mode is configured
    n_omics <- sum(!is.null(cfg_raw$modes$rna),
                   !is.null(cfg_raw$modes$proteomics),
                   !is.null(cfg_raw$modes$metabolomics))

    if (n_omics >= 2 && !is.null(cfg_raw$modes$multiomics)) {
      mode_targets <- c(mode_targets, pipe_multiomics())

    }

    # DE-table integration: runs from finished DE tables alone, so it needs no
    # single-omics mode and does not count towards n_omics.
    if (!is.null(cfg_raw$modes$de_integration)) {
      mode_targets <- c(mode_targets, pipe_de_integration())
    }
    if (!is.null(cfg_raw$modes$lipidomics))  mode_targets <- c(mode_targets,
        pipe_lipidomics(qc_only = isTRUE(cfg_raw$modes$lipidomics$qc_only)))
   

    mode_targets
  }
)
