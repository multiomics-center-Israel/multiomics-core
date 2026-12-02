# Onboarding — multiomics-core

This guide takes you from a fresh clone to a finished pipeline run on the
synthetic example data that ships with the repo, and then to a run of your own.
It assumes you will mostly **run analyses**; if you will also change code, carry
on to [PROJECT_STRUCTURE.md](../PROJECT_STRUCTURE.md) and
[CONTRIBUTING.md](../CONTRIBUTING.md) afterwards.

Start with the [README](../README.md). Contributors can follow the [developer quickstart](developer_quickstart.md) after running an example.

------------------------------------------------------------------------

## 0. One rule before anything else: no real data in git

This repository is **public**. Input data, per-project configs and results
never go into it:

-   `data/*` is git-ignored, except the synthetic `data/example_*` sets and a
    few reference files.
-   `config/*.yaml` is git-ignored; only `config/templates/` is tracked.
-   `outputs/` and `_targets*` stores are git-ignored.

Keep project data and results **outside the repo**, in the folder you set as
`project.dir` (section 3). Never paste sample IDs, values or result counts from
a real project into commit messages, issues or pull requests.

------------------------------------------------------------------------

## 1. Get the code and the R environment

Choose one installation route:

- **Windows native wizard:** download/open [INSTALL_GUIDE.html](../INSTALL_GUIDE.html) locally in a browser. Then go to section 2.
- **Docker:** see [DOCKER.md](../DOCKER.md).
- **Manual setup (Windows/macOS/Linux):** install Git, R **4.5.1** (the lockfile version; [Windows archive](https://cran.r-project.org/bin/windows/base/old/4.5.1/)), and optionally RStudio. Bioconductor 3.22 is locked. On Windows install matching [Rtools 4.5](https://cran.r-project.org/bin/windows/Rtools/rtools45/rtools.html) and restart R/RStudio. On macOS/Linux, a compiler and system libraries (libxml2, curl, openssl) may be needed. Ensure pandoc is available for HTML reports (RStudio normally provides it).

In a terminal (Command Prompt, PowerShell, macOS Terminal or Linux shell), from the folder where you want to install the code:

```bash
git clone --branch main https://github.com/multiomics-center-Israel/multiomics-core.git
cd multiomics-core
```

Open `omics-core.Rproj` in RStudio (File → Open Project). Work from the repository root, where `_targets.R` lives. In the **R Console**:

```r
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
renv::restore()
renv::status()
getRversion()
BiocManager::version()
rmarkdown::pandoc_available()
```

Check the restore completed successfully and pandoc is available. The first restore can take substantial time. If Windows compilation fails, check `Sys.which("gcc")` and `Sys.which("make")` in R. Do not update dependencies or the lockfile merely to bypass a restore failure.

------------------------------------------------------------------------

## 2. First run: the bundled example data

The quickest way to see the whole pipeline work is the browser wizard, which can
load a synthetic example dataset for you.

From a terminal in the repo root:

``` bash
Rscript run.R --wizard
```

Your browser opens on the wizard (at `http://localhost:8080`, or the next free
port up to 8099). Then:

1.  Click **Load Example (Proteomics)**.
2.  Scroll down and click **Run Pipeline**.
3.  When the run finishes, click **Open Report** to see the HTML report.

The wizard saves the config it built under `config/` and writes results under
`outputs/` in the repo; both are git-ignored. That is fine for the example. Real
projects keep their data and results outside the repo (section 3).

> **Use only the proteomics example for now.**
> - **"Load Example (Metabolomics)"** is not the recommended first run: earlier wizard configs failed validation. The wizard has changed; a clean end-to-end example run must still be verified.
> - **"Load Example (Lipidomics)"** won't build the lipidomics analysis either:
>   lipidomics is in development, and its code is not currently wired into the
>   main `_targets.R` plan.

Other entry points of `run.R`: `Rscript run.R --help`.

------------------------------------------------------------------------

## 3. Your own project: the config file

Everything about an analysis — where the data is, which modes run, every
parameter — lives in **one YAML config file**. Starting a new project should
never require changing R code.

### 3.1 Start from a template

First prepare the [input tables](input_data.md).

| Mode | Template |
|---|---|
| RNA-seq | `config/templates/rna_config.yaml` |
| Proteomics | `config/templates/proteins_config.yaml` |
| Metabolomics | `config/templates/metabolomics_template.yaml` |
| Multi-omics integration | `config/templates/multiomics_config.yaml` (RNA-seq + proteomics) is a **reference, not runnable as shipped**: config validation fails on its proteomics block, which has no `multi_imputation` key, so the validator then requires `no_repetitions` and `min_no_passed`, which are also absent. Copy the `imputation` keys from `proteins_config.yaml` (or set `multi_imputation: false`) before running; this is the known gap, not necessarily the only one. If you add a metabolomics block, give it a concrete `chosen_norm` |
| Multi-omics from finished bundles (bundle mode) | No template yet. Start from the minimal example in [the multi-omics README](../R/domain/multiomics/README.md#two-input-routes): `modes.multiomics.bundles` names one bundle directory per omics, and the config must not contain single-omics modes. MOFA2 also needs [the MOFA2 setup](mofa2_setup.md) |
| Integration of finished DE tables | `config/templates/de_integration_config.yaml` |
| Lipidomics (in development, see above) | `config/templates/lipidomics_config.yaml` |

Copy the full template to an existing project directory outside the repo. From the R Console at the repository root:

```r
file.copy("config/templates/proteins_config.yaml",
          "C:/Projects/My_Project/config_A01.yaml")
```

Example project layout:

```text
My_Project/
  config_A01.yaml
  data/
    proteomics/
      protein_matrix.csv
      sample_map.csv
      metadata.csv
      contrasts.csv
  outputs/                           # generated
    Results_My_Project_A01/
      proteomics/
      execution_info/
    bundles/
      proteomics/
```

Set the corresponding keys in the copied template (excerpt, **not a complete config**):

```yaml
project:
  dir: "C:/Projects/My_Project"
  name: "My_Project"
  analysis_round: "A01"
paths:
  raw: "data"
  out: "outputs"
modes:
  proteomics:
    files:
      protein: "proteomics/protein_matrix.csv"
      sample_map: "proteomics/sample_map.csv"
      metadata: "proteomics/metadata.csv"
      contrasts: "proteomics/contrasts.csv"
```

Use your actual absolute project path (e.g. `/Users/analyst/My_Project` on macOS). Forward slashes work in quoted Windows YAML paths. Keep other template settings and review them for your design.

Templates mark project-specific fields with `REQUIRED` or `YOUR DATA`. Review metadata-dependent columns and scientific parameters too. The main project fields are:

-   `project.dir` — absolute path to the project folder, **outside the repo**
-   `project.name` and `project.analysis_round` (e.g. `A01`)
-   `paths.raw` and `paths.out` — folders *relative to* `project.dir` for the
    input data and the results
-   `params.seed` — the project seed. Most random steps derive their seed from it,
    but a few still use fixed seeds of their own
-   `modes.<mode>.files.*` — the input files, relative to `paths.raw`

### 3.2 Point the pipeline at your config (interactive RStudio only)

Skip this step if you use the recommended CLI in section 4: it sets the config path itself.

The pipeline reads the config path from the `MULTIOMICS_CONFIG` environment
variable. If it is not set, it uses `config.yaml` in the repo root.

In the R Console (do not overwrite an existing local environment file):

```r
if (!file.exists(".Renviron")) file.copy(".Renviron.example", ".Renviron")
file.edit(".Renviron")
```

Edit `.Renviron` so `MULTIOMICS_CONFIG` holds the **absolute** path of your
config, then restart R (`.Renviron` is read at start-up). `.Renviron` is
git-ignored, so everyone can point at their own config.

> `.Renviron.example` ships with a placeholder path. If you copy it, set the
> real path or delete that line, or `tar_make()` will fail looking for a file
> that does not exist.

------------------------------------------------------------------------

## 4. Running the pipeline

**Recommended for a new project:** from a terminal in the repo root:

```bash
Rscript run.R --config "C:/Projects/My_Project/config_A01.yaml"
```

Use your actual config path. The CLI selects a dedicated store; details below.

**Interactive alternative:** after setting `MULTIOMICS_CONFIG` and restarting R (section 3.2), check the config path from the R Console in the repo root:

``` r
cfg_path <- Sys.getenv("MULTIOMICS_CONFIG")
stopifnot(nzchar(cfg_path), file.exists(cfg_path))
library(targets)
tar_validate()  # plan validation, not a full input-data check
tar_make()
```

`tar_make()` builds the modes configured under `modes:` and, on later runs,
rebuilds only what your changes affect. Some exceptions:
- **Lipidomics** is not built (see section 2).
- **Multi-omics integration (legacy route)** runs only when at least two single-omics modes are
  configured as well. Metabolomics counts as an available layer only with a
  concrete `preprocessing.chosen_norm`: with `chosen_norm: null` (QC-review mode,
  the template default) it builds no preprocessed data or DE for integration.
- **When a `multiomics:` block is present (legacy route),** the single-omics modes skip their QC,
  reports and exports. They still build inputs, preprocessing, DE and some enrichment: RNA-seq and proteomics pathway enrichment, and metabolomics feature selection, enrichment and, when enabled, mummichog.
- **Bundle mode** (`modes.multiomics.bundles`) is the other route: it reads finished bundles from earlier single-omics runs, so the config holds no single-omics modes (the plan stops if it does). It runs MOFA2, DIABLO and SNF as separate targets, each recording `ok`, `skipped` or `failed` with a reason in `integration/<engine>/engine_status.csv`. It has no HTML report yet. See [the two routes](../R/domain/multiomics/README.md#two-input-routes) and, for MOFA2, [MOFA2 setup](mofa2_setup.md).

To build one mode, filter by target prefix:

``` r
tar_make(names = starts_with("prot_"))  # proteomics
tar_make(names = starts_with("rna_"))   # RNA-seq
tar_make(names = starts_with("met"))    # metabolomics (met_* and metab_*)
```

Useful while it runs, or after:

``` r
tar_visnetwork()        # the dependency graph
tar_progress()          # what has run, what is running
tar_read(prot_de_res)   # load one target's value into your session
```

These read the **default store** (`_targets/`).

The recommended CLI (`Rscript run.R --config path/to/config.yaml`) runs the same pipeline with three differences from a plain interactive `tar_make()`:
- **Pre-flight check:** it checks first that the RNA-seq and proteomics input
  files exist.
- **Separate store per project:** it keeps a separate `{targets}` store per
  project, named from `project.name` and `project.analysis_round` only. Two
  projects with the same name and round, even in different `project.dir`s,
  therefore resolve to the **same store**, and `--fresh` on one would clear the
  other's cache. Until that is fixed, give such projects a unique
  `project.targets_store` (a folder name starting with `_targets`, e.g.
  `_targets_myproject_a01_site2`). The run prints the store's path
  (`Targets store: _targets_…`). To inspect that run afterwards, pass it
  explicitly, e.g. `tar_read(prot_de_res, store = "_targets_…")`.
- **Config copy:** it copies your config to `<project.dir>/config.yaml`. When
  `project.dir` is the repo (as in the wizard example), that copy becomes the
  `config.yaml` fallback used whenever `MULTIOMICS_CONFIG` is unset.

> **Careful:** `tar_destroy()` and `Rscript run.R --fresh` delete the cache, and
> everything is recomputed on the next run, which can take a long time. Use them
> only when you mean it.

------------------------------------------------------------------------

## 5. Where the results are

Results are written to:

```
<project.dir>/<paths.out>/Results_<project.name>_<analysis_round>/<mode>/
```

Next to the mode folders, the pipeline also writes `execution_info/`. It holds
the config as used, its path, a timestamp, `sessionInfo()`, a copy of
`_targets.R` and, when git is available, the commit hash. Keep it with the
results, but treat it as a helpful record rather than proof of what ran:
- **It can be stale.** It is a cached target, so it is rebuilt only when its
  inputs (essentially the config) change. After a code-only change, its commit hash, timestamp and
  session info can still describe an earlier build.
- **It may be missing.** It is not built by every partial run, e.g.
  `tar_make(names = starts_with("prot_"))`.
- **A fresh run is reliable.** It is current after the first run in a new store,
  or after `Rscript run.R --fresh`; the wizard always runs fresh.

To share results, zip the relevant `Results_*` folder.

------------------------------------------------------------------------

### Check that the run finished

- Check the log for errors, then the expected report and result tables. Existing files alone do not prove the current run succeeded.
- Inspect target errors in R using the actual store path printed by the CLI: `targets::tar_meta(fields = error, complete_only = TRUE, store = "_targets_…")`. For an ordinary interactive run, use its actual store (usually `_targets`).
- Review QC, sample counts, contrasts and normalization before interpreting results. With metabolomics `chosen_norm: null`, downstream DE is not expected.
- On failure, keep the log, identify the first error, check the config, paths and column names, and retry in the same store after fixing the cause. Do not start by deleting the cache. Share only sanitized error messages with the team.

### Omics bundles

Full single-omics runs define `rna_bundle`, `prot_bundle` and `metab_bundle` targets that package scientific objects (preprocessing, DE and enrichment as available) for later integration. Bundles live at `<project.dir>/<paths.out>/bundles/<omics>/<bundle_id>/`, next to the results directories. Preserve the entire folder, including its manifest, checksums and RDS parts. Bundles are immutable, with provenance captured at write time.

Bundle and report completion are independent. A bundle export failure can leave a valid report but no new bundle; an existing bundle may predate the current run. Check the CLI warning and target errors, fix the cause, then rerun with the same config/store to retry the failed target. To integrate bundles, select them by path in a separate bundle-mode config ([the two routes](../R/domain/multiomics/README.md#two-input-routes)); a bundle is never picked up automatically. See [bundle implementation](../R/core/20_omics_bundle.R).

## 6. Running steps by hand (debugging)

To step through part of the pipeline in your session, load the functions in the
same order `_targets.R` does:

``` r
for (layer in c("core", "services", "domain", "modules")) {
  files <- sort(list.files(file.path("R", layer), pattern = "\\.R$",
                           full.names = TRUE, recursive = TRUE))
  invisible(lapply(files, source))
}

config <- validate_config(load_config(Sys.getenv("MULTIOMICS_CONFIG", "config.yaml")))

prot_inputs <- load_proteomics_inputs(config)
prot_pre    <- preprocess_proteomics(prot_inputs, config)
```

For anything that is a chain of targets rather than a single function, run
`tar_make()` once and read the intermediate result with `tar_read()`, e.g.
`tar_read(metab_pre)` for metabolomics preprocessing.

------------------------------------------------------------------------

## 7. Reproducing a previous run

1.  Find the commit the run used. `execution_info/git_commit.txt` records it,
    but check its date against `timestamp.txt` and your git history: it can be
    stale (section 5).
2.  Check out that commit and run `renv::restore()` with its `renv.lock`.
3.  Use the config from `execution_info/config_used.yaml`, including its
    `params.seed`.

Even then, some output can differ in small ways. For example, mummichog is
seeded from `params.seed`, so its p-values reproduce, but the order of tied rows
and of the IDs within an overlap cell can vary (see
[docs/mummichog.md](mummichog.md)).

------------------------------------------------------------------------

## 8. Optional AI commentary

AI commentary is not needed for a pipeline run. Enable it only if the project's data-sharing requirements permit the selected backend; do not commit credentials or transmit confidential project inputs without authorization.

### Acknowledgments

-   AI-powered figure commentary uses scientific domain knowledge templates informed by [K-Dense AI claude-scientific-skills](https://github.com/K-Dense-AI/claude-scientific-skills) (MIT License). To enable AI commentary, clone their repository into the project root and configure credentials for your chosen backend (see below).
-   Commentary generation is powered by [Claude](https://www.anthropic.com/) (Anthropic) or [GPT-4o](https://openai.com/) (OpenAI).

### AI commentary setup (optional)

Each backend has its own prerequisite. No credentials are stored in or shared via this repository.

-   `claude-code` (default): the [`claude` CLI](https://claude.ai/claude-code) must be installed, on your `PATH`, and authenticated (e.g. via `claude login`). The pipeline only checks that the CLI is on `PATH` — authentication is handled by the CLI itself.
-   `claude`: set `ANTHROPIC_API_KEY="your-key-here"` in your environment (or `.Renviron`).
-   `openai`: set `OPENAI_API_KEY="your-key-here"` in your environment (or `.Renviron`).

Enable in your config YAML:

```yaml
commentary:
  enabled: true
  backend: "claude-code"   # "claude-code" (default) | "claude" | "openai"
  claude_code_model: "sonnet"
  max_tokens: 1500
  max_retries: 2
```

If the configured backend's prerequisite is missing at runtime (`claude` CLI not on `PATH`, `ANTHROPIC_API_KEY` unset, or `OPENAI_API_KEY` unset), the pipeline emits a warning and silently falls back to data-driven commentary (no AI, no cost). Check the run log for a `Falling back to data-driven commentary` message to verify the backend you configured actually engaged.

------------------------------------------------------------------------

## Where next

-   **[PROJECT_STRUCTURE.md](../PROJECT_STRUCTURE.md)** — how the code is
    organised, if you want to understand what you just ran.
-   **[CONTRIBUTING.md](../CONTRIBUTING.md)** — before you change any code.
-   **[docs index](README.md)** — contracts, the Shiny payload, mummichog,
    Docker.
-   **[MOFA2 setup](mofa2_setup.md)** — the one-time Python setup MOFA2 needs
    in multi-omics bundle mode.
