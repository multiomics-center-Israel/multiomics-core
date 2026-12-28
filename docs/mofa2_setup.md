# MOFA2 setup (multi-omics bundle mode)

MOFA2 is one of the three multi-omics integration engines. Its training runs in
**Python** (the `mofapy2` package), called from R through `reticulate`. This
page sets that up once per computer. **DIABLO and SNF need no Python**; skip
this page if you don't use MOFA2.

> **Which mode is this for?** Multi-omics has two input routes:
> - **Bundle mode:** the config has `modes.multiomics.bundles`, and integration
>   reads finished single-omics bundles. This page applies here. Bundle mode
>   never installs Python and never falls back to other Python setups.
> - **Legacy mode:** the config has a `multiomics` block plus single-omics modes
>   in the same file. It runs MOFA2 the old way, and may try basilisk if
>   reticulate fails.
>
> See [the multi-omics README](../R/domain/multiomics/README.md#two-input-routes).

## 1. R packages

`renv::restore()` ([onboarding, section 1](onboarding.md#1-get-the-code-and-the-r-environment))
already installs `MOFA2` and `reticulate` at the locked versions. Check in R:

```r
packageVersion("MOFA2")       # 1.20.2
packageVersion("reticulate")  # 1.44.1
```

## 2. Install Python 3.12

You need **Python 3.12**. A separate copy just for MOFA2 is fine.

- **Windows:** install the 64-bit "Windows installer" for the latest 3.12.x
  release from [python.org](https://www.python.org/downloads/windows/). Keep the
  default option that installs the **py launcher**. Check in PowerShell:
  ```powershell
  py -3.12 --version
  ```
  If typing `python` opens the Microsoft Store, ignore it and use `py -3.12`.
- **macOS:** install the "macOS 64-bit universal2 installer" for the latest
  3.12.x release from [python.org](https://www.python.org/downloads/macos/)
  (or `brew install python@3.12` if you use Homebrew). Check in Terminal:
  ```sh
  python3.12 --version
  ```

## 3. Create a virtual environment and install mofapy2

A *virtual environment* is a folder holding a private copy of Python and its
packages, so MOFA2's packages can't clash with anything else on your computer.
We use `~/.venvs/mofa`, but any folder works.

**Windows (PowerShell):**
```powershell
py -3.12 -m venv "$env:USERPROFILE\.venvs\mofa"
& "$env:USERPROFILE\.venvs\mofa\Scripts\python.exe" -m pip install "mofapy2==0.7.5"
& "$env:USERPROFILE\.venvs\mofa\Scripts\python.exe" -c "import importlib.metadata as m; print(m.version('mofapy2'))"
```

**macOS (Terminal):**
```sh
python3.12 -m venv ~/.venvs/mofa
~/.venvs/mofa/bin/python -m pip install "mofapy2==0.7.5"
~/.venvs/mofa/bin/python -c "import importlib.metadata as m; print(m.version('mofapy2'))"
```

The last command should print `0.7.5`. Use **mofapy2 0.7.5**: version 0.7.3
fails when saving the trained model, and the pipeline refuses anything older
than 0.7.5. You don't need uv or conda.

## 4. Tell R which Python to use: `RETICULATE_PYTHON`

The pipeline uses only the Python named in `RETICULATE_PYTHON`. Put it in your
`.Renviron`, a file R reads when it starts.

R reads **only one** `.Renviron`:
- If the repository root has one (for example the one holding
  `MULTIOMICS_CONFIG`, [onboarding 3.2](onboarding.md#32-point-the-pipeline-at-your-config-interactive-rstudio-only)),
  add the line **there**.
- Otherwise, add it to your user-level file.

From the R Console at the repository root:

```r
if (file.exists(".Renviron")) file.edit(".Renviron") else file.edit(file.path(Sys.getenv("HOME"), ".Renviron"))
```

Add one line, using your own path with **forward slashes**, then save:

```
RETICULATE_PYTHON=C:/Users/<you>/.venvs/mofa/Scripts/python.exe   # Windows
RETICULATE_PYTHON=/Users/<you>/.venvs/mofa/bin/python              # macOS
```

**Restart R** (Session → Restart R in RStudio). The pipeline never edits this
file for you. `RETICULATE_PYTHON_ENV` also works instead of `RETICULATE_PYTHON`, but only with the venv folder's **full path** (for example `C:/Users/<you>/.venvs/mofa`). An environment *name* such as `mofa` is not supported and makes MOFA2 report a missing path.

## 5. Check before running the pipeline

In a fresh R session at the repository root:

```r
Sys.getenv("RETICULATE_PYTHON")                  # your path, not ""
file.exists(Sys.getenv("RETICULATE_PYTHON"))     # TRUE
source("R/domain/multiomics/04c_engine_inputs.R")
mofa_backend(function(p) requireNamespace(p, quietly = TRUE))
```

The setup is ready when `$problem` is `NULL` and `$description` reads
`Python 3.12.x, mofapy2 0.7.5 via reticulate`. Otherwise `$problem` names what
is missing (next section). This check starts the configured Python; restart R
before running the pipeline in the same session if you changed anything.

Optional end-to-end check: train MOFA2 on synthetic data, then save and reload
the model:

```r
Sys.setenv(RUN_MOFA_TESTS = "1")
testthat::test_file("tests/testthat/test-multiomics-engine-targets.R")
```

## 6. What happens when something is missing

MOFA2 never stops the other engines, and the pipeline never installs or
downloads Python. Each run records what happened in
`<project.dir>/<paths.out>/Results_<project.name>_<analysis_round>/multiomics/integration/mofa/engine_status.csv`
(columns `status` and `reason`):

| Situation | MOFA2 status | Reason shown |
|---|---|---|
| MOFA2 not listed in `integration.methods` | `skipped` | not requested in integration$methods |
| `RETICULATE_PYTHON` not set | `skipped`* | no Python configured for MOFA2: set RETICULATE_PYTHON … |
| Path in `RETICULATE_PYTHON` wrong | `skipped`* | RETICULATE_PYTHON points to a path that does not exist |
| mofapy2 missing, or older than 0.7.5 | `skipped`* | mofapy2 is not installed … / mofapy2 0.7.3 found; >= 0.7.5 required … |
| R package MOFA2 or reticulate missing | `skipped`* | package 'MOFA2' (or 'reticulate') is not installed |

\* **`failed` instead of `skipped`** when `integration.methods` lists MOFA2
explicitly. The run then ends with "Pipeline finished with errored targets",
and MOFA2 is retried on the next run once the setup is fixed. When `methods` is
left out, all three engines are tried, and a MOFA2 that can't run is skipped.

DIABLO and SNF are unaffected either way. Per-engine status files are the
authoritative record. Never treat a run with errored targets as a completed
integration.

## Troubleshooting

- **reticulate complains about Anaconda or another Python:** set
  `RETICULATE_PYTHON` as in step 4 and restart R. The explicit setting wins.
- **`reticulate::py_require()`:** it builds a temporary Python environment by
  downloading uv, Python and packages. It's fine for a quick interactive try,
  but it doesn't enable MOFA2 in pipeline runs; those always need step 4.
