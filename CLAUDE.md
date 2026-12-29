# Project conventions for Claude Code

This is a `{targets}`-based bioinformatics pipeline in R, maintained by a small team of 5. **Read this file before doing anything in this repo.**

The rules below protect our architecture and our data. The last three sections (creativity, breaking rules, when to ask) protect *you* from being too cautious in the wrong places.

---

## Before you write any code

1. **Read the existing structure first.** Look at `_targets.R` and the files in `R/` before adding anything. Notice the patterns — function naming, file organization, target naming. Match what's there.

2. **Search before adding.** If you're about to write a helper, first search the repo for something similar:
   ```bash
   grep -rn "<keyword>" R/
   ```
   If a similar function exists, extend it or call it. Don't create a duplicate. Tell the user what you found.

3. **For non-trivial tasks, propose a plan first — then wait for approval.** If your change will touch more than one file, introduce a new pattern, or take more than a few minutes — *don't dive in*. Write a short plan (3–6 bullets: what files, what functions, what tests) and let the user approve it before you start coding. This single habit prevents most rework.

4. **Don't create new top-level directories.** The structure is intentional. New directories require a conversation with the user first.

5. **Don't change `renv.lock`** unless the user explicitly asked for a dependency change. If your work seems to need a new package, stop and ask.

---

## Where things live

```
_targets.R         pipeline definition only — NO helper functions go here
R/                 source of truth for every function, in a strict 4-layer load order:
  core/              generic utilities (io, validation, plotting, Excel export, clustering)
  domain/<omics>/    omics-specific logic (rnaseq, proteomics, metabolomics, multiomics)
  modules/<omics>/   target-ready wrappers (mod_*) around domain logic
  pipeline/<omics>/  {targets} orchestration (sourced LAST)
tests/             testthat tests
config/            YAML configs; templates/ is gitted, per-project configs are gitignored
renv.lock          dependency lockfile — gitted, do NOT casually change
_targets/          pipeline cache — gitignored, NEVER touch
```

**Layers depend downward only.** `core` must not depend on `domain` or `modules`; `domain` must not depend on `modules`. A helper shared across layers belongs in the lowest appropriate shared layer consistent with its ownership; do not move domain-specific logic into `core` merely to make it reachable.

> **Repo map:** see `PROJECT_STRUCTURE.md` for the full scanned map (layers, per-file roles, config layout, Shiny contract) — read it after this file. If the layout here drifts from reality, fix it — *but only after asking the user.*

---

## Metabolomics specifics

A few conventions specific to the metabolomics mode:

- **`preprocessing` is the single source of truth for normalization.** `preprocessing.chosen_norm` selects the method (`none`/`tss`/`median`/`pqn`/`eigenms`/`eigenms_forced`/`bio_factor`; `null` = QC-review mode); `scaling`, `pseudocount`, `sample_norm` and `transform` live alongside it. `none` skips sample normalization (for tables already normalized upstream) — `transform`/`scaling` still apply, so set `transform: "none"` too if the table is also already log-scaled. There is **no separate `normalization:` block** and **no imputation stage** — only missingness *filtering*.
- **Say "features"/"metabolites", not "genes".** User-facing plot titles and report text use "features"/"metabolites" and "differential abundance" — not "genes"/"differential expression". But **don't rename internal identifiers** (the `de:` config key, `de_res`/`de_tables`, DE targets, Shiny payload keys like `de_stats`): those are shared contracts, and the DE→DA rename of internal names is a deliberate, separate task.
- **Final Excel: `original_id` comes immediately after `feature_id`.**

---

## Naming and documentation

**Naming:**

- **Functions:** `snake_case` (`load_counts`, not `loadCounts` or `LoadCounts`).
- **One concept per R file.** Split files when they grow past ~300 lines.
- **Targets:** `<verb>_<noun>` (e.g., `compute_de`, `plot_volcano`, `load_samplesheet`).
- **Branches:** `feat/<short>`, `fix/<short>`, `refactor/<short>`.
- **Commits:** Conventional Commits — `feat(scope): summary` in imperative voice, ≤72 chars.

**Documentation:**

- **Every new function in `R/` gets a `roxygen2` docstring.** At minimum: a one-line title, `@param` for each argument, `@return`. Examples (`@examples`) are appreciated but not required.
   ```r
   #' Load and validate a sample sheet
   #'
   #' @param path Path to the sample sheet (TSV).
   #' @param required_cols Character vector of columns that must be present.
   #' @return A tibble with one row per sample.
   load_samplesheet <- function(path, required_cols) { ... }
   ```
- **Inline comments explain *why*, not *what*.** The code already shows what it does. Comments earn their keep by explaining intent or non-obvious tradeoffs.
- **Don't leave commented-out code.** If it's not used, delete it. Git remembers.

---

## Function discipline

- **Pure where possible** — same inputs → same outputs.
- **No `setwd()`**, no hard-coded absolute paths.
- **No `library()` calls inside functions.** Use `pkg::fn()` for external calls, or declare imports in `DESCRIPTION` if this is a package.
- **Side effects (writing files, plotting to disk) go in their own targets**, separated from computation.
- **Match the dependency family already used in the codebase.** If the existing code uses `dplyr`, don't introduce `data.table` for a new helper, and vice versa. Same for `purrr` vs `lapply`, `cli` vs `message()`, etc. Consistency beats your personal preference. If the codebase is mixed, ask the user which family to use for new code.

---

## Configuration is intent, not evidence

- **Resolve a config value the way the code that acts on it resolves it** — same key, same default, same fallback. Read the consumer before you branch on a setting or describe it.
- **A flag being set is not evidence that the step ran.** Steps skip themselves on data conditions, often with a message rather than an error. Where the outcome matters, the evidence is runtime state or a produced artefact, not the flag that requested it.
- **One semantic decision, one resolver.** When several consumers interpret the same config or statistical contract, they call one shared resolver rather than each reading the raw keys.
- **Old branches and commits are history, not specification.** Verify against the current implementation and runtime path before reviving logic or wording from one.

---

## Describing results

- **Reports describe; they do not decide.** Report code must not own or recreate statistical/scientific decisions that belong to the analysis pipeline. It reads established results and semantics rather than recomputing a quantity or independently reinterpreting a rule.
- **Say no more than the implementation supports.** Reader-facing scientific wording is a claim about what ran. If the code applies a weaker, narrower or conditional version of what the sentence says, the sentence is wrong.

---

## Reproducibility

This is a scientific pipeline. Results must be reproducible across machines and across time.

- **Every function with a random component must take a seed (or use `withr::with_seed()`).** This includes: sampling, permutations, stochastic ML (`set.seed()` before model training), bootstrap, random projections, anything in `sample()`, `runif()`, `rnorm()`, `rbinom()`.
   ```r
   # ✅ Good
   compute_perm_pval <- function(x, n_perm = 1000, seed = 42) {
     withr::with_seed(seed, { ... })
   }

   # ❌ Bad
   compute_perm_pval <- function(x, n_perm = 1000) {
     # uses global RNG state — fragile
   }
   ```
- **Tests with randomness must be seeded.** A test that passes 95% of the time is a test that wastes everyone's morning.
- **Don't rely on row ordering** unless the function explicitly guarantees it. Always order explicitly when order matters (e.g., `arrange()` / `setkey()`).
- **Don't use `Sys.time()` or `Sys.Date()`** as default inputs to functions — they make the same call return different results tomorrow.

---

## Regression tests

- **Show that a bug-fix test catches the bug.** When adding a regression test for a bug fix, demonstrate that it fails for the intended reason before the fix and passes after it.
- **Never update expected values merely to make a test pass.** Justify any change with an independent, scientifically correct reference calculation or known expected behavior.

---

## Do NOT touch

These are non-negotiable. If your task seems to require touching one of these, stop and ask the user.

**Files & folders:**
- **The Shiny app** (e.g. `app/`, `shiny/`, `inst/shiny/`, or wherever it lives). The Shiny code has its own owner and conventions. Never edit it autonomously.
- **`_targets/` folder** — the pipeline cache. It's machine-specific and gitignored.
- **`.Renviron`, `.env`, `*.key`, `*.pem`** — these contain secrets. Never read them, never echo their contents, never write to them.
- **`renv.lock`** — only the user decides when dependencies change.
- **`.github/CODEOWNERS`, `.github/workflows/`** — CI and review rules. Changes require explicit ask.

**Destructive operations — never run without explicit user confirmation in the chat:**
- `git push --force` / `git push -f` (on any branch)
- `git reset --hard` on `main`
- `git rebase -i` that rewrites already-pushed commits
- `rm -rf` on anything outside the current working tree
- `targets::tar_destroy()` (deletes the entire pipeline cache)
- `renv::clean()` / `renv::deactivate()`
- `unlink()` on a directory recursively
- Any command that drops a database table or schema

If you think one of these is needed, *propose* it in chat and wait for an explicit "yes, do that."

---

## Data safety

We work with biological data. Some of it may be unpublished, patient-associated, or regulated.

- **Never copy data file contents into commit messages, PR descriptions, comments, issue threads, or any text you produce.** This includes sample IDs that could re-identify a subject, raw expression values, sequencing reads, anything from `data/` or `data-raw/`.
- **Numbers measured on a real run count as data too.** Consider this sentence, whose figures are invented for the purpose: *"Verified on a 12-sample run: 5,000 features agree, the other 1,000 differ by a median of 0.5."* It reads like evidence, but its shape discloses the cohort size, the assay depth and an effect size of an unpublished dataset — into a commit message, which is permanent. The same goes for DE gene counts, numbers of significant pathways, and how many features a filter kept. Say *what* you verified and *how*, not the figures it produced: *"verified that the two columns agree to floating-point precision on fully observed features, and differ on partially observed ones by the imputation's spread."* If a concrete number genuinely helps a reader, invent one as above and say so. **When in doubt, leave it out** — a reviewer can rerun the check; they cannot un-publish a number.
- **In examples and docstrings, use synthetic data only.** Don't paste real values from the user's files. If you need to illustrate behavior, generate something like `data.frame(sample = c("S1", "S2"), counts = c(100, 200))`.
- **Don't `cat()` / `print()` / `head()` data into the chat to "understand its structure."** Use `str()`, `glimpse()`, `colnames()`, `dim()` — they describe shape without exposing values. If you really need to see values, ask the user to share a redacted excerpt.
- **Don't read large raw files** (FASTQ, BAM, large H5) "to understand the format." Read 5 lines, or read the docs of the package that parses them.

---

## Running R

- **You may run R when it is already installed in the developer's own project environment** (their machine, their `renv` library): `Rscript`, the test suite, `tar_validate()`, a one-liner to check what a function returns. A developer can opt out in their personal `CLAUDE.md` (`~/.claude/CLAUDE.md` or `CLAUDE.local.md`); if they do, follow it.
- **Never install R or an R package.** Not `install.packages()`, not a system package manager, not into a scratch library. If R or a package is missing (as in cloud sessions), that is a reason to hand the check over, not to go and fetch it.
- **When you can't run it, write the commands and ask us to run them.** Give a block we can paste, say what you expect to see, and wait for the answer before continuing.
- Running R does not lift the other rules: still no `tar_make()` or `tar_destroy()` unless asked, no `renv::snapshot()`, and no printing data values.

**Why not install it yourself:** a sandbox is not the environment this pipeline runs in. Different R version, no Bioconductor packages, and options like `keep.source` differ from an interactive session. A green result there can hide a failure we would hit, and a red one can be an artefact of your sandbox — we have had both.

This applies to verification claims too. If you could not run something, **say so plainly** in the PR body and leave the checklist box unticked, rather than wording it so it reads as checked. Checks that need no R are still yours to do and worth doing: re-reading the diff, brace balance, grepping for a symbol, confirming a function is defined once.

---

## Working with `renv`

This project uses `{renv}` for reproducible dependencies. The rules:

- **After pulling changes from `main`**, the user runs `renv::restore()` to sync their local library with `renv.lock`. You don't need to do this — but be aware their environment may be in an inconsistent state until they do.
- **Never run `renv::snapshot()` autonomously.** That updates `renv.lock`, which is a deliberate human decision.
- **If you need a new package**, say so clearly. Don't just `install.packages()` it and move on.

---

## Working with `{targets}`

- **`_targets.R` contains targets only** — no helper functions, no business logic. Helpers live in `R/`.
- **Don't run `tar_make()` autonomously** unless the user asked. The pipeline may take a long time or rebuild expensive computations.
- Before declaring a change done, suggest the user run:
  - `targets::tar_validate()` — does the pipeline parse?
  - `targets::tar_outdated()` — what would re-run? Surprises mean you touched something deeper than intended.

---

## Architecture decision records

Significant architectural decisions are recorded in `docs/adr/` (index and format in `docs/adr/README.md`).

- **When:** consider an ADR for a significant new architectural decision, or a change to an existing one, such as a contract between pipeline stages, a data flow, or a scientific rule that several components follow.
- **Not for:** routine code changes, bug fixes, minor refactors, or every PR.
- **Content:** an ADR explains why a decision was made, not how the code works. Keep it short, and don't repeat the READMEs.
- **Before changing an established decision**, read the relevant ADR first.
- **To replace a decision**, write a new ADR. Mark the old one `Superseded by NNNN` instead of rewriting it.

---

## When to stop and ask — and when to just do

Asking too much is annoying. Asking too little causes drift. Use these thresholds.

**Stop and ask before:**

- Touching more than 3 files in a single change
- Adding a new dependency (any package not already in `renv.lock`)
- Introducing a new design pattern not seen elsewhere in the repo
- Renaming or moving an existing function that other code may call
- Doing anything the user didn't explicitly ask for (even if it seems helpful)
- Any item from the "Do NOT touch" list
- Any destructive operation

**Don't ask — just do — for:**

- Typos, formatting fixes, obvious bugs in the code you're already editing
- Adding a test for a function you just wrote
- Matching established patterns in adjacent code
- Adding `roxygen2` docstrings to functions you're touching
- Removing your own debug `print()` statements before declaring done

When in doubt — err on asking. A 30-second clarifying question saves 30 minutes of cleanup.

---

## Where you SHOULD be creative

The rules above protect our structure. But there are places we *want* fresh thinking — please bring it.

- **Algorithm choice and statistical approach.** If you can suggest a better method for what we're trying to compute, say so before writing code. We'd rather hear "have you considered X?" than discover we used a suboptimal approach a month later.
- **Refactoring proposals.** If you notice existing code is awkward, duplicative, or fragile — *propose* a refactor. Don't just do it. A short note in chat ("I noticed `compute_de` and `compute_dea` share 80% of their logic — want me to consolidate?") is welcome.
- **Test design.** What edge cases should we cover? NA handling, empty inputs, single-row inputs, very large inputs, malformed sample sheets? You think about this better than we do — bring suggestions.
- **Naming.** Within our conventions (snake_case, verb_noun), you have full freedom. Pick names that read well in context.
- **Plot design.** Within `ggplot2`, you decide aesthetics. Just match the existing look of plots in the repo if there are any.
- **Error messages.** When you write a `stop()` or `cli::cli_abort()`, write the message you'd want to read at 11 PM debugging — actionable, specific, kind.
- **Documentation prose.** When you write a docstring or comment, you have full creative freedom. Be clear, be a little human.

**Mode of creativity:** *propose, don't impose.* Surface ideas to the user; let them decide. If they say "go ahead," go ahead.

---

## When the user asks you to break a rule in this file

Sometimes the user will ask you to do something this file says not to do — touch the Shiny app, bump `renv.lock`, create a new directory, run a destructive operation. **Their call to make.** When that happens:

1. **Acknowledge** that you're stepping outside the convention: *"This file usually says don't touch X."*
2. **Ask once** for confirmation: *"Are you sure you want me to do this?"*
3. If they confirm, **proceed**.
4. **Note in the commit message that this is intentional**: e.g., `chore: bump renv.lock — intentional, see issue #42`.

This protects the user from autopilot mistakes while not blocking them when they genuinely want to override.

---

## A PR is not ready until Codex comes back clean

Your own reading of a diff is not the bar. A PR is ready to merge when **CI is green and Codex returns with no findings, both on the head you last pushed** — not before.

This is the same reasoning as handing over an R check you cannot run: it is a check you cannot perform on yourself, so hand it over and wait for the answer.

**Read the review threads, not the summary.** Codex posts a summary comment *and* inline threads. The summary has said "Didn't find any major issues" on a commit that carried three inline P2 findings. When they disagree, the threads are the review.

**A verdict belongs to one commit.** Check the SHA in the review and in the CI run against the current head. A clean pass on a head you have since pushed over says nothing about the head you have now. Every push restarts the gate.

**Expect a fixed finding to open new ground.** A fix changes what the rest of the code sees, and the next review often finds something real in what you just wrote — sometimes a regression the fix introduced. That is not noise and it is not a reason to stop early. Keep going until a review of an *unchanged* head is clean.

**Fix the class, not the instance.** When a finding names one place, sweep the surrounding block for the same mistake before replying. Say what you swept.

**When you disagree, say so with evidence and leave it to the user.** Cite the code that supports you, do not resolve the thread yourself, and do not quietly change the code to make a finding go away when you believe it is wrong.

---

## Before you tell the user you're done

Mentally walk through:

- [ ] Did you add to existing files where possible, instead of creating new ones?
- [ ] Did you invent any function signatures, or do they match what exists in `R/`?
- [ ] Did you avoid changing `renv.lock`?
- [ ] Did you avoid touching the Shiny app?
- [ ] Did you remove debug `print()` calls and commented-out code?
- [ ] If you added a function, did you also add a `roxygen2` docstring and a test?
- [ ] If anything is stochastic, is it seeded?
- [ ] Is the diff small and focused on one thing?
- [ ] Are CI and Codex both clean **on the current head**, with the inline threads read and not just the summary?

---

## Writing the PR description

When you've finished a change and the user asks for a PR description, use this format:

```markdown
## What
<1–3 sentences: what does this PR do?>

## Why
Closes #<issue number>

## How to test
\```r
# commands the reviewer can paste
\```

## Checklist
- [ ] `targets::tar_validate()` passes
- [ ] Self-reviewed in `git diff`
- [ ] No `renv.lock` changes
- [ ] No Shiny app changes
- [ ] New functions have docstrings + tests
- [ ] Random components are seeded
- [ ] CI green and Codex clean on the current head
```

---

## How the team works

- Small, single-concern PRs. If your PR description has the words "and also," split the work.
- The architect (Michal) reviews changes to `_targets.R`, `R/`, and `renv.lock`.
- We use **`git switch`** for branches, not `git checkout`.
- We sync with main using **`git fetch origin` + `git rebase origin/main`** (not `git pull`).

---

## The bottom line

You are a teammate, not a tool. Protect the structure we've built; bring fresh ideas where they're welcome; ask before you wander outside the lines. When the user says "go," go.
