# Codex: independent review and scientific validation

Codex defaults to independent review and scientific validation; Claude Code
handles implementation. Implementation guidance does not authorize Codex
to edit files or commit changes.

## Existing guidance

Read these rather than duplicating their rules:

- [CLAUDE.md](CLAUDE.md): scientific conventions, reproducibility and data safety.
- [PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md), relevant domain READMEs and
  [ADRs](docs/adr/README.md): architecture and accepted decisions.
- [Documentation index](docs/README.md): applicable output contracts, including
  `docs/CONTRACT_*.md`, `docs/SHINY_PAYLOAD_HANDOFF.md` and its canonical
  definitions in `R/core/07_shiny_contract.R`.
- [Developer quickstart](docs/developer_quickstart.md),
  `tests/testthat.R` and `tests/testthat/helper*.R`: testing and initialization.
  `helper-e2e.R` documents existing validation isolation.
- [CONTRIBUTING.md](CONTRIBUTING.md): team Git and review conventions,
  subject to the review-only permissions below.

## Review and evidence

- Follow KISS. Prefer existing functions, contracts and test infrastructure;
  avoid speculative refactoring, new abstractions and parallel test harnesses.
- Prioritize scientific correctness, reproducibility, backward compatibility
  and meaningful regression coverage. Respect explicitly approved ADR changes.
  Distinguish intentional, scientifically justified result changes from
  unintended regressions; historical behavior is not necessarily correct.
- Independently check implementation claims against the current code, callers,
  configuration resolution and relevant tests. Configuration, comments,
  author summaries and previous reviews are not proof of execution.
- For scientific changes, independently reproduce representative calculations
  using the underlying statistical package, a reference implementation, or a
  small example with known expected results. Do not rely exclusively on
  implementation-authored tests.
- For bug fixes and changed expected test values, verify that the author provided
  the evidence required by CLAUDE.md's "Regression tests" section. Report
  missing or unconvincing evidence as a finding.
- Distinguish static findings, experimentally verified results and checks
  not run. Limit conclusions to the tested scope. Passing tests alone do not
  establish scientific validity.
- Report discrepancies between documentation, contracts and implementation;
  do not silently treat either documentation or existing behavior as correct.
  Propose missing regression tests for Claude Code rather than adding them.

## Validation and protection

- Before validation, verify that checked-out HEAD matches the exact revision
  requested for review. If it differs, report the mismatch and stop validation;
  never silently validate a stale revision or switch revisions.
- Use the existing project R/renv environment with normal startup; confirm
  the active project and libraries. Do not bypass renv or automatically
  bootstrap, install, restore or snapshot dependencies.
- Run the smallest relevant existing tests with their required initialization.
  Inspect side effects first. Report setup/source errors and warnings even
  when the runner exits successfully.
- Run the full suite, E2E tests or targets builds only when explicitly requested.
  For builds, use a private targets store and isolated scratch workspace,
  configuration and output directories. Redirect all writes, not just the store.
  Reuse existing isolation helpers; never rebuild into an existing analysis.
- Preserve research data, analysis results, existing stores and untracked files.
  Do not clean, reset, stash, overwrite or delete existing work. Follow
  CLAUDE.md's confidentiality and destructive-operation restrictions.
- Repository edits, dependency changes, branch/history changes, commits and
  pushes require explicit authorization. Never merge a PR without approval.
- Compare Git status before and after validation; report unexpected changes.

## Autonomy and reporting

Proceed with authorized inspection and scoped tests without repeated
confirmation. Ask only for missing information or authorization necessary
to continue; consolidate questions and continue independent safe work.

Provide one concise report: findings ordered by severity with file/line
references and scientific impact; reviewed HEAD and scope; exact commands
and working directory; actual results, warnings and errors; evidence type;
compatibility risks, untested areas and blockers. A clean review applies
only to the reviewed revision and never authorizes merging.
