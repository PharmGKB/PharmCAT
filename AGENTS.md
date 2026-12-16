# AGENTS.md

This repository contains PharmCAT, a Java-based pharmacogenomics tool with a Python preprocessor and a small Node/Yarn
release/docs toolchain.

## Scope and intent

- Keep changes narrowly scoped to the user’s request.
- Prefer minimal edits that preserve existing behavior outside the requested area.
- Do not update generated data, examples, release metadata, or packaged artifacts unless the task explicitly requires it.

## Repository layout

- `src/`: main Java application code and resources.
- `preprocessor/`: Python-based preprocessing scripts and support files.
- `site/`: documentation site content.
- `bin/`: packaged entrypoint scripts.
- `dockstore/`: pipeline packaging assets.
- `.github/workflows/`: CI and release workflows.

## Toolchain

- Java 17 is the baseline runtime and compile target.
- Gradle is the primary build/test entrypoint via `gradlew.bat` on Windows and `./gradlew` on Unix.
- Node `> 24` with Yarn 4 is used for release automation and docs deployment tasks, not the main application build.
- Python is used under `preprocessor/`, but Python package changes should stay isolated to that area unless explicitly
  requested.

## Common commands

From the repository root:

- Build/test Java code:
  - `gradlew.bat test`
  - `gradlew.bat shadowJar`
- Test Python preprocessor:
  - `make test-preprocessor`

Prefer the smallest command that validates the change.

## Files that are commonly generated or release-managed

Be deliberate when editing these. Only change them when the task explicitly calls for it.

- `CHANGELOG.md`
- `site/_config.yml`
- `bin/setup.sh`
- `preprocessor/pcat/common.py`
- `dockstore/pipeline/README.md`
- `dockstore/pipeline/PharmCAT_Pipeline.wdl`

`package.json` drives semantic-release configuration for the files above.
 
Never modify these files: 
- top-level `pharmcat_positions.*` and `pharmcat_regions.bed`


## Editing guidance

- Follow `.editorconfig`: spaces by default, 2-space indentation, 4 spaces for Python, tabs in `Makefile`.
- Preserve existing naming and structure conventions in touched files.
- Do not introduce unrelated formatting churn.
- For Java changes, keep compatibility with the current Gradle/JDK 17 setup unless the task explicitly changes toolchain
  requirements.

## Validation guidance

- For Java logic changes, prefer targeted Gradle tests first.
- For preprocessor-only changes, validate the smallest relevant command or test path in `preprocessor/`.
- For docs-only changes, avoid runtime-heavy validation unless the task depends on generated docs output.
- If a task touches release or packaging behavior, note clearly which outputs are expected to change.

## Cautions

- This is a biomedical/pharmacogenomics project. Treat behavioral changes as high sensitivity; avoid silent logic
  changes without corresponding validation.
- Some workflows update generated examples, caches, and reference assets. Do not run them casually in the course of
  unrelated work.
- The `Makefile` includes commands that clean and regenerate test data/results. Use those only when the task requires
  that workflow.

## Other documents

`.agents/docs/` holds guidance for agents, not for users or contributors (that is `site/`, the published site).

**Read `.agents/docs/tooling-traps.md` before anything else in a session.** It lists silent failures of commands used
in almost every task (`rg` skipping `.agents/`, exit statuses lost through a pipe). Claude Code loads it automatically
through `CLAUDE.md`; other agents have to open it.

A trap earns an entry in these docs only if it produced a *silent* wrong result (a wrong answer that looked right) and
has no cheap fix in code. A loud failure teaches itself. A trap with a cheap fix in code (a guard clause, a check in
the build, a test) should become that fix, and its doc entry should then go. Store knowledge as the current state, not
as a changelog, and don't repeat a rule that another doc already holds; point to it.

- Read `.agents/docs/testing.md` before running a full suite or writing or changing a test, Java or preprocessor — how
  to read a run's result, the `TestVcfBuilder` trap, and how to avoid testing the wrong copy of `pcat`.
- Read `.agents/docs/preprocessor.md` before running the preprocessor from the repo or changing how it joins records —
  without the right flags it downloads the reference genome into `preprocessor/`, and it consumes its input file.
- Read `.agents/docs/manual-verification.md` before checking behavior with a real PharmCAT run on a hand-made VCF.
- Read `.agents/docs/performance.md` before changing the matcher's matching path or per-record/per-sample preprocessor
  work, or measuring either.
- Read `.agents/docs/repo-hygiene.md` before running a `make` target, staging, committing, rewriting history, or
  writing a commit message that references a GitHub issue.
- Read `.agents/docs/codebase-notes.md` before changing a model class in `definition.model`, `haplotype` or
  `haplotype.model` — Gson deserialization bypasses constructors.
- Read `.agents/docs/investigating.md` before acting on a finding from a review (Codex, subagent, another model) or
  reporting a suspected defect.
- Read `.agents/docs/dispatching-subagents.md` before dispatching any subagent — what to name as off-limits, and why
  two Gradle runs in one checkout corrupt each other's results.
- Read `.agents/docs/beads-conventions.md` before creating or updating a bead, or writing a bead id anywhere — ids
  stay out of tracked text, and SHAs stay out of beads.
- Read `.agents/docs/design-conventions.md` before writing a design spec, proposing a change to how PharmCAT reads a
  VCF or what it writes, or writing something for the curators.
