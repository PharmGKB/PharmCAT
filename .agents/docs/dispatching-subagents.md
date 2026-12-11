# Dispatching subagents in this project

A subagent knows only what its prompt tells it. It doesn't see the session's memory, the checkpoint
or this conversation. So every dispatch names, by name, what the subagent must not do, not just what
it may do. The general craft of dispatching lives in your own tooling notes. This file is what is
specific to this repo.


## Off-limits unless the dispatch says otherwise

- **`make clean`, `make docker` and every `*VcfTests` target.** They all run `gradlew clean`, which
  deletes all of `build/`, including comparison data, benchmark inputs and kept review files (see
  `.agents/docs/repo-hygiene.md`). If something under `build/` is being kept, say what it is.
- **`git stash`.** The stash is one stack for the whole repo. A subagent's revert-and-restore check
  done with `stash push`/`pop` interleaves with the session's own, and fixes end up bundled into the
  wrong stash entry. Tell it to revert with an editor tool or by restoring a file from `git show`,
  and to restore the same way.
- **Pushing, rewriting history, or committing**, unless the task is that.
- **The owner's untracked files in the repo root**, and edits to tracked files it didn't make.
- **Running the preprocessor without `-refFna`/`-refVcf`** (see `.agents/docs/preprocessor.md`).


## Don't run Gradle tests in two places at once

`./gradlew test` writes shared state under `build/test-results/`. When a session's full-suite run
overlaps with a subagent's targeted run in the same checkout, the full run fails with
`NoSuchFileException: .../in-progress-results-generic.bin`, takes far longer than normal, and reports
a test count matching the *other* run. None of that is a real failure.

- Before a full-suite run, check that no `Gradle Test Executor` process is running.
- Either finish your run before dispatching a subagent that may run tests, or wait for the subagent
  first.
- If a run fails this way, rerun it alone.


## Long jobs

A full Java suite takes 12 to 34 minutes (see `.agents/docs/testing.md`). A subagent must not sit
waiting on one. Have it run the targeted tests and report, and run the full suite yourself afterwards.
