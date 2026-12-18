# Repo hygiene: build, git and GitHub

Commands that do more than they look like, and repo conventions that aren't written down elsewhere.


## Build

- **`make clean`, `make docker` and every `*VcfTests` target run `gradlew clean`**: they all depend on
  `clean` (`docker` through `_dockerPrep`). That deletes all of `build/`, including any comparison data, benchmark
  inputs or kept review files under it. Before running either, check whether anything under `build/`
  is being kept. To build the image without cleaning:
  1. Run `./gradlew shadowJar`.
  2. Copy the `-all.jar` to `build/pharmcat.jar`.
  3. Run `docker build -t <tag> .`.
- Don't run `Makefile` targets that clean or regenerate test data (`clean-test-data`, the `*VcfTests`
  targets) unless the task is that.


## Staging and commits

- The repo root usually holds the owner's untracked scratch files (notes, write-ups, cohort VCFs,
  spreadsheets, `eng/`). Never `git add -A` or `git add .`. Stage files by name.
- Leave edits to tracked files that you didn't make alone.
- Commit subjects use Conventional Commits. Scopes in use include `preprocessor`,
  `namedAlleleMatcher`, `reporter`, `phenotyper`, `data`, `tools`, `docker` and `agents`.
  `chore(release)` belongs to semantic-release.
- **semantic-release (`package.json`) decides the version from commit messages.** Only a
  `BREAKING CHANGE: ...` footer cuts a major release. A `!` in the header without that footer does
  not.
- Trailers go in the last paragraph, one per line, as `token: value` (e.g. `Fix-for: #221`). Write the
  colon, or git doesn't parse it as a trailer. `<userid>-bead:` trailers point into a contributor's
  own tracker (see `.agents/docs/beads-conventions.md`).


## Squashing before moving on

History should record what changed, not the order you discovered it in.

- A fix plus the commits correcting it (a review catch, a test that then failed, a typo) is one
  change.
- Several passes over the same files in one session are one commit.
- Unrelated changes that happen to be adjacent stay separate.

Squash at the natural pause, while the commits are still local. Once commits are pushed, leave them
alone unless the owner asks.

- **Carry every trailer through a squash.** A squash writes a fresh message. A dropped subject is
  noticed; a dropped trailer leaves nothing behind. Collect the trailers from every commit going in,
  de-duplicate them, and put them in the last paragraph.
- **Squash onto a named SHA, never onto `origin/development`.** A later `git fetch` moves the
  remote-tracking ref. A `git reset --soft origin/development` after that makes the squash commit
  silently revert whatever arrived upstream.


## Before pushing

Push only when the owner says to. When they do, run `git fetch` and then
`git log --oneline origin/development..HEAD`, and push only once that list is exactly what you mean to
publish.


## Rewriting history

- No interactive rebase.
- Keep a backup branch at the old tip, and confirm the tree is identical afterwards with
  `git diff --quiet <backup> <new>`.
- Adjacent commits at the tip: `git reset --soft <base>`, then make one new commit.
- Anything else:
  1. Cherry-pick into the wanted order in a temporary worktree.
  2. Build each new commit with `git commit-tree <commit>^{tree} -p <new-parent> -F <message-file>`.
  3. Run `git reset --soft` on the main checkout to move it to the result.
- A rebase on a dirty tree needs `--autostash`, because the owner usually has local `.idea` changes.


## GitHub

- **Reference a fixed issue with a `Fix-for: #N` trailer, not `Fixes #N`.** `development` is the default
  branch, so a closing keyword (`Fixes`, `Closes`, `Resolves`) closes the issue as soon as the commit is
  pushed there, before any release has the fix. `Fix-for:` is not a closing keyword: close those issues
  by hand once the release is out (the `release-issues` skill lists them).
- A PR whose commit was cherry-picked rather than merged doesn't show as merged. Close it by hand.
- `gh issue view <n>` without `--json` fails in this repo with a "Projects (classic)" GraphQL error.
  Always pass `--json <fields>`.
