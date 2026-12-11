# Tooling traps

Each trap here fires on a command used in almost every task, and fails *silently*: it gives a wrong
answer that looks right, or reports success when something failed. There is no condition to gate
them on, so this file loads at session start. Claude Code imports it through `CLAUDE.md`, and
`AGENTS.md` tells every other agent to read it first.

- **Ripgrep skips hidden files and directories** unless it is given `--hidden` or the dot-path is
  named explicitly. Here that hides `.agents/` (these docs), `.github/` (CI) and `.claude/`. A
  repo-wide search that misses them exits 1, which reads as the term being absent rather than
  unsearched. Pass `--hidden`, or name the path. `.beads/` is git-ignored as well as hidden, so it
  also needs `--no-ignore`.
- **`rg` given no path reads stdin whenever stdin is not a terminal**, which in an agent's shell is
  always, so a bare `rg <term>` hangs until it times out. Give it a path (`.` for the whole tree).
  Don't "fix" this by appending `</dev/null`: on an `rg` that reads a pipe (`cmd | rg foo`), that
  replaces the pipe, and `rg` searches the working tree instead, printing matches that look like a
  filtered result.
- `rg -rn` is not "recursive": `-r` is `--replace`. `rg` already recurses.
- **The last command in an invocation sets the exit status**, whether it's a pipe, a `; tail` or an
  `echo`. So a failure arrives as exit 0, and an `||` fallback written to catch it never fires.
  Piping `./gradlew test` or `pytest` into `tail` turns a failed or empty run into exit 0. Redirect to
  a file with nothing after the redirect, then read the file. Never conclude that a flag doesn't exist
  from `--help` seen through `head`.
- **The working directory persists between shell calls**, so an earlier `cd` silently changes which
  files a relative path names and which repo a `git` command acts on. Git pathspecs also resolve
  relative to the current directory: `git log -- preprocessor/pcat/utilities.py` run from inside
  `preprocessor/` matches nothing and exits 0. Start commands with `cd <repo> &&`, or use
  root-relative pathspecs (`:/preprocessor/...`). When a result is suspiciously empty, check `pwd`.
- **A commit-message line starting with `#` is stripped as a comment**, and a message stripped to
  empty aborts the commit. Reword so the line starts with a word. Backticks and `$(...)` in a `-m`
  argument are run by Bash. For any message with such text, use `git commit -F -` with a quoted
  heredoc, then check `git log -1`.
