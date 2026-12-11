# Beads conventions in this project

Beads (`bd`) is used here **per contributor**. Each contributor keeps their own issue database, and it
is not distributed with the repo (`.beads/` is git-ignored). Nothing in it is resolvable by anyone
else, which is the reason for most of the rules below. A `.beads/` directory only shows that someone ran
`bd init` in this checkout. Follow these rules only if you use beads (`bd` on `PATH` and
`$BEADS_TOOLS` set).

For `bd` CLI behavior that is just surprising (flags that replace a field rather than append, `--json`
returning a list), see your own tooling notes.


## Never sync to a remote

Don't run `bd dolt push`, `bd dolt pull` or any other beads remote sync, and don't offer to. There is
no shared beads remote. Local create, update, close and link are all normal. This overrides any
session-close checklist that lists a push.


## Bead ids stay out of everything the repo tracks

An id resolves only in the database of whoever wrote it, so a reader of tracked text can't follow it.
Bead ids don't go in code comments, tracked docs (`docs/`, `.agents/docs/`), commit prose or specs.
Describe the problem instead (what is wrong and where), which is what a reader needs anyway.

The one exception is the **`<userid>-bead:` commit trailer** (e.g. `markwoon-bead: pcat-67i`), the
sanctioned commit-to-bead link. It's namespaced so nobody goes looking for a tracker they don't have.
Carry it through a squash (see `.agents/docs/repo-hygiene.md`).

To check a staged change for strays:

```shell
git diff --cached | rg -o '\bpcat-[a-z0-9]{3,4}\b' | sort -u
```

`pcat-dpyd` and `pcat-cpic` are message keys in the reporter, not bead ids, and the trailer is
legitimate.


## No commit SHA in a bead

Never put a commit SHA in any bead field. Every rebase, squash and amend orphans it, and a dangling SHA
still resolves locally until it is garbage-collected, so the breakage stays invisible. The link runs
the other way, as the trailer above. A commit message is rebuilt by a history rewrite rather than
orphaned by it.
