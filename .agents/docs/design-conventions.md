# Design conventions and owner rules

Decisions the owner has made that apply beyond the change they were made for. Check a design against
these before proposing it.


## Output semantics

- **Never add alleles to a submitted genotype (or otherwise rewrite it) to make PharmCAT treat it
  specially.** For example, don't mark a conflict by writing `1/1/2`; mark the sample in a FORMAT
  field instead. The preprocessor's ploidy and phasing repairs are not covered by this.
- A per-sample mark goes in a FORMAT field. FILTER applies to the whole record, so it cannot mark one
  sample of a multi-sample file.
- **The preprocessor is never released without the matcher that goes with it.** A preprocessor change
  may therefore write something that only a new matcher rule acts on. Every such thing must be listed
  as an open item for the matcher side, so it isn't forgotten.


## Where design work lives

- Design specs go under `.agents/docs/spec/`, not under `docs/`, which is the published user site.
  That directory is git-ignored, so specs are never committed. Name them
  `YYYY-MM-DD-HHMM-<topic>-design.md`.
- Don't write bead ids into specs or other tracked text.
- When a finding needs the owner to decide something, explain it with a concrete example from a run
  *before* asking. The owner has asked for this more than once.


## Write-ups for curators

- Write-ups for the curators go in a markdown file in the repo root, untracked. Don't publish them as
  an Artifact or a hosted doc.
- The readers know the science and PharmCAT's output, but not programming. Give real input and output
  examples, not code.
