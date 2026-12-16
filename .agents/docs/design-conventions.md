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


## Weighing a design

- **Read what the VCF reports.** When the choice is between reading what a record says at a PGx position and
  dropping it (not read, a missing position), read it, or at least let it block or flag the call. A dropped allele
  lets the gene be called from its other positions as if nothing were there. Don't recommend dropping it because
  the rule is simpler or the allele isn't named at that position.
- **Design for the likely user**: a large dataset processed on one pipeline, not files from different pipelines
  merged together. For the worst case, recommend a workflow (e.g. preprocess each file separately) instead of
  supporting it. Prefer fixing an accident on the user's path in the pipeline over designing it into the
  preprocessor.
- **Restrict internal data rather than complicate VCF processing.** When a complication comes only from what a
  positions file (including a custom one passed with `-refVcf`) or an allele definition could contain, restrict
  those to what is needed now, enforced with a clear stop, rather than handling the content when reading VCFs.
  Users' VCFs are not ours to restrict this way.

The last two weigh cost. They don't decide whether evidence the VCF reports counts.


## Where design work lives

- Design specs go under `.agents/docs/spec/`, not under `site/`, which is the published user site.
  That directory is git-ignored, so specs are never committed. Name them
  `YYYY-MM-DD-HHMM-<topic>-design.md`.
- Don't write bead ids into specs or other tracked text.
- When a finding needs the owner to decide something, explain it with a concrete example from a run
  *before* asking. The owner has asked for this more than once.


## Spec work

- **Docs come from the final behavior.** While a spec is still changing, don't write or draft user-facing docs,
  and don't have review rounds hunt for missing docs-list entries. Add a docs-list entry only when a behavior
  change makes a specific passage wrong. Once the work is done, sweep `site/`, help strings, report templates and
  Dockstore descriptions against the final behavior. What PharmCAT itself writes (report text) is behavior, and
  stays in the spec.
- **Rules earn their place.** In a spec rewrite or trim, "change no rules" is a default, not absolute. Challenge
  each rule: what input it guards, what breaks without it, what it costs. Cut duplicated wording directly. Bring
  rules worth dropping or simplifying to the owner as a list with the reason for each, since they change behavior.


## Write-ups for curators

- Write-ups for the curators go in a markdown file in the repo root, untracked. Don't publish them as
  an Artifact or a hosted doc.
- The readers know the science and PharmCAT's output, but not programming. Give real input and output
  examples, not code.
