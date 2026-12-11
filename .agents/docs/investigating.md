# Investigating suspected problems

**A signal tells you where to look, not what to report.** Run it before calling something a defect,
and run it again before calling it fixed. Each case below is a real wrong conclusion reached here.


## Run every claim from an outside review

A review (Codex, a subagent, another model) reads the source, and its reading can be wrong.

- One review said the matcher would discard a `T . 0/1` line. The matcher actually stops the run on
  it.
- In another round, every claim that *was* run held up. Running them is also what turned up an
  existing, unreported loss of `AD` and `PS`.

For any claim of the form "the matcher/preprocessor does X with this input", run it first:

- bcftools alone, or the preprocessor (see `.agents/docs/preprocessor.md` and
  `.agents/docs/testing.md`);
- the jar on a hand-made VCF (see `.agents/docs/manual-verification.md`).


## A review that found nothing may have run nothing

Codex's read-only sandbox here has no writable temporary directory, so Codex cannot run the
preprocessor pytest suite or Gradle. Run the suites yourself, and give the results to it as claims to
falsify.

A Codex review that reports no defects has not executed anything. One passed a commit whose conflict
rewrite was wrong at insertion/deletion positions. Only running the preprocessor found it.

A review at lower effort can skip most of what it was asked. Read its "not examined" list, and name
the skipped areas in the next prompt.


## Use the IDE for questions about Java structure

Questions like which classes implement an interface, who calls a method, or where a field is
mutated are about syntax, and a regex matches text. It misses calls wrapped across lines, generic
or annotated declarations, method references and implicit `toString()` use, and it over-matches
javadoc and strings. **Those misses look exactly like a clean negative result.**

Use the `idea` MCP server (`search_symbol`, `get_symbol_info`, `analyze_calls`) for these. If it
isn't available, ask for IntelliJ to be started rather than falling back to `rg`. Don't make anything
committed (a script, a hook, a make target) depend on it. Plain `rg` is still right for literal
strings, log text, config keys and prose.

Whatever the tool, **check that the query finds something you know exists before trusting a zero.** A
wrong pattern, a wrong path or a skipped hidden directory reads exactly like a true absence (see
`.agents/docs/tooling-traps.md`).


## A tool that reports is not a tool that gates

A check can run, print a real finding, and exit 0. Don't infer a tool's exit code from a sibling
command's, or from the same command run with other flags. Run it against a known-bad input and read
`$?` from a file, not through a pipe. The same goes for a warning in a script or the preprocessor: a
guard whose condition can never be true looks just like one with nothing to report. Trigger it
deliberately, through the entry point people actually use, and watch it fire.


## Bound a pattern before fixing it piecemeal

A defect shape found by pattern-matching ("getter returns a live mutable collection") can look like it
has dozens of instances. A dedicated sweep across three packages, verifying each hit against its real
callers, found 7. Use the IDE call hierarchy (above) for the verification step. Before turning one finding into a long chain of batches, run the sweep and count the
verified instances.
