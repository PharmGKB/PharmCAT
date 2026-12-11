# Testing

How to run the suites without misreading them, and the test-writing traps that have hidden real bugs
here. Every item below happened at least once.


## Java suite

- Targeted run: `./gradlew test --tests '<pattern>'`. Use one first.
- Full run: `./gradlew cleanTest test`. It takes 12 to 14 minutes on a quiet machine, and 22 to 34
  minutes when other sessions are loading it. Under load, `DpydTest.hapB3` alone takes 10 to 12
  minutes. A slow run is not evidence of a regression.
- Launch a full run in the background, with output sent to a file under `build/`. Read the totals
  from `build/test-results/test/*.xml`, not from the console.
- **Read the test count, not just the failures.** A background run that was killed can still print a
  Gradle exit and a total. A total of 0 tests, or a non-zero Gradle exit, means the suite did not run.
- Never run two Gradle test runs at once in the same checkout. That includes one you start and one a
  subagent starts.


## Writing Java tests

- **`TestVcfBuilder` fills every position you don't name with diploid reference** (`0/0`, or bare `0`
  on chrX after `.male()`). That hides bugs that only show when a genotype is the gene's *only*
  record. For those, write the VCF by hand: see `callSingleRecord` in `NamedAlleleMatcherTest`, or,
  for the whole pipeline, `PipelineWrapper.executeWithVcf` as used in
  `ToxicGenesTest.testCalledFromOnlyPartialRecord`.
  The reverse has also bitten: a change checked only against a lone record hid what it did to the same
  genotype among reference positions. **Check both.**
- **Never use `@ParameterizedTest` with genotype strings as parameters.** The test output directory is
  named after the display name, and `"`, `|` and `/` make paths that are illegal on Windows. Loop
  inside one `@Test` instead.
- Patterns that have worked:
  - A Gson fixture built with `DataSerializer.GSON.fromJson()` from a JSON literal. This bypasses
    constructors, the way `ResultSerializer.fromJson()` does in production.
  - Reflection for private types.
  - `Arrays.compare` for null-safe array comparison.
- Write a one-off verification as a JUnit test, not as a standalone `javac`/`java` scratch program.


## What makes a test worth having

- **Data-correctness bugs always get a regression test**, even when a repeat looks unlikely.
  PharmCAT's output drives clinical decisions. A silently wrong call or genotype costs more than a
  crash, and it's the kind of bug that hides.
- **A test should fail for one comprehensible reason.** Assertions about one state belong in one test.
  Independent behaviors with cheap setup get one test each, with the behavior in the test's name.
- **No tautological assertions.** An assertion is tautological when both sides of the comparison move
  together, so it can't fail. It costs more than no coverage, because its name tells a reader the
  defect is covered. Common forms:
  - building `expected` with the same helper the production code uses;
  - re-implementing the logic under test inline instead of calling it;
  - asserting a field equals the value the fixture already stored;
  - `equals()` on objects that compare only an id.

  Use an independent oracle, such as a hand-written expected VCF line or call, and make every
  expected value differ from what the fixture holds.
- **An assertion inside a `catch`**, with nothing after the call that should throw, passes when the
  call stops throwing. Use `assertThrows` (or `pytest.raises`).
- **Absence assertions only when the state flips.** A lone "x is not there" after deleting x fails
  only if someone pastes x back. "Present before, absent after" is useful.


## Prove a regression test can fail

Before calling a regression test done: break what it guards (revert the fix), watch the test fail,
then restore the fix and watch it pass. A test that passes either way is not a test.

**Show the break applied, or the red/green proves nothing.** A scripted replace that matches nothing
leaves the code as it was, and the test passes for the wrong reason. Make the break with an editor
tool that fails when its target is missing, or by restoring the old file from `git show`. Don't use
`git stash` while a subagent might be doing the same (see `.agents/docs/dispatching-subagents.md`).


## Preprocessor suite

- `make test-preprocessor` runs `python3 -m pytest --cov=pcat` from `preprocessor/`. It needs a Python
  environment with `preprocessor/requirements.txt` plus `pytest` and `pytest-cov`. System Python
  usually has neither.
- **Testing a scratch copy of `pcat`:** `python -m pytest` run from `preprocessor/` puts the current
  directory first on the path, so it imports the repo's `pcat` and silently tests the wrong code.
  - Run this from `preprocessor/tests` instead:
    `PYTHONPATH=<copy dir> <venv>/bin/pytest -q -p no:cacheprovider --rootdir=. -c /dev/null .`
  - Confirm it with a one-line test that asserts the copy's path is in `pcat.__file__`.


## Trying records through the preprocessor without writing a test

From `preprocessor/tests`, with `PYTHONPATH=<repo>/preprocessor`, run `import test_preprocess as t`
and then `t._preprocess_records(samples, records, expected_filter, fmt=...)`. It works in a temporary
directory and leaves nothing in the repo. Its limits:

- **Filter:** it asserts that every output line has `expected_filter` (default `PASS`).
  - A repeated record needs `'PCATxDUPLICATE'`, and a repeated record with a conflict needs
    `'PCATxCONFLICT;PCATxDUPLICATE'`.
  - An `AssertionError` with no message means the filter was something else.
- **Header:** it declares only `GT` and `PGT`, so it cannot be given `PS` (bcftools stops on "Missing
  headers"). Use `fmt='GT:PGT'`, with `PGT` standing in for `PS`.
- **Flags:** it does not pass `--unspecified-to-ref` or `--absent-to-ref`. For those, call
  `pcat.preprocess(...)` directly on a hand-written VCF in a temporary directory, with
  `unspecified_to_ref=True` (or `absent_to_ref=True`). Read `<base>.preprocessed.vcf.bgz` with
  `helpers.read_vcf(..., bgzipped=True)`.
