# bcftools behavior tests

These tests record what bcftools does to VCF records that PharmCAT needs to interpret. They run
independently of the preprocessor and never import `pcat`. **A passing test can demonstrate a hazard.**
For example, [joining a repeated call](test_join.py) turns two copies of `0/1` into `1/1`. The test
expects `1/1` so we can detect a change in bcftools. PharmCAT must count the observation only once.

## Running the tests

From the repository root, use a Python environment with pytest and a local bcftools executable.
Each test gets a temporary directory. The suite uses synthetic references and four small GRCh38
windows, so it needs no genome download or generated PharmCAT files.

```sh
python -m pytest -q preprocessor/tests/bcftools
BCFTOOLS=/path/to/bcftools python -m pytest -q preprocessor/tests/bcftools
python -m pytest -v -s preprocessor/tests/bcftools/test_join.py -k duplicate-inflates-dosage
```

The suite uses the executable on PATH by default. The override affects only this directory. Use
`-s` to see the executable and its linked htslib version on a passing run. To exercise just the
replacement core's dependencies and experiments, add `--ignore=preprocessor/tests/bcftools/test_join.py`.

## Interpreting a failure

Read the test function's docstring for the consequence to PharmCAT. Its opening label explains why
the test exists. Use the function name or case ID with `-k` to select tests.

| Label | What a failure means | What to check |
|---|---|---|
| **[Required]** | A preprocessing step depends on the behavior under test. | Trace the affected allele, sample or field through that step before accepting the new tool version. |
| **[Hazard]** | A known way to lose or misinterpret evidence has changed. An upstream fix can cause this. | Compare the old and new outputs. Keep safeguards for supported versions that still exhibit the hazard. |
| **[Experiment]** | An assumption behind a proposed design or its control needs another look. | Recheck the alternative against the original input and the limits of the fixture. |

Rerun the failing case with `-v -s` against the previous and candidate executables. Compare the actual
rows and stderr, including sample order and which allele each GT index selects. If a version difference
is intentional, document its effect here and keep an explicit expectation for each supported behavior.
Check the corresponding preprocessor tests separately to establish how PharmCAT handles the result.

### Reading a fixture

In [helpers.py](helpers.py), `row(5, 'T', 'C,G', '1/2')` describes one sample at chr1 position 5
with reference T and one copy each of C and G. `vcf()` adds the header. Positions and ALT indexes are
one-based. GT index `0` selects REF and `.` means missing in the submitted genotype. The separator
`/` leaves allele order unphased and `|` records phase.

`bcf.norm(data)` runs `norm -m- -c w` against the fixture FASTA by default. It splits a multiallelic
record into one row per ALT and warns about reference mismatches. Tests that change the options show
them at the call site or in a local helper. `fields(result, 4, 9)` reads **zero-based** VCF columns
4 and 9, the ALT and first sample. Each tuple represents one output row, so repeated records stay visible.

The provenance experiments add two INFO tags. `SRC` identifies one input row even when two rows have
identical coordinates and alleles. `AI` lists the original ALT indexes in order. After splitting,
each sibling row carries its own index. A row with ALT `.` has no AI.

## Inventory

| Tests | What they establish |
|---|---|
| [Provenance](test_provenance.py) | Scalar source ordinal and Number=A original ALT index through splitting, movement, identical copies, sorting, indexing and querying |
| [GRCh38 examples](test_loci.py) | UGT1A1 left alignment, TPMT and RYR1 moved siblings, NUDT15 insertion and deletion with different normalized REF lengths |
| [Reference](test_reference.py) | Warn versus repair, full REF checks for symbolic events, exact mismatch fields used by the probe, case, complementary and ambiguous bases |
| [FORMAT](test_format.py) | GT projection, stale PGT indexes, vector ends, partial and mixed ploidy, PS declarations, independent depth measurements, AD and PL order after a swap, Number=G remapping |
| [Split genotypes](test_multi_overlaps.py) | `--multi-overlaps .` and `0`, reconstruction by source and original ALT index, missing siblings, moved records, invalid indexes and VCF 4.5 |
| [Symbolic](test_symbolic.py) | Event extent, repeated symbolic tokens, split without realignment, overlapping blocks versus exact POS |
| [Targets](test_targets.py) | Exact starts versus covering alleles, reference blocks and false overlaps from a sibling's END or SVLEN |
| [Validation](test_validation.py) | Allele-index checks, stale INFO counts, declaration and FORMAT order, sample selection and preserved marks before stripping |
| [Conversion](test_conversion.py) | VCF/BCF round trips, chromosome mapping, conflicting shard headers and sample export |
| [Sites only](test_sites_only.py) | Candidate optimization checked against full records and explicit destinations, including loss of sample-derived length |
| [Legacy join](test_join.py) | Effects of row order and cohort width on GT, phase, depths, likelihoods, padding and variant groups, including joins after dot projection |

## Why split genotypes need all their siblings

For a submitted `T C,CG 1/2`, each split row can describe only one of the two ALTs. The
[projection tests](test_multi_overlaps.py) compare how the two modes represent the other ALT.

| Split option | C row | CG row | Risk if only C survives |
|---|---|---|---|
| `--multi-overlaps 0` (default) | `1/0` | `0/1` | The insertion looks like a reference allele. |
| `--multi-overlaps .` | `1/.` | `./1` | The insertion looks like a submitted missing allele. |

Each mode recovered 7,895 submitted VCF 4.3 genotypes per version through BCF. The test enumerates all
calls with two or three ALTs, one to four slots, missing alleles and every combination of separators
between slots. It reads the split rows in reverse order and checks each recovered sample directly
against the input. The inverse in the test is independent of the preprocessor and of `norm -m+`.

Keep the source ordinal, original ALT count and every indexed sibling through recovery, even when
normalization moves a row off target. Validate indexes before splitting. For this two-ALT record,
invalid `0/3` and valid `0/.` produce identical rows in dot mode. Even all the siblings together
cannot reveal the original error.

Clean sibling rows can rejoin correctly. After setting CG aside, joining C with an independent
`G 0/0` writes `1/0`, and joining C with another `C 1/.` writes `1/1`. These assertions characterize
bcftools. The proposed resolver must protect the missing slot and count agreeing copies only once.

## Selecting records at a target

In [the target fixture](test_targets.py), chr1:22 is the second base of a substitution starting at 21.
It is also the anchor of an insertion and a deletion. Each selection mode answers a different question.

| `--targets-overlap` | Rows selected at 22 |
|---|---|
| `pos` | Every row starting at 22, including the explicit reference and both indel anchors |
| `variant` | The upstream substitution and deletion affecting 22, plus the substitution at 22 |
| `record` | All of the above on this fixture |

Both overlap modes also select a reference block spanning the target. Check what a row represents before
using it as evidence. Check its extent first, too. After splitting `T TA,<DEL>` at 5, the insertion
retains the deletion's END of 12 and appears to cover 10. An independently submitted insertion does not.

## Compatibility findings

A passing run includes characterization of known limitations. It does not certify that a given version
can run every proposed preprocessing step unchanged. The current project minimum remains 1.21.
The initial comparison used matched bcftools and htslib releases 1.21, 1.22, 1.23, 1.24 and 1.25.

| Boundary | Observed behavior | Consequence |
|---|---|---|
| htslib 1.22 | With SVLEN alone, a deletion at 5 moved to 1 on 1.21 and stayed at 5 from 1.22. FORMAT/LEN also started affecting the end of reference blocks. | Check event extent independently of POS and the visible INFO string. Removing sample columns can lose length. |
| Matched 1.22 only | After removing END, a split insertion with Number=. and SVLEN=-7,1 still overlaps 10. Removing both fields clears the overlap on all five versions. | Resolve both extent fields before selecting covering variants. |
| All tested versions | `norm -N -c wC -f` preserved the symbolic anchor without reporting a wrong REF. A separate no-ALT check reported mismatches even after the first base. | Use the diagnostic from the check. A matching multi-base REF can be shortened on its output row. |
| htslib 1.22–1.25 | Two deletions normalize separately to 5 and 4. With SVLEN alone, Number=A preserves those destinations. With Number=. reversing the event order changes the number of rows at 5 from two to zero. A shared END of 12 keeps both at 5 in either order. | Check each event's destination before exact-POS selection. Both original ALT indexes survive even when both events follow the first length. |
| htslib 1.22 | In the VCF 4.5 fixture a projected missing haploid prints as `\|.` from 1.22 onward. | A leading phase indicator is separate from separators between slots. |
| bcftools 1.25 | Earlier versions accepted `-c wC` but left lowercase bases unchanged. | Check the actual alleles. Command success alone cannot demonstrate uppercasing. |
| bcftools 1.25 | For a soft-masked FASTA, field 5 of `REF_MISMATCH` changed from `T` to `t` even as the output alleles became uppercase. | Uppercase both sequence fields before checking the probe, complements or swaps. |
| All tested versions | Separate C and G records retained each sample's AD through BCF normalization. Automatic REF repair swapped GT indexes but left AD and PL in the original order. | Check depth support before combining independent calls. Remap depths and discard stale likelihoods on a swap. |
| bcftools 1.25 | In the leading-dot breakend fixture, earlier versions changed `T>.T` at 5 to `C>C.` at 4. The new version retained the submitted orientation and position. | Exact-POS filtering can lose the record even when both provenance tags survive. |
| All tested versions | Without END or SVLEN the synthetic deletion moved to 1. Splitting without FASTA realignment retained it, the SVLEN-only deletion and the leading-dot breakend at 5. | A separate symbolic path is worth testing for broad version support. It still needs REF validation and sequence siblings still need realignment. |
| All tested versions | Invalid multiallelic AD lengths can stop splitting before sample resolution. An invalid GT index can become zero in default mode or missing in dot mode. | Validate at the appropriate input boundary. A later resolver cannot recover discarded input. |

Version-specific branches are limited to observed differences. Other assertions run on every version.
When testing another build, check both reported versions. In particular, a separately installed bgzip
does not identify the library used by bcftools.
