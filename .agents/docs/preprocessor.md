# Working on the preprocessor

Running it safely from the repo, seeing what bcftools does to a record, and one design rule that cost
several review rounds to learn. For its tests, see `.agents/docs/testing.md`.


## Running it from the repo

- **Always pass `-refFna <repo>/reference.fna.bgz` and `-refVcf <repo>/pharmcat_positions.vcf.bgz`,
  and run it from the repo root.** Without them it downloads the reference genome into `preprocessor/`
  and leaves copies of the positions files there. This has happened more than once. Run
  `git status --short preprocessor` afterwards.
- `preprocessor/pharmcat_vcf_preprocessor` is not executable in a checkout. Run it as
  `<venv>/bin/python preprocessor/pharmcat_vcf_preprocessor ...`.
- **It bgzips its input in place.** `x.vcf` becomes `x.vcf.bgz` (`bgzip -f`), and the original path is
  gone. Copy a test input before running the preprocessor on it, and don't put the input in the output
  directory.


## Seeing what bcftools does

- One record: write a one-record VCF to a scratch directory and run
  `bcftools norm --no-version -m- -c w -f <repo>/reference.fna.bgz x.vcf`. stderr carries the
  `REF_MISMATCH` lines. This doesn't need the preprocessor and doesn't touch the repo.
- Several rows at one position: pipe them through `bcftools sort | bcftools norm -m+` to see what they
  are joined into.
- `bcftools annotate` with `-i <expr> -k` changes only the records that pass the expression, and writes
  the rest unchanged. An `-x` or any other edit added to such a command is not applied to every record.
- The minimum supported bcftools and htslib is 1.21 (`MIN_BCFTOOLS_VERSION` in
  `preprocessor/pcat/common.py`). Behavior that a change relies on has to be checked with 1.21, not
  only with whatever version is installed.


## Don't predict how `norm -m+` joins rows

Don't write a rule that depends on predicting what `bcftools norm -m+` does with several rows: which
rows it joins into one record, their order, or which row a value is taken from. Three review rounds in
a row broke such a rule, and each failure put a genotype in the wrong phase set.

Use a rule that is right whichever row bcftools picks. Work the value out before the join, and write it
into the joined record afterwards where needed.


## Cost on large inputs

Users run the preprocessor on multi-sample VCFs with thousands of samples. A change can be correct and
still be rejected for its cost. See `.agents/docs/performance.md` before changing per-record or
per-sample work.
