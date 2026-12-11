# Performance

What the owner cares about, and how to measure it so the number means something.


## What matters and what doesn't

- **The matcher's runtime matching path matters.** That's the per-sample code from reading the VCF
  through diplotype matching.
- **Ingestion-only code does not** (`DataManager`, `Subsetter`, which run when the allele definitions
  are rebuilt). Skip benchmarking for changes confined to it.
- **Preprocessor speed and memory on large multi-sample VCFs matter a lot.** A per-sample tracking fix
  was once rejected for costing about 25% more wall time and five times the memory on a 5,000-sample
  file.


## Scale a fix to how often the code runs

Check the real callers before adding machinery. A defensive copy or an immutable view on a getter
read from the matching hot path gets a cached view, invalidated when the field changes. The same fix
on a getter used only at ingestion or report time gets a plain uncached
`Collections.unmodifiable*(...)` wrap.

Gson-deserialized classes need the cache inside the getter, because deserialization bypasses
constructors. See `.agents/docs/codebase-notes.md`.


## Measuring a preprocessor change

- Measure before and after on a large multi-sample VCF. Alternate the runs (before, after, before,
  after) under `/usr/bin/time`.
- Use an idle machine. Concurrent sessions, Gradle runs and API rate-limit stalls have all produced a
  "regression" that wasn't there.
- Report what the cost is paid on: every input, or only inputs that have the problem being fixed. The
  owner decides on that basis.
- Never trust a single before/after pair. Single-round noise here has been large enough to look like
  a real regression. Look for a consistent direction across 2+ rounds each way.
