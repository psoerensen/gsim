# Native pedigree orchestration and sparse-effect accumulation

3 December 2026. Implemented in source on `main` after `e50e64d`, alongside the
uncommitted chromosome-staging follow-up. Existing standalone adapter/CMake
edits were preserved. No running GenomeDK job, retained historical R library,
shared installation, solver, biological recipe or fitted-method gate changed.

## Implementation boundary

`src/pedigree_kernel.h` owns a shared, R-free parent-first inheritance driver.
`src/packed_r.cpp` exposes one private chromosome call; `src/init.c` registers
it, and `R/packed_simulation_internal.R` uses it only without crossover audit
and with mutation rate zero. Founder identity alignment, parent validation,
canonical order, phase and exact chromosome/animal hash semantics are retained.
The driver reuses `meiosis_core.h` and `PhasedHaplotypeMatrix::make_gamete`.
It is serial. Audit/mutation workflows retain their previous route; standalone
ancestry continues to couple its allele and ancestry transmissions.

The R bridge validates before copying founders and the shared native driver
validates its own inputs; both map scans are per chromosome, never per gamete.
R parent checks are vectorized while retaining the first offending animal and
missing-parent versus traversal error. Three native uint64 vectors add 24N
bytes, with 12N bulk R index argument bytes, excluding metadata/allocator
headers. The standalone driver reuses its existing parent indices and adds an
8N hash vector, included in its estimated memory admission. No all-gamete event
cache, dense genotype panel or per-thread chromosome copies are introduced.
Interrupt polling on R's calling thread is wrapped so native vectors unwind
via exceptions. No signal-injection interrupt test was run.

`src/bed_phenotype_r.cpp` skips a BED marker record and sample updates only
when all trait effects are exactly zero and transforms have finite endpoint/
replacement values. File/header/extent, index and finite-effect validation
still apply. Extreme transforms retain the old arithmetic path. Active-marker
summation order and missing-dosage handling are unchanged. The ordinary
standalone marker recipe also skips zero-effect accumulation. Full effect
truth, marker labels, centers in persistent R state, and independent dominance/
ancestry work are preserved.

## Focused checks

R 4.4.3 / Rtools44 on Windows. The package was built from a temporary source
copy and loaded explicitly from a new empty isolated library. R reported
locale startup warnings. testthat was unavailable, so no complete testthat
suite or R CMD check is claimed.

`tools/qualification/simulation_optimization_checks.R` passed:

- Twelve combinations of three seeds (0, 4401, 2^53-1), two exact chromosome
  labels and flat/nonflat maps with repeated marker positions. Each compares
  native no-audit phases/genotypes against the byte oracle and existing packed
  audit route. The 130-animal pedigree includes a descendant chain, a late
  founder, reversed founder input/external row order, and parents/offspring
  sharing and crossing 64-sample packed words. Operational batches differ.
- Audit crossover records equal the raw oracle. The R global RNG is unchanged.
- Positive-mutation audit and no-audit phases agree; malformed absent/late
  parents are rejected. This is a fallback regression, not new mutation
  qualification.
- Additive/dominance accumulation agrees with direct dense transformed-dosage
  references at tolerance 1e-14, with reordered sample rows, missing dosage,
  zero markers surrounding active markers and effects active in only one trait.
  All-zero effects return zero values. Invalid marker indices and a malformed
  all-zero-effect BED are rejected. Overflow-transform zero effects retain NaN
  behavior.

`tools/qualification/simulation_optimization_parity.R` passed all-file byte
comparisons between the new R wrapper, rebuilt standalone native executable,
and the retained pre-change standalone executable from the preceding local
staging validation. Two 130-animal / 257-marker / two-trait recipes use sparse
and all-zero effects, 100 selected genotypes, 97 phenotyped animals, repeated
map positions and seed 4401. All output filenames and bytes agree. These are
native CLI comparisons, not Python YAML adapter qualification. Native source
was compiled with `-Wall -Wextra`; warnings remain in existing compact workflow
code. No warning cleanup outside this task was attempted.

Reproduce using an explicitly isolated newly built package:

```text
Rscript --vanilla tools/qualification/simulation_optimization_checks.R ISOLATED_LIBRARY
Rscript --vanilla tools/qualification/simulation_optimization_parity.R ISOLATED_LIBRARY NEW_NATIVE_EXE PRE_CHANGE_NATIVE_EXE
```

Follow AGENTS.md for isolated R installation and docs/standalone.md for the
standalone build. The parity helper expects a compatible retained baseline;
never replace a shared executable to create it.

## Limits and expected cost reductions

A subsequently authorized [small paired stage comparison](pipeline_optimization_benchmark.md) records local elapsed-time medians and output hashes. No broad study, thread sweep or HPC speed-up was run.
The full allele inheritance work remains O(NM) and single-threaded. On the
2M-animal design, removing per-gamete map validation and R dispatch eliminates
the previously identified repeated-map traversal/dispatch costs; it does not
eliminate marker inheritance itself. Additional R/native numeric index payload
is about 72 MB at 2M animals, excluding existing metadata and other overhead.

A 40K-marker state with exactly 4K nonzero effect rows can avoid roughly 90%
of the genetic-value stage's BED record reads and marker updates. This is a
source-based stage-specific expectation, not a 10x end-to-end speed claim.
Allele-frequency preparation, architecture statistics, phenotype generation,
truth serialization and required artifact writes remain separate costs.
Scientific realism, calibration, full package checks and large-job memory/
throughput qualification retain their previous limits.