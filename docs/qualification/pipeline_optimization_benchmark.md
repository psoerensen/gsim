# Small paired simulation-stage timing

Measured 3 December 2026 on Windows, Intel Core Ultra 7 258V (8 cores / 8 logical
processors), R 4.4.3 ucrt and GCC 13.3.0 from Rtools44. Both R packages were
built with the same `R CMD INSTALL --preclean` workflow into separate empty
temporary libraries. Baseline is committed source
`09a6541ecf92883cebd32c8dc5b29cfac714bad3`, before the HAP/native-pedigree/sparse
optimizations. Candidate is the optimized source following `e50e64d` plus the
staging and computation follow-ups; numerical source hashes are recorded below.
Both package version labels remain 0.17.0, so version strings alone do not
identify the comparison.

## Workload and timing boundaries

The deterministic fixture contains 20,000 pedigree animals, five generations,
4,000 founders, four chromosomes, 4,096 markers (1,024/chromosome), four traits
and 410 active effect rows. Pedigree seed is 4401, meiosis seed 4404, with
N/50 sires, N/25 dams and 0.2 overlapping-generation probability. Founder phase
patterns are explicitly synthetic deterministic bits: this does not time the
HAPNEST founder event planner/materializer or establish biological realism.

The founder-write fixture uses 256-sample batches and a 2 GiB staging cap for
the candidate. Actual staging peak was only 1,032,192 bytes, one chromosome at
a time; all four chromosomes used staging. Baseline has no such control.
Both paths write identical HAP v1 bytes. BLAS/OpenMP/MKL environment thread
settings were one, and inheritance remains serial. This is not a thread sweep.

One separate warm-up per library preceded three measured pairs. Order was
baseline/current, current/baseline, baseline/current. Each worker used a fresh
R process and fresh output paths; R startup, input preparation, packed-founder
construction, output hashing and verification serialization were excluded.
File caches were not flushed. The files are small, reused local Windows files;
this is not cold-storage, BeeGFS or GenomeDK evidence. CPU frequency, scheduling
and background machine activity were not controlled.

Pedigree time sums the four chromosome calls, including R validation, packed
allocation, founder copying and inheritance, excluding output I/O. Genetic
values use public `gsim_genetic_values()`, including identity checks. HAP write
includes dataset creation, batched writes and finalization; batch generation
was prepared outside the timer. HAP read includes reader open/validation and
four chromosome loads; verification output writing was outside the timer.
These are selected stage measurements, not end-to-end simulation time.

## Measured elapsed seconds

| Stage | Baseline samples | Optimized samples | Baseline median | Optimized median | Median ratio |
| --- | --- | --- | ---: | ---: | ---: |
| Pedigree inheritance, four chromosomes | 1.44, 1.45, 1.54 | 0.50, 0.52, 0.55 | 1.45 | 0.52 | 2.79x faster |
| Genetic values, 10% active effects | 0.20, 0.18, 0.20 | 0.03, 0.04, 0.05 | 0.20 | 0.04 | 5.00x faster |
| Founder HAP writing | 0.30, 0.27, 0.35 | 0.03, 0.03, 0.03 | 0.30 | 0.03 | 10.00x faster |
| Founder HAP open/load | 0.96, 0.94, 0.97 | 0.03, 0.03, 0.03 | 0.96 | 0.03 | 32.00x faster |
| Dense-effect control, all markers active | 0.19, 0.18, 0.20 | 0.21, 0.20, 0.21 | 0.19 | 0.21 | 0.90x; about 11% slower |

Sparse effects show a clear stage benefit on this fixture. Dense effects do not
benefit from skipping and showed a small slowdown; do not claim a universal
improvement. With three short runs and roughly 10 ms timing granularity,
particularly the 30 ms HAP measurements support a direction/scale observation,
not precise portable speed-up factors. No confidence interval, industrial
throughput claim or million-animal extrapolation follows from this result.

## Correctness and provenance

Every warm-up and measured worker matched the first baseline's SHA-256 for all
11 scientific artifacts: pedigree HAP/BIM/FAM, founder-write HAP/BIM/FAM,
founder-read HAP/BIM/FAM, sparse genetic-value RDS and dense genetic-value RDS.
Thus all packed outputs, identities, padding and computed truth are byte-identical
in this comparison. Additive staging-accounting manifests were intentionally
excluded from parity, along with timing/runtime records. The deterministic
oracle/edge checks were also rerun against the exact candidate installation
and passed; complete testthat/R CMD check remains unrun.

No shared library, existing native cache or running HPC job was changed. Raw
logs, CSV timings, inputs, source archives, separate installations and parity
receipts were retained outside the checkout; generated artifacts were not
committed. The report and reproduction scripts are maintained source.

## Reproduction

Use `tools/benchmark/benchmark_pipeline_optimizations.R` and
`tools/benchmark/run_pipeline_optimization_benchmark.ps1`. Build the baseline
from a read-only Git archive of the revision above and the candidate from its
source into separate empty libraries, following AGENTS.md. Do not switch a
checkout or replace a shared installation. The same worker creates the fixture:

```text
Rscript --vanilla tools/benchmark/benchmark_pipeline_optimizations.R prepare CURRENT_LIBRARY FRESH_FIXTURE_ROOT
powershell.exe -NoProfile -File tools/benchmark/run_pipeline_optimization_benchmark.ps1 -Rscript R_SCRIPT_EXE -BaselineLibrary BASELINE_LIBRARY -CurrentLibrary CURRENT_LIBRARY -Fixture FIXTURE_ROOT -Output FRESH_OUTPUT_ROOT
```

The runner records individual timings and verifies full scientific-output
hashes after every worker. It refuses to reuse an output root. A fresh small
run requires its own applicable authorization; this is not a standing study.

## Bound source identities

Fixture RDS SHA-256: `1cf2b664fed3ca9a70394fe435699869b6143b2c8b46db0f27195486f9eabe33`.

- `R/packed_simulation_internal.R`: `0a5202eccd8f5813366ac8d764273f73990a1867e4f01e5c6a5d134a6f7f1bc9`
- `R/hap_dataset_internal.R`: `ca6e7116b12c6b46226915101441e03836824d6149960942cc727bc6b4ac4e44`
- `src/packed_r.cpp`: `9783719a5f35f4c961fd40d2eecc578ccfe295ae5f0ab15eb5eac6eed06ba784`
- `src/pedigree_kernel.h`: `45816af4bba15d9e1486cd902514563d33f482c550d072c501e3ab3f704720bf`
- `src/bed_phenotype_r.cpp`: `e895712a10876fb62dfd3bd8c8b863349a1c6833742abc1900b9a748c9eb22fa`
- `src/bed_reader.cpp`: `1a957ff0efaae028b1d028634793913ce7981b0bd95c97a658d33bab958d5b5c`
- `src/hap_storage.cpp`: `314cacd2ac27607539a00226d4de8b8d16466c9c3ad2734fc62d322529a19322`
- `src/hap_storage.h`: `8a268b2046e0b84471631829da4f233df32f9941149ac1822be9673c5b65f1bf`
- `src/simulation_workflow.cpp`: `451ff060f0799dc1af8de340fd9731bdf66ebb286e8979f3225d3b0a559f09eb`
- `src/init.c`: `d6401b142844590ffe4efbcb59ac29da1557ac0e5bea36ea03a21a7437b819b6`
- `src/packed_chromosome.cpp`: `75512ef48574d631e259affb3ec84dc8d65a14f0ee2ed43969da1a982b9adbf7`
- `src/Makevars.win`: `9d2904de1c7d130259913ea9eb59ea61581b9ca5ef95e902c1b141edfd251138`
