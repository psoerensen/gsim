# Bounded HAP block I/O

3 December 2026. Source implementation and focused Windows checks; no HPC
performance or full-package qualification is claimed. The running GenomeDK
benchmark and its retained historical package library were not changed.

## Change and contracts

The shared native HAP v1 implementation uses 64 KiB encoding/read buffers.
Readers seek once per phase and decode consecutive blocks. Writers encode
bounded ranges; complete-sample appends stream a whole phase, while founder
sample batches preserve positional marker ranges. Explicit little-endian
encoding, marker-major words, phase order and zero padding remain unchanged.
There is no public API or RNG change. R and standalone compile the same code.

Chromosome creation no longer writes an initial zero payload. Every successful
batch covers the next aligned sample range for every marker and both phases;
only the last batch can end in a partial word. Starting another chromosome and
finalizing both require complete sample coverage. Write/seek/finalization
failures still fail and clean the temporary sink before publication. Output
file space is consequently materialized by actual batch writes, rather than
reserved up front; disk-full errors can occur during writing/finalization.

The extra storage workspace stays fixed at 64 KiB per active read/write call.
No whole-genome cache, extra dataset, or unbounded output buffer is introduced.

## Focused evidence

Base revision: `09a6541ecf92883cebd32c8dc5b29cfac714bad3`, with pre-existing
standalone adapter/build/documentation edits preserved. Checks used R 4.4.3
and the installed Rtools44 C++ compiler, with generated files in a fresh system
temporary directory. The R package was installed from a temporary source copy
into an empty temporary library, explicitly selected by the validation runner.
No shared installation or existing native cache was updated.

- `tools/qualification/test_hap_io.cpp`: passed with the changed implementation
  (including incomplete-coverage failures); the payload/roundtrip comparisons also passed
  with a temporary copy of the pre-change HAP implementation. Independent
  little-endian payload oracle, complete versus batched output, 131 samples by
  5,000 markers, 524,353 samples by three markers, partial sample words, block
  boundaries crossing markers, ranges exceeding the buffer, truncation after
  opening, invalid sample ranges, incomplete finalization, incomplete next
  chromosome, and failed-sink cleanup.
- The final wide-panel batched file matched the pre-change implementation:
  SHA-256 `fd0d11a60224108c10c1571122db494d8b3db00b0e8a5c0cda0de2b673d3329e`.
- The new regression in `tests/testthat/test-hap-dataset.R` passed its exact
  byte/roundtrip assertions using a base-R assertion runner. testthat was not
  available in this R installation, so the complete testthat file/suite was
  not run. Existing lifecycle tests remain available and were not claimed
  rerun. R emitted locale-startup warnings. The existing three-chromosome
  header/range/roundtrip assertions passed with an ASCII fixture path. Their
  original non-ASCII path failed publication under this installation's locale;
  Unicode-path behavior is not validated by this check and was not changed.
- The temporary standalone native executable and R `gsim_simulate()` produced
  identical complete output file sets and bytes on the same three-animal,
  three-marker, two-trait recipe with canonical LF inputs.

To reproduce the native regression from the repository root with a C++17
compiler (substitute fresh temporary executable/output paths):

```sh
g++ -std=c++17 -O2 -Wall -Wextra -pthread -Isrc tools/qualification/test_hap_io.cpp src/hap_storage.cpp src/packed_chromosome.cpp -o /tmp/test_hap_io
/tmp/test_hap_io /tmp/gsim-hap-io-fixture
```

Use the isolated package workflow in AGENTS.md to run
`tests/testthat/test-hap-dataset.R` when testthat is available. The standalone
production build remains the CMake workflow in `docs/standalone.md`.

## Performance limits and next measurements

No elapsed-time speed-up or BeeGFS syscall reduction has been measured. For
400K founders and 60K physical markers the removed zero pass represents about
6 GB of logical writes. Word-sized library writes become bounded range writes;
partial founder batches still seek for each marker/phase range. Library calls
are not filesystem syscall counts or physical storage traffic.

With a 5--10 GB working-memory allowance, optional chromosome staging is the
next I/O candidate: this four-chromosome design has about 1.5 GB founder payload
per chromosome. Retain bounded founder compute batches, fill a chromosome in
memory and write it sequentially, subject to explicit total-memory admission
including event plans and metadata. This is a proposal, not implemented here.
One pedigree chromosome already needs about 9 GB of packed founder/descendant
payload in this workload, so its storage cannot share that same allowance
without separate accounting. Avoid caching every chromosome by default.

Pedigree dispatch/map validation, zero-effect marker accumulation, and detailed
stage progress remain separate review candidates. The biological design,
seed identities, installed historical runtime and running benchmark are unchanged.