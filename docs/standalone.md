# Standalone gsim simulation workflow

`gsim simulate simulation.yml --output data/smoke` uses the same native workflow
as `gsim_simulate(settings, output, base_directory)` in R. Standalone requires
Python 3.10+, PyYAML and the installed gsim_native executable, but no R runtime.
The marker/prepared-Gaussian R wrapper has no Python dependency. Full Gaussian model preparation calls the matching public gsuite command. Existing gsim(), gsim_pedigree(),
gsim_records() and their caller-RNG behavior are unchanged. Defaults and final
validation are in the shared native core; neither adapter implements simulation.

The first version intentionally supports a frozen supplied parent-first FAM
pedigree, one-chromosome BIM map, founder phase rows `ID bitstring1 bitstring2`,
and ordered marker-effect rows `marker effect_trait1 ...`. FAM/BIM use gsim's
existing canonical tab/LF format. Identities use ASCII letters/digits/_.-.
Every nonfounder needs two earlier parents; every founder needs two phases.
This is not a replacement for the richer legacy R pedigree/founder generators.

YAML schema `gsim.simulation/v1` has required inputs (pedigree, variants, founders,
effects) and ordered traits. Optional controls: seed (default 1), genotyped and
phenotyped counts (default all), records_per_individual (1), missing_rate (0), residual_covariance
(identity), maximum_memory_bytes (4294967296, 4 GiB). Covariance rows/columns follow
traits. Paths resolve beside simulation.yml; R paths resolve beside the explicit
base_directory. Unknown/duplicate keys, aliases/tags, nonfinite values, invalid
maps/parentage/dimensions/covariance and insufficient numeric workspace fail.
The standalone recipe can declare an `output` directory relative to the YAML.
Use `--output` to choose another fresh directory.

The workspace allowance is an estimated RAM admission limit, not an output disk-size
limit or a process RSS cap; it does not reserve 4 GiB. Set it explicitly to suit
the job allocation. `visits` remains a compatibility alias for `records_per_individual`;
supplying both is an error, even when equal. Records are recording opportunities
before missingness. The optional serial declaration supplies explicit visit
times and residual correlation. Effective settings report records_per_individual
and retain visits for old readers. R exact integers are limited
to 2^53-1; the core seed reserves offsets below that limit.

The workflow reuses the existing identity-keyed SplitMix64 streams, meiosis event
sampling, packed inheritance and PLINK writers. Supplied marker effects and
founder dosage centers define genetic truth. Random genotyping membership uses
the existing selection key; output PLINK rows are parent-first. Gaussian residual
streams use record-unit and trait identities; missingness uses a separate domain.
This is marker-derived truth, not an exact Gaussian H draw or covariance-recovery
calibration. Existing R RNG streams are not silently substituted or changed.

For a repeatability design, set `individual_environment_covariance` to an
optional positive-definite trait covariance matrix. The simulator draws one
permanent environmental effect per animal and uses it for all that animal's
records. It writes `true_individual_environment.csv` separately from additive
breeding-value truth and adds an `individual_environment` column to
`record_truth.csv` when this covariance is supplied. The R interface accepts
the same option as a numeric matrix. Existing recipes preserve their output
and random streams when the option is omitted.

Marker recipes can also declare a positive-definite `dominance_covariance`
and an optional nonnegative `dominance_ridge`. The dominance draw uses
genotyped-sample allele frequencies and the same dosage coding and
normalization as the GeneSuite dominance relationship. The ridge adds an
independent per-animal draw with covariance proportional to the same trait
matrix. The simulator writes `true_dominance.csv` and a separate dominance
column in `record_truth.csv`. The additive breeding values remain separate.
The standalone and R interfaces use the same native implementation.

### Serial residuals in marker recipes

The standalone marker YAML accepts a `serial_residual` mapping with
`type: ar1` and `correlation`, or `type: exponential` and `rate`.
Optional `positions` lists one increasing position per recording opportunity.
AR(1) expects integer positions. The default positions are consecutive
integers starting at one. `residual_covariance` supplies the trait covariance
at one visit. The latent residual advances through wholly missing visits,
and `phenotypes.csv` includes the actual `time` column.

### Phased ancestry in marker recipes

In the standalone marker YAML, supply `inputs.founder_ancestries` in place of
`inputs.effects`. Its rows give one founder ID and ancestry label. Supply
`ancestry.labels` and a physical per-marker `ancestry.snp_covariance` in
ancestry-major trait order. Optional `ancestry.lap` declares
`reference_ancestry` and a covariance in non-reference ancestry-major trait
order. Marker and LAP effects are drawn in separate native streams. Ancestry
follows the same crossover events as the alleles.

The phased outputs are `genotypes.hap`, `phase_samples.csv`,
`phase_markers.csv`, `ancestry_h1.bin`, `ancestry_h2.bin` and
`ancestry_frequencies.csv`. The two raw files store marker-major ancestry bytes
in the declared label order, with the same samples as the BED and HAP files.
`founder_ancestries.csv` and `ancestry_fractions.csv` supply the founder labels
and pedigree fractions. Genetic truth includes LAP when requested, with a
separate contribution in `true_lap_values.csv`. The configurable simulation
memory allowance includes the two origin buffers.

CSV/JSON outputs are directly readable from R/Python, with true genetic values
separated from observed phenotype records. effective_settings.json records
resolved controls, simulation.json records dimensions and labelled FNV-1a content
identities (not cryptographic signatures). Evaluation bundles additionally bind
files and sources with SHA-256. Files are published only from a fresh staging
directory; failed stages remain for diagnosis and are never silently overwritten.

Build/install without R:

```sh
cmake -S . -B build/standalone -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/desired/prefix
cmake --build build/standalone --parallel 2
cmake --install build/standalone
```

Install the R interface using the existing isolated R CMD INSTALL workflow.
Generated help and the namespace export come from R/simulation-workflow.R via
roxygen2. R/standalone outputs and legacy RNG/meiosis/record results were verified
on a bounded Windows fixture; Linux/HPC qualification is a separate check.


## Structured marker worked examples

The standalone schema `gsim.marker_model/v1` runs the marker workflow under
`marker` and assembles the requested additional terms. Use
`gsuite sim simulation.yml` or `gsim simulate simulation.yml`. The output is
declared once, beside the schema. Input paths inside `marker` resolve beside
the outer YAML. Native gsim supplies the marker and identity draws.

The optional `effects` block supports correlated `site_covariance` and
`family_covariance`, fixed or random `genetic_groups`, and `metafounders`
with a supplied Gamma and trait covariance. Founder assignments and their
parental fractions determine inherited effects in the simulated observations.
These are generative worked examples based on explicit marker effects.

Use `projection` with two native marker channels for a maternal
(`type: maternal`) or age-dependent (`type: random_slope`) observation.
Maternal records use the dam's second marker channel and a shared dam
environment. Age-dependent records use the animal's second channel as its
age slope. The output includes separate channel and record-level truth.

For multiple linear genetic curves, use `projection.type: random_regression`.
Map each output trait under `projection.traits` to an ordered
`[intercept_channel, slope_channel]` pair and specify one value in
`projection.ages` for every recording opportunity. All native channels must
be assigned once. At each visit, the projection adds age times the slope
breeding value to the intercept-channel phenotype, retaining that channel's
residual and missing-data flag. The intercept rows and columns of the
native residual covariance therefore specify the residual covariance of the
projected traits. Slope-channel residual draws are discarded. The output
includes a population-wide age grid, coefficient truth and curve truth,
including animals without phenotypes.

Use `long_observations: true` to also write the long table for a multivariate
design. The optional `marker_effect_covariance` uses NumPy to color the
supplied marker-effect columns before native simulation, preserving their
overall variance scale.

The outer `simulation.json` records the recipe hash, the native receipts
and SHA-256 for the assembled output files.

## Marker-free pedigree and random-intercept populations

The standalone schema `gsim.marker_free/v1` generates breeding values and
repeated phenotypes directly in gsim. Run
`gsim simulate simulation.yml` or `gsuite sim simulation.yml` with the matching
standalone installations. Declare `output` relative to the YAML file, or
supply `--output` on the command line. The output parent must exist, and gsim
publishes into a fresh directory.

The recipe declares `relationship` as `pedigree` or `identity`, a positive
`animals` count, ordered `traits`, and the two trait-ordered positive-definite
`covariances` matrices named `genetic` and `residual`. Both relationships
support `seed`, `phenotyped`, `records_per_individual`, `missing_rate` and
`maximum_memory_bytes`. Defaults are seed 1, all animals selected for
phenotyping, two recording opportunities, no missingness and a 4 GiB
workspace allowance. The missingness stream acts independently on each
trait and occasion. Occasions with every trait missing are omitted.

For pedigree populations, declare `herd_size` and `generations`. Animals
fill independent equal-sized herds. Each herd has equal-sized generations
with two equal parent pools. Parents come from the preceding generation.
Breeding values follow the numerator relationship covariance, with
Mendelian variance adjusted for parental inbreeding. Only one herd's
relationship matrix is stored, so its dense workspace depends on herd size.
Identity populations draw independent breeding values and omit the two
herd settings.

Outputs are `pedigree.csv`, `phenotypes.csv`, `true_breeding_values.csv` and
`simulation.json`. Phenotypes provide the recording occasion, animal,
cohort, visit and observed trait values. There are zero markers and zero
genotyped animals. The defaults generate additive pedigree and independent
random-intercept models with independent residual occasions.

Optional marker-free settings include:

- `covariances.individual_environment` adds a trait covariance for an
  independent animal-specific effect shared by all visits.
- `serial_residual: {type: ar1, correlation: 0.4}` or
  `serial_residual: {type: exponential, rate: 0.7}` uses stationary serial
  residuals at visits 1, 2, and onward, with unit spacing. The residual
  covariance is the marginal trait covariance at one visit. A fully missing
  visit still advances the latent residual.
- `residual_structure: supplied_blocks` uses one residual matrix over all
  visits and traits of each animal, ordered by visit and then trait. The
  matrix can have up to 256 coordinates and replaces the serial option.
- `weighted_incidence: {primary_weight: 0.6, contributor_weights: [0.25, 0.4, 0.55]}`
  adds a second animal from the same pedigree herd to each record. Give
  one contributor weight per visit. Contributors rotate through the other
  animals in herd order. The phenotype CSV names the two contributors and
  gives the record-specific weight. Breeding-value truth remains per animal.

- `environment_pair_correlation` correlates the individual environment
  between paired animals within each herd. The first and second halves of
  the herd are paired in order. The simulation also writes
  `relationship_levels.csv` and `relationship_covariance.csv` for the
  sparse covariance relationship in the fit.

- `regression` specifies a power or Legendre basis on the generated visit
  positions, a degree from 1 through 4, center, scale and number of periods.
  Genetic and environmental covariance order is trait then coefficient.
  The environment may be shared by an animal or drawn per animal and
  period. An optional `site_visit` covariance adds an effect shared by
  animals in a herd at a visit. Curve truth and the prediction grid include
  unphenotyped animals. The ordinary breeding-value CSV contains the
  intercept coefficient in this mode.
- `observation_precision` generates independent precision weights by
  trait and occasion, plus an independent rank-one measurement-error draw
  using the declared loadings and scale range.
- `pedigree_base` simulates fixed, phantom or random founder-group means,
  metafounders with a two-by-two Gamma, or combined random groups and
  metafounders. The data include the assignments and the labelled Gamma
  when applicable.
- `spatial` assigns each animal in a complete one-trait pedigree herd to one
  plot per grid. Each visit uses its own row and column correlations, spatial
  variance and nugget. Different herd grids have independent residuals.
- `external_relationship: true` exports the generated ordinary pedigree
  relationship as a labelled dense matrix for the supplied-covariance fit.
  This option is bounded to 4,096 animals. `grouped_residuals` assigns
  alternating visits to S1 and S2 with separate trait covariance matrices.

The `gsim.crosses/v1` schema generates all combinations of two parent pools,
each with a declared AR(1) relationship, and draws general and specific
combining effects with their model covariance. Supply a response trait,
`pool1` and `pool2` (parent count, correlation and combining variance),
`specific_variance`, `residual_variance` and `records_per_cross`.
The labelled parent relationships, crosses, phenotype table, and component
truth are written in one dataset.

## Covariance-matched Gaussian model fixtures

Schema `gsim.gaussian_model/v1` accepts `model`, named `design_inputs`, optional
`seed` (default 1), `maximum_dimension` (1..1024) and `maximum_memory_bytes`
(default 4 GiB). Set optional `output` relative to the simulation recipe to run without an
explicit `--output` argument. The gsuite frontend validates the fitting YAML and uses greml's
native prior/residual export; gsim performs the shared Gaussian draws. Fixed
means are zero. Pedigree, marker/ancestry data, covariates and missingness are
fixed inputs. REML draws use the declared starting covariance, not fitted values.
Explicit APY and other model approximations remain part of the generated model.

The sampler is deliberately bounded to 1,024 latent/scalar dimensions and 4,096
reported coefficient components. It is for small model-matched checks, not a
large dense simulation method. Invalid dimensions, lengths, nonfinite arrays,
non-SPD covariances, changed inputs and insufficient workspace fail without
publishing a completed dataset. No jitter or eigenvalue clipping is applied.

Both standalone and `gsim_simulate()` accept an already prepared recipe with
`inputs: {specification: path}` instead of model/design_inputs. Preparation uses
only installed public gsuite/greml/gsolve interfaces. No sibling native headers
or libraries are linked into gsim. Existing marker-derived and caller-RNG
simulation behavior is unchanged.

CSV outputs include coefficient truth, labelled scalar observation truth,
standard-normal innovations and phenotypes. Full model mode additionally renders
observations and labelled prediction/component truth through the existing
model output contract. No genotype files are generated in this conditional mode.
A full catalogue and per-pair fitting qualification ship with the evaluation
bundle. R/standalone parity and a reconstructed Gaussian draw are numerical
checks; they are not reliability calibration, variance recovery or biological
realism qualification.

## Opt-in simulation phase truth for a held-out benchmark

Marker-derived standalone recipes may set `export_truth_phases: true` (default
false). The native core writes `truth_phase_pairs.u8`: one byte per marker and
full-pedigree animal, marker-major then original FAM order. Bit 0 is paternal
phase 0 and bit 1 maternal phase 1; values are 0..3. The export includes all
pedigree animals, independently of genotyped membership. This is scoring truth,
not an imputation or phasing input. Keep it physically separate from inference.
The original packed inheritance, allele coding and default outputs are unchanged.

`GSIM_BUILD_BENCHMARK_FIXTURE=ON` additionally builds `gsim_founder_fixture`, a
benchmark-only synthetic binary Markov founder approximation. Its parameters
and scientific limits are recorded in the consuming gsuite 10K pedigree-imputation
benchmark; it is not a new demographic simulator or a qualified livestock
founder panel. Default native builds do not build the fixture.
