# Demes YAML test scenarios

Use these files in the Demography tab of `app.py`. They are designed around the
repository's `Demography.timeline()`, `parent_weights()` and migration handling.

## Important GUI allele-input format

The app expects one line per introduced allele:

`allele, population, forward_generation, copy_count, selection, mutation_to_allele, mutation_to_wild_type`

For example:
`A, Pop, 0, 100, 0, 0, 0`

Generation 0 is the oldest simulated generation. If a population does not
exist at that generation, choose a generation when it does exist. The initial
allele introduction is stochastic only after later Wright-Fisher transitions.

For the migration tests, introduce the allele in only one population to make
gene flow visible. Use neutral selection and zero mutation initially.

## Scenarios and expected behaviour

### 01_constant_population.yaml
- Deme: `Pop`, size 1,000 throughout.
- Expected: one population only; population size remains 1,000. With a neutral
  allele introduced at low frequency, frequency changes through drift.
- Suggested allele line: `A, Pop, 0, 100, 0, 0, 0`.

### 02_exponential_growth.yaml
- Deme: `Growing`, grows exponentially from 200 to 2,000.
- Expected: one population; its size increases smoothly toward 2,000.
  Drift should generally be weaker at later, larger population sizes.
- Suggested allele line: `A, Growing, 0, 20, 0, 0, 0`.

### 03_population_split.yaml
- `Ancestor` exists before the split; `North` and `South` begin at 100
  generations ago, each with size 500.
- Expected: after the split, two descendant populations are present and
  inherit the ancestral allele-frequency composition at the split, then drift
  independently. The ancestor is no longer present at the present.
- Suggested allele line: `A, Ancestor, 0, 100, 0, 0, 0`.
  This introduces the allele at the oldest simulated generation, in Ancestor.

### 04_continuous_migration.yaml
- `PopA` and `PopB` each have size 1,000; 5% migration in each direction
  from 100 generations ago to the present.
- Expected: both populations persist. An allele initially present mainly in
  one population should tend to appear in the other and their frequencies
  should tend to become more similar. Drift means individual runs need not
  converge exactly.
- Suggested allele line: `A, PopA, 0, 200, 0, 0, 0`.

### 05_migration_pulse.yaml
- `Donor` and `Recipient` each have size 1,000; at generation 50 (50
  generations ago), 25% of Recipient is replaced by migrants from Donor.
- Expected: a visible one-time shift in Recipient's allele frequency at the
  pulse, toward Donor's frequency. There is no continuous migration.
- Suggested allele line: `A, Donor, 0, 200, 0, 0, 0`.

### 06_admixture_merge.yaml
- `Mixed` begins 100 generations ago and inherits 70% ancestry from ParentA
  and 30% from ParentB.
- Expected: the new Mixed population's starting allele frequency should be
  approximately 0.7*f(ParentA) + 0.3*f(ParentB), then drift independently.
- Suggested allele lines:
  `A, ParentA, 0, 200, 0, 0, 0`
  `B, ParentB, 0, 200, 0, 0, 0`
  This is useful for checking ancestry proportions using different alleles.

### 07_combined_split_growth_migration.yaml
- Ancestor splits into East and West 150 generations ago. Both grow
  exponentially. Bidirectional migration at 2% runs from 100 generations ago.
- Expected: East and West sizes grow; after migration begins, allele-frequency
  differences should generally become smaller than in the no-migration split
  test, though drift still causes variation.
- Suggested allele line: `A, East, 50, 100, 0, 0, 0`.

## How to test
1. Select a YAML file using Browse YAML.
2. Leave "Start time ago" blank.
3. Set replicates to 5 or 10 and choose a fixed seed (e.g. 42).
4. Enter the suggested allele configuration.
5. Run, then inspect each population using the population dropdown.

## Interpretation cautions
- Expected trends are not exact trajectories: genetic drift is stochastic.
- The GUI currently plots allele frequency, not population-size trajectories.
- The YAML demographic sizes are used internally by the simulator; the current
  GUI summary does not display a separate population-size table.
- These are Demes-format scenarios; successful parsing does not by itself
  prove every demographic/migration behaviour is implemented correctly.
