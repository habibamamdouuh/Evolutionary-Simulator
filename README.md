# Evolutionary Simulator

A Python application for simulating allele-frequency change under genetic drift, mutation, selection, migration, and changing population demography. It provides a desktop graphical interface and a reusable Python package.

**Project repositories (choose either host):**

- [GitHub – Evolutionary-Simulator](https://github.com/habibamamdouuh/Evolutionary-Simulator)
- [Codeberg – Evolutionary-Simulator](https://codeberg.org/habibamamdouuh/Evolutionary-Simulator)

The project is maintained on both GitHub and Codeberg. Users can view the source, clone the repository, or download the project ZIP from whichever platform is more accessible or convenient for them. The two links provide alternative locations for the same project.

## Contributors

- Menna Nabil
- Habiba Mamdouh
- Jumana Amr
- Malak Osama

---

# Part I – User Manual

This section explains how to install and run the application, enter simulation parameters, interpret the results, and run the supplied examples.

## 1. What the simulator does

The application has two simulation modes:

1. **Fixed population:** simulates genetic drift in one population with a constant population size using the Wright–Fisher model.
2. **Demography:** reads a demographic model in the standard Demes YAML format and simulates populations whose sizes and relationships change over time. The model supports population splits, admixture, continuous migration, migration pulses, multiple alleles, mutation, and selection.

The simulator uses a **haploid model**: each individual carries one copy of the simulated genetic locus. Therefore, the total number of allele copies in a population equals its population size.

## 2. Requirements

- Python 3.9 or later
- pip
- A supported desktop environment for Tkinter
- The project dependencies:
  - `demes`
  - `numpy`
  - `matplotlib`
  - `customtkinter`

On some Linux installations, Tkinter must be installed separately through the operating system's package manager.

## 3. Installation

### 3.1 Download the project

Clone the repository from either host.

**GitHub:**

```bash
git clone https://github.com/habibamamdouuh/Evolutionary-Simulator.git
```

**Codeberg:**

```bash
git clone https://codeberg.org/habibamamdouuh/Evolutionary-Simulator.git
```

Then enter the project directory:

```bash
cd Evolutionary-Simulator
```

Alternatively, open either repository page and use its **Download ZIP** option, then extract the downloaded archive. Choose GitHub or Codeberg according to whichever site is more accessible or convenient for you.

### 3.2 Create a virtual environment (recommended)

**Windows – PowerShell:**

```powershell
py -m venv .venv
.venv\Scripts\Activate.ps1
```

**macOS / Linux:**

```bash
python3 -m venv .venv
source .venv/bin/activate
```

### 3.3 Install the project and dependencies

From the repository's root directory, run:

```bash
python -m pip install --upgrade pip
python -m pip install -e .
```

To install the testing dependency as well:

```bash
python -m pip install -e ".[test]"
```

If the `python` command is not available on Windows, use `py` in its place.

## 4. Launch the application

Run this command from the repository root:

```bash
python app.py
```

The Evolutionary Simulator desktop window opens. The left side contains the simulation controls, and the right side displays plots and a numerical summary.

## 5. Fixed Population tab

Use this tab to run a single, constant-size population under neutral genetic drift.

### 5.1 Parameters

| Field | Meaning | Valid input |
|---|---|---|
| Population size | Number of haploid individuals (gene copies) in the population | Positive integer |
| Initial frequency | Initial frequency of allele A | Number from 0 to 1, inclusive |
| Generations | Number of generations to simulate | Positive integer |
| Replicates | Number of independent simulation runs | Positive integer |
| Seed | Optional random seed for reproducibility | Integer or blank |

The initial population contains allele `A` and `wild_type`. The initial count of A is rounded to the nearest integer; the remaining copies are wild type.

### 5.2 Run a simulation

1. Select **Fixed population**.
2. Enter the population size, initial frequency, number of generations, and number of replicates.
3. Enter a seed, or leave it blank for a non-fixed random sequence.
4. Select **Run simulation**.

### 5.3 Interpret the graph

The graph shows the frequency of allele A across generations for each replicate.

- The horizontal axis is the generation number.
- The vertical axis is allele frequency, from 0 to 1.
- Generation 0 is the initial population.
- Each line represents one replicate.

The numerical summary reports the final status of the allele in the replicates. An allele is:

- **Fixed** when its frequency is 1.
- **Lost** when its frequency is 0.
- **Polymorphic** when its frequency is between 0 and 1.

In the neutral model, fixation and loss are absorbing states: once an allele is fixed or lost, it remains so in subsequent generations.

## 6. Demography tab

Use this tab to simulate population histories described by a Demes YAML file.

### 6.1 Select a Demes file

1. Select **Demography**.
2. Select **Browse YAML**.
3. Choose a `.yaml` or `.yml` file. You can use one of the files in the repository's `examples/` directory.
4. Set the simulation options described below.

A valid Demes file describes the populations (demes), their epochs and sizes, their ancestors, and any migration or pulse events. The Demes library validates and loads the file.

### 6.2 Demography settings

| Field | Meaning |
|---|---|
| Start time ago (blank = auto) | Oldest time, in generations ago, from which to start the simulation. Leave blank to let the program determine a suitable starting time. |
| Replicates | Number of independent simulation runs. Must be positive. |
| Seed | Optional integer seed for reproducibility. |

Demes files express time as **time ago**: larger values are further in the past. The simulation advances from the oldest selected time towards the present. In the GUI, forward generation 0 is the oldest simulated generation.

If a population ends at the oldest event, the automatic start-time logic adds 50 generations so that the ancestral population can be represented before that event.

### 6.3 Optional allele configuration

Allele configuration is entered as one line per allele introduction. Use exactly seven comma-separated fields in this order:

```text
allele,population,forward_generation,count,selection,mutation_to_allele,mutation_to_wild_type
```

| Field | Meaning |
|---|---|
| `allele` | Name of the non-wild-type allele, for example `A` or `B` |
| `population` | Population in which the allele is introduced |
| `forward_generation` | Generation at which the allele is introduced; generation 0 is the oldest simulated generation |
| `count` | Positive number of allele copies introduced |
| `selection` | Selection coefficient for this allele |
| `mutation_to_allele` | Forward mutation probability from wild type to this allele |
| `mutation_to_wild_type` | Backward mutation probability from this allele to wild type |

Example:

```text
A,PopA,0,100,0.02,0.001,0.0005
```

This introduces 100 copies of A into `PopA` at forward generation 0, assigns A a selection coefficient of 0.02, sets the wild-type-to-A mutation rate to 0.001, and sets the A-to-wild-type mutation rate to 0.0005.

To introduce more than one allele, enter one line for each allele, for example:

```text
A,ParentA,0,100,0,0,0
B,ParentB,0,150,0,0,0
```

**Important input notes:**

- Do not include a header row in the text box.
- Use commas to separate the seven fields.
- Use a population name that appears in the selected Demes file and exists at the specified introduction time.
- The count must be a positive integer.
- Selection coefficients must be finite and at least -1.
- Mutation probabilities must be valid probabilities, and the total outgoing mutation probability from an allele cannot exceed 1.
- Leave the allele configuration empty to simulate demography with only the wild-type allele. In that case, all populations start with wild type, so its frequency is 1 unless other modelled processes can change it.

### 6.4 Run and inspect a demographic simulation

1. Select a Demes YAML file.
2. Set the start time, replicate count, and seed.
3. Optionally enter allele-introduction lines.
4. Select **Run simulation**.
5. Use the **Population** selector to choose a population.
6. Use the **View** selector to choose **Population size** or **Allele frequency**.
7. When viewing allele frequency, use the **Allele** selector to choose the allele to plot.

The population-size view shows the population's size over the simulated generations. The allele-frequency view shows the selected allele's frequency for each replicate. A population that does not exist at a particular generation has no value at that time, so its plotted history may contain gaps.

When no allele configuration is supplied, the application selects the population-size view by default.

## 7. Example Demes files

The repository contains worked YAML scenarios in `examples/`.

| File | Scenario | What to inspect |
|---|---|---|
| `01_constant_population.yaml` | Constant-size population | A horizontal population-size trajectory |
| `02_exponential_growth.yaml` | Exponential population growth | Population size changes through time |
| `03_population_split.yaml` | An ancestral population splits | The ancestor is replaced by descendant populations |
| `04_continuous_migration.yaml` | Continuous migration | Allele frequencies are exchanged between populations over a time interval |
| `05_migration_pulse.yaml` | One-off migration pulse | A discrete change in ancestry at the pulse time |
| `06_admixture_merge.yaml` | Admixture from multiple ancestors | A descendant begins with contributions from more than one ancestor |
| `07_combined_split_growth_migration.yaml` | Combined demographic events | Split, growth, and migration in one model |

To try an example, launch the application, open the Demography tab, browse to the YAML file, and run the simulation. Add an allele configuration if you want to observe the effect of migration or ancestry on a non-wild-type allele.

The file `examples/README_TEST_GUIDE.md` contains additional scenario-specific testing guidance.

## 8. Reproducibility

To reproduce a run:

1. Use the same input parameters and the same Demes YAML file.
2. Enter the same integer seed.
3. Use the same software environment and package versions.

The simulator uses NumPy's random number generator. A seeded run is reproducible when the inputs, software environment, and order of random operations remain the same. Different replicates use successive portions of the random-number sequence rather than reusing an identical random sequence.

## 9. Troubleshooting

| Problem | What to check |
|---|---|
| `No module named ...` | Activate the virtual environment and run `python -m pip install -e .` again. |
| The application does not open | Run `python app.py` from the repository root and check that Tkinter is installed. |
| A YAML file is rejected | Check its indentation, required Demes fields, population names, and time intervals. |
| An allele introduction is rejected | Check the population name, forward generation, positive integer count, and that the population exists at that time. |
| The allele-frequency graph is flat at 1 for wild type | This is expected when no non-wild-type allele is introduced and no mutation creates one. |
| An allele is not visible in the selected population | Select the population in which it was introduced, then select the allele in the Allele menu. An allele may be absent from a population until migration or ancestry transfers it there. |
| A demographic population has gaps in its plot | The population may not exist during those generations, for example before its origin or after it ends. |

## 10. Run the tests

Install the test dependency:

```bash
python -m pip install -e ".[test]"
```

Run the complete test suite from the repository root:

```bash
python -m pytest -v
```

Individual test modules can also be run:

```bash
python -m pytest tests/test_wright_fisher.py -v
python -m pytest tests/test_migration.py -v
python -m pytest tests/test_genetics.py -v
python -m pytest tests/test_demography.py -v
```

---

# Part II – Technical Documentation

This section describes the mathematical models and implementation. The simulator uses a haploid population model, so population size $N$ is also the number of gene copies at the simulated locus.

## 11. Fixed-size Wright–Fisher model

### 11.1 Model assumptions

The fixed-population model assumes:

- One population with constant size $N$.
- Non-overlapping generations.
- Random sampling with replacement.
- Genetic drift only in the neutral fixed-population mode; mutation, migration, and selection are not applied in this tab.

### 11.2 Initialization

Let $p$ be the initial frequency of allele A. The initial number of A copies is rounded to an integer:

```math
N_A = \mathrm{round}(Np)
```

The number of wild-type copies is:

```math
N_{\mathrm{WT}} = N - N_A
```

Thus:

```math
N_A + N_{\mathrm{WT}} = N
```

Rounding is necessary because allele counts must be whole numbers.

### 11.3 Allele frequencies

For allele $i$, let $n_i$ be its copy count. Its frequency is:

```math
p_i = \frac{n_i}{N}
```

For $k$ alleles:

```math
\sum_{i=1}^{k} p_i = 1
```

### 11.4 Sampling the next generation

The next generation is sampled from the current allele frequencies using a multinomial distribution:

```math
(n_1(t+1),\ldots,n_k(t+1))
\sim
\mathrm{Multinomial}
\left(N;p_1(t),\ldots,p_k(t)\right)
```

The sampled counts sum to the fixed population size:

```math
\sum_{i=1}^{k} n_i(t+1)=N
```

The new frequencies are:

```math
p_i(t+1)=\frac{n_i(t+1)}{N}
```

This process is repeated for each generation and independently for each replicate.

### 11.5 Fixation and loss

The status of an allele with frequency $p$ is assigned as follows:

- **Fixed:** $p=1$
- **Lost:** $p=0$
- **Polymorphic:** $0<p<1$

In the neutral Wright–Fisher model, fixation and loss are absorbing states.

## 12. Demographic model

### 12.1 Demes input and time convention

The Demes library reads and validates the YAML graph. Demes expresses time as generations ago, while the simulation iterates forward from the oldest selected time to the present.

Let $T$ be the oldest simulated time and $t$ a time measured ago. The corresponding forward generation is:

```math
g = T-t
```

Thus, forward generation 0 is the oldest simulated generation, and later forward generations approach the present.

The implementation converts Demes time units to generations when necessary.

A deme exists at time $t$ when $t$ is greater than or equal to its end time and less than its start time:

```math
t_{\mathrm{end}} \le t < t_{\mathrm{start}}
```

### 12.2 Population size through time

For an epoch with start size $N_{\mathrm{start}}$, end size $N_{\mathrm{end}}$, start time $t_{\mathrm{start}}$, and end time $t_{\mathrm{end}}$, define:

```math
f =
\frac{t_{\mathrm{start}}-t}
     {t_{\mathrm{start}}-t_{\mathrm{end}}}
```

The population-size function is:

**Constant:**

```math
N(t)=N_{\mathrm{start}}
```

**Linear:**

```math
N(t)=N_{\mathrm{start}}+
\left(N_{\mathrm{end}}-N_{\mathrm{start}}\right)f
```

**Exponential:**

```math
N(t)=N_{\mathrm{start}}
\left(\frac{N_{\mathrm{end}}}{N_{\mathrm{start}}}\right)^f
```

The computed size is rounded to an integer, with a minimum of one.

### 12.3 Splits and admixture

A new population inherits ancestry from its parent population or populations. Let $c_{d,a}$ be the ancestry proportion contributed by parent $a$ to descendant $d$. The proportions sum to one:

```math
\sum_a c_{d,a}=1
```

For a split from one ancestor, that ancestor contributes all ancestry. For an admixture event, the descendant receives the proportions specified in the Demes file.

## 13. Migration

Migration is specified in the Demes file and is part of the demographic model. Migrants carry their allele composition into the destination population. The fixed-population Wright–Fisher tab does not separately model migration.

### 13.1 Continuous migration

For destination population $d$, let $m_{s\rightarrow d}$ be the fraction of the destination contributed by source population $s$ during an active generation. The destination's own contribution is:

```math
m_{\mathrm{stay}} =
1-\sum_s m_{s\rightarrow d}
```

The incoming rates must satisfy:

```math
\sum_s m_{s\rightarrow d}\leq 1
```

For allele $i$, let $p_{d,i}$ be its frequency in the destination and $p_{s,i}$ its frequency in source $s$. The expected allele frequency after continuous migration, before genetic drift, is:

```math
\mathbb{E}[p'_{d,i}] =
\left(1-\sum_s m_{s\rightarrow d}\right)p_{d,i}
+\sum_s m_{s\rightarrow d}p_{s,i}
```

For a single source with migration rate $m$:

```math
p'_d=(1-m)p_d+mp_s
```

The migration interval is interpreted as start-inclusive and end-exclusive in the migration module: a window from generation $a$ to generation $b$ is active at $a,a+1,\ldots,b-1$.

### 13.2 One-way migration over multiple generations

If source frequency $p_s$ remains constant and migration occurs at rate $m$ each generation, ignoring drift:

```math
p_d(t)=p_s+\left(p_d(0)-p_s\right)(1-m)^t
```

The destination approaches the source frequency over time.

### 13.3 Two-way migration

For two populations exchanging migrants at rates $m$ into population $a$ from $b$, and $m'$ into $b$ from $a$, the frequency difference $\Delta=p_a-p_b$ changes as:

```math
\Delta(t)=(1-m-m')^t\Delta(0)
```

The equilibrium frequency is:

```math
p^*=
\frac{m'p_a(0)+mp_b(0)}{m+m'}
```

These are expected deterministic relationships; stochastic sampling can cause simulated trajectories to differ.

### 13.4 Migration pulses

A pulse is a one-time ancestry contribution at a specified time. Let $c_s$ be the fraction of destination $d$ contributed by source $s$. The remaining fraction is resident ancestry:

```math
c_{\mathrm{stay}}=1-\sum_s c_s
```

The expected allele frequency immediately after the pulse, before subsequent drift, is:

```math
\mathbb{E}[p'_{d,i}]
=
\left(1-\sum_s c_s\right)p_{d,i}
+\sum_s c_s p_{s,i}
```

Pulse proportions must be non-negative and sum to no more than one.

### 13.5 Migration and population sizes

Migration changes population composition, not the population sizes specified by the demographic model. In the migration module, individuals who remain are sampled without replacement, while migrant allele copies are sampled from source frequencies. The implementation uses simultaneous pre-migration source counts for a migration step.

In the integrated Demes simulation, continuous migration is incorporated into parental ancestry weights before the next-generation sampling step. Migration pulses are applied as discrete events after that sampling step. This avoids applying continuous migration twice.

## 14. Multiple alleles and allele introduction

For $k$ alleles in a population of size $N$:

```math
N=\sum_{i=1}^{k}n_i,
\qquad
p_i=\frac{n_i}{N},
\qquad
\sum_{i=1}^{k}p_i=1
```

An introduction event adds $c$ copies of a new allele $B$ by replacing the same number of wild-type copies:

```math
n'_{\mathrm{WT}}=n_{\mathrm{WT}}-c
```

```math
n'_B=n_B+c
```

The introduction requires:

```math
0<c\leq n_{\mathrm{WT}}
```

The population size remains unchanged. The initial frequency of a previously absent allele after introduction is $c/N$.

An allele is introduced at the user-specified forward generation and in the specified population. This lets different populations originate different alleles at different times.

## 15. Mutation

Mutation converts copies of one allele into another. For two alleles, let:

- $\mu$ be the probability that a wild-type copy mutates to A.
- $\nu$ be the probability that an A copy mutates back to wild type.

The expected frequency of A after mutation is:

```math
\mathbb{E}[p'_A\mid p_A]
=
p_A(1-\nu)+(1-p_A)\mu
```

For multiple alleles, let $u_{ij}$ be the probability that a copy of source allele $i$ mutates to target allele $j$. The probability of remaining unchanged is:

```math
r_i=1-\sum_{j\ne i}u_{ij}
```

with:

```math
0\leq\sum_{j\ne i}u_{ij}\leq1
```

The mutation outcomes for the $n_i$ copies of allele $i$ are sampled together:

```math
(M_{i1},\ldots,M_{ik},R_i)
\sim
\mathrm{Multinomial}
\left(n_i;u_{i1},\ldots,u_{ik},r_i\right)
```

Here, $R_i$ is the number of copies that remain allele $i$. A copy is sampled from the original source counts, so it cannot mutate more than once in the same mutation step.

The updated count of allele $i$ is:

```math
n'_i =
n_i-\sum_{j\ne i}M_{ij}
+\sum_{j\ne i}M_{ji}
```

For an allele that is scheduled to be introduced, incoming mutation to that allele becomes active only from its first introduction generation. This preserves the configured origin of the allele.

## 16. Selection

Each allele $i$ has a selection coefficient $s_i$ and relative fitness:

```math
w_i=1+s_i
```

The selection-weighted parental probability is:

```math
q_i=
\frac{n_iw_i}
{\sum_{j=1}^{k}n_jw_j}
=
\frac{n_i(1+s_i)}
{\sum_{j=1}^{k}n_j(1+s_j)}
```

Here, $n_i$ is the allele count after mutation.

- $s_i>0$: the allele is beneficial relative to the reference fitness.
- $s_i=0$: the allele is neutral.
- $-1<s_i<0$: the allele is deleterious.
- $s_i=-1$: the allele has zero relative fitness and contributes no offspring.

Selection coefficients must be finite and at least -1, and the total weighted count must be positive. Selection changes expected parental contributions; genetic drift can still eliminate a beneficial allele.

## 17. Integration of selection, ancestry, and genetic drift

In the demographic simulation, selection is applied to parental populations before their contributions are combined for each descendant.

Let $q_{a,i}$ be the selection-weighted probability of allele $i$ in parent population $a$, and let $c_{d,a}$ be the ancestry contribution from parent $a$ to descendant $d$. The allele probability in the descendant's parental pool is:

```math
P_{d,i}=\sum_a c_{d,a}q_{a,i}
```

where:

```math
\sum_a c_{d,a}=1
```

The next generation is then sampled using the descendant's new population size $N'_d$:

```math
(n'_{d,1},\ldots,n'_{d,k})
\sim
\mathrm{Multinomial}
\left(N'_d;P_{d,1},\ldots,P_{d,k}\right)
```

This sampling introduces genetic drift. For a biallelic population with parental probability $q$, the variance in the next-generation allele frequency is:

```math
\mathrm{Var}(p')=\frac{q(1-q)}{N'}
```

This expression shows why smaller populations experience stronger genetic drift.

## 18. Implementation overview

The main application and package are organized as follows:

| File or module | Responsibility |
|---|---|
| `app.py` | Desktop GUI, user input, plots, and numerical summaries |
| `population_simulator/initialization/manual_setup.py` | Validates and creates the initial fixed-population state |
| `population_simulator/population/wright_fisher.py` | Fixed-size Wright–Fisher sampling, frequency tracking, and allele status |
| `population_simulator/population/demography.py` | Loads the Demes graph, tracks deme existence and size, and calculates ancestry weights |
| `population_simulator/population/migration.py` | Migration data structures, validation, and migration/pulse sampling |
| `population_simulator/genetics/alleles.py` | Scheduled allele introduction |
| `population_simulator/genetics/mutation.py` | Mutation-rate validation and mutation sampling |
| `population_simulator/genetics/selection.py` | Relative fitness and selection probabilities |
| `population_simulator/simulator.py` | Connects demography, genetics, migration, and sampling for the GUI |
| `population_simulator/visualization/plots.py` | Plotting and summaries for the fixed-population package workflow |
| `tests/` | Automated tests for the principal modules and integrated behaviour |
| `examples/` | Example Demes YAML files and testing guidance |

The GUI's **Fixed population** tab runs the neutral fixed-size Wright–Fisher simulation. The **Demography** tab uses the integrated demographic simulation, in which mutation, selection, ancestry, continuous migration, migration pulses, and generation sampling interact.

## 19. Simulation workflows

### 19.1 Fixed population workflow

1. Validate the user-defined parameters.
2. Calculate the initial allele counts.
3. Create the initial population state.
4. Calculate allele frequencies.
5. Sample the next generation using multinomial sampling.
6. Update the population state and record frequencies.
7. Repeat for the requested number of generations.
8. Repeat for the requested number of replicates.
9. Determine final allele status and display the results.

### 19.2 Demography workflow

1. Load and validate the Demes YAML graph.
2. Convert the graph to generations and construct the timeline of population sizes.
3. Validate the requested allele introductions, mutation rates, and selection coefficients.
4. Initialize the oldest populations with wild type.
5. At each generation, apply mutation and selection to the parental state.
6. Calculate each living population's ancestry weights, including continuous migration and split/admixture ancestry.
7. Sample allele counts for each new population using its current demographic size.
8. Apply migration pulses scheduled for that generation.
9. Apply scheduled allele introductions.
10. Record population sizes and allele frequencies.
11. Repeat for each replicate and summarize final allele status.

## 20. Worked numerical examples

### 20.1 Fixed-population initialization

Suppose:

- $N=100$
- $p_A=0.3$

Then:

```math
N_A=\mathrm{round}(100\times0.3)=30
```

```math
N_{\mathrm{WT}}=100-30=70
```

Therefore:

```math
p_A=0.30,\qquad p_{\mathrm{WT}}=0.70
```

### 20.2 Allele introduction

Introducing 50 copies of B into a population of 1,000 wild-type copies gives:

```math
n_B=50,\qquad n_{\mathrm{WT}}=950
```

```math
p_B=\frac{50}{1000}=0.05,\qquad
p_{\mathrm{WT}}=\frac{950}{1000}=0.95
```

### 20.3 Mutation

Suppose a population has 800 wild-type copies and 200 A copies, with forward mutation rate $\mu=0.01$ and backward mutation rate $\nu=0.005$.

The expected number of A copies after mutation is:

```math
\mathbb{E}[n'_A]
=
200+800(0.01)-200(0.005)
=207
```

For a population size of 1,000, the expected A frequency is 0.207. A single stochastic simulation may produce a different value.

### 20.4 Selection

Suppose A, wild type, and B each have 100 copies. Let their selection coefficients be $+0.1$, $0$, and $-0.1$, respectively.

Their weighted counts are:

```math
100(1.1)=110,\qquad
100(1.0)=100,\qquad
100(0.9)=90
```

The total is 300, so the parental probabilities are:

```math
q_A=\frac{110}{300}\approx0.367
```

```math
q_{\mathrm{WT}}=\frac{100}{300}\approx0.333
```

```math
q_B=\frac{90}{300}=0.300
```

### 20.5 Continuous migration

Suppose `PopA` has allele A frequency 0.5 and `PopB` has frequency 0.0. If each population receives 5% of its ancestry from the other population in a generation, the expected frequencies after migration, before drift, are:

```math
p'_{\mathrm{PopA}}=0.95(0.5)+0.05(0)=0.475
```

```math
p'_{\mathrm{PopB}}=0.95(0)+0.05(0.5)=0.025
```

The realized frequencies can differ because the next-generation sampling is stochastic.

## 21. Testing and verification

The repository includes automated tests for the main simulation components. The test suite covers, among other cases:

- Initial population creation and input validation.
- Wright–Fisher sampling and constant population size.
- Allele-frequency calculations, fixation, and loss.
- Reproducibility with a fixed seed.
- Multiple populations and multiple alleles.
- Demographic sizes, population existence, ancestry, splits, and admixture.
- Continuous migration and migration pulses.
- Migration count conservation, time windows, validation, and allele transfer.
- Allele introduction, mutation, selection, and integration with demographic simulation.
- Plot generation and summaries.

Run all tests with:

```bash
python -m pytest -v
```

Run a focused migration test module with:

```bash
python -m pytest tests/test_migration.py -v
```

The tests are executable checks; their current pass/fail status depends on the code and environment in which they are run.

## 22. References

1. Hartl, D. L., & Clark, A. G. (2007). *Principles of Population Genetics* (4th ed.). Sinauer Associates. Used as a general reference for population-genetic concepts, selection, and allele-frequency models.
2. The Demes specification and documentation: [https://popsim-consortium.github.io/demes-spec-docs/main/introduction.html](https://popsim-consortium.github.io/demes-spec-docs/main/introduction.html).
3. NumPy documentation, random sampling: [https://numpy.org/doc/stable/reference/random/generator.html](https://numpy.org/doc/stable/reference/random/generator.html).

## 23. Open-source hosting bonus

The project is hosted on **both GitHub and Codeberg**:

- **GitHub:** [https://github.com/habibamamdouuh/Evolutionary-Simulator](https://github.com/habibamamdouuh/Evolutionary-Simulator)
- **Codeberg:** [https://codeberg.org/habibamamdouuh/Evolutionary-Simulator](https://codeberg.org/habibamamdouuh/Evolutionary-Simulator)

GitHub provides one public repository location, while Codeberg provides an additional open-source Git hosting location. Users can clone or download the project from either platform, depending on which is accessible or more convenient for them.

Using Codeberg addresses the project brief's bonus criterion for hosting the repository on an open-source and/or self-hosted Git hosting alternative to GitHub. Both repository locations should remain publicly reachable, and the project should be installable using the instructions in this manual.
