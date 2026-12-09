# 2-D Statistical-Mechanics Relaxation and Equilibrium Sampling

This project is an informal computational study of statistical mechanics using random exchange of discrete energy quanta among sites on a two-dimensional lattice.

The simulation is designed to explore several related but distinct questions:

- How does an initially low-disorder system relax toward statistical equilibrium?
- Does the equilibrium single-site occupation distribution agree with the theoretical geometric distribution?
- How do occupation-bin counts fluctuate around their theoretical equilibrium values?
- How does temporal correlation affect repeated equilibrium measurements?
- In a deliberately small finite system, how are individual microstates, occupation macrostates, and single-site probabilities related?

The current implementation is contained in:

```text
equilibrium_sampling.py
```

The program provides three independent experiments selected in `main()`:

1. independent relaxation histories;
2. equilibrium occupation-bin sampling; and
3. small-system microstate sampling.

The statistical analysis is intentionally kept close to the underlying physical model so that the simulation can be used as an exploratory tool rather than as a black box.

## Physical model

The lattice contains

```text
M = Lx * Ly
```

sites and a conserved total of `Q` discrete energy quanta. The mean occupation is

```text
rho = Q / M
```

One attempted Monte Carlo update works as follows:

1. Select a donor site uniformly at random.
2. If the donor contains at least one quantum, select a receiver site uniformly at random.
3. If donor and receiver are different sites, transfer one quantum from donor to receiver.

The exchange is global rather than restricted to nearest neighbors.

One **sweep** is defined as `M` attempted single-quantum transfers.

For this exchange rule, the equilibrium single-site occupation distribution is geometric:

```text
p_n = [1 / (1 + rho)] * [rho / (1 + rho)]^n
```

For the frequently used case `rho = 1`:

```text
p_n = 1 / 2^(n + 1)
```

The code measures approach to equilibrium with the total-variation distance `D(t)` between the observed occupation distribution and the theoretical geometric distribution. The exact theoretical probability in the unobserved high-occupation tail is included in this calculation.

## Experiments

### 1. Independent relaxation histories

Each selected duration begins from the same deterministic, low-disorder initial lattice but uses an independent random-number seed. Runs of different lengths can therefore be compared without one run inheriting the history of another.

For every relaxation case, the program records `D(t)` after every sweep.

The experiment produces exploratory plots showing:

- the initial and final spatial states;
- the independent `D(t)` relaxation histories; and
- the final occupation-count distribution from the longest selected run.

Independent cases may be executed serially in the main process or concurrently using `ProcessPoolExecutor`. When more than one worker is requested, each worker constructs its own pristine initial lattice and uses its own random-number seed.

The Numba relaxation kernel is warmed before the timed calculation. In multiprocessing mode, it is warmed separately in each worker process.

### 2. Equilibrium occupation-bin sampling

A separate lattice is initialized, evolved through a chosen equilibration period, and then sampled at fixed sweep intervals.

The relaxation transient is not stored. Sampling begins only after the explicitly selected equilibration period.

Each saved equilibrium observation contains:

- absolute sweep number;
- `D_t`, the total-variation distance from geometric equilibrium;
- occupation-bin counts `N_0`, `N_1`, ...; and
- an overflow count for occupations above `max_recorded_n`.

The raw measurements are written to:

```text
equilibrium_bin_counts.csv
```

The CSV is intended to support later statistical analysis without rerunning the more expensive Monte Carlo simulation.

Possible analyses include:

- mean occupation-bin counts;
- variances and normalized fluctuations;
- Fano factors;
- autocorrelation;
- effective sample size; and
- comparisons with theoretical equilibrium expectations.

`max_recorded_n` limits only the individually stored occupation columns. It does **not** truncate the calculation of `D(t)`. An explicit overflow count also ensures that sites with unexpectedly high occupation are not silently lost.

### 3. Equilibrium occupation-bin ratio diagnostic

The equilibrium-sampling experiment provides a direct comparison between observed occupation counts and geometric theory:

```text
R_n = <N_n>_observed / N_n_theory
```

where

```text
N_n_theory = M * p_n
```

Thus:

```text
R_n = 1
```

represents agreement between the sampled mean occupation-bin count and the theoretical equilibrium expectation.

The diagnostic:

- uses the complete saved equilibrium sampling record;
- displays a horizontal reference line at `R_n = 1`;
- normalizes the ordinary standard error of each sampled bin count by its theoretical count;
- distinguishes the principal occupation bins from the sparse high-`n` tail; and
- retains every occupation bin observed at least once.

The cutoff between the main bins and sparse tail is a **visual boundary only**. It does not discard tail observations.

The displayed error bars are ordinary standard errors and are **not corrected for serial autocorrelation**. Temporal correlation remains a separate statistical-analysis question.

### 4. Small-system microstate sampling

A separate experiment uses a deliberately small finite system so that complete microstates can be recorded and examined directly.

After equilibration, the program saves the complete lattice microstate at each sampling time. It then determines:

- the distinct observed microstates and their frequencies;
- occupation macrostates expressed as `(N_0, N_1, ..., N_Q)`;
- the frequencies of those macrostates; and
- the observed one-site occupation probabilities `P_n`.

This experiment provides a direct connection between finite-system microstates, occupation-number macrostates, and the single-site probability distribution.

It also performs consistency checks verifying conservation of `Q`, correct site counts, nonnegative occupations, normalization of `P_n`, and the expected mean occupation `Q/M`.

## Selecting an experiment

The program is controlled near the bottom of `equilibrium_sampling.py` through `main()`.

Change:

```python
experiment = "equilibrium_sampling"
```

to one of:

```text
"relaxation"
"equilibrium_sampling"
"microstate_sampling"
```

Only the selected experiment is run.

## Main user-adjustable controls

The detailed configuration is kept inside the function for each experiment.

Important controls include:

```text
Lx
Ly
Q
num_sweeps
num_workers
equilibration_sweeps
sample_interval_sweeps
num_equilibrium_samples
max_recorded_n
diagnostic_cutoff_n
```

Their roles are:

- `Lx`, `Ly`, and `Q` determine the system size and mean occupation `rho = Q/M`.
- `num_sweeps` specifies the durations of the independent relaxation experiments.
- `num_workers` determines how many independent relaxation cases may execute concurrently.
- `equilibration_sweeps` determines how much transient evolution occurs before equilibrium measurements are saved.
- `sample_interval_sweeps` determines the sweep separation between saved equilibrium observations.
- `num_equilibrium_samples` determines the length of the saved equilibrium time series.
- `max_recorded_n` controls stored equilibrium occupation columns only and does not truncate `D(t)`.
- `diagnostic_cutoff_n` visually separates the main occupation bins from the sparse tail without discarding tail data.

The small-system experiment has its own lattice dimensions, `Q`, equilibration period, sample spacing, and number of samples.

## Requirements

- Python 3.10 or newer recommended
- NumPy
- Matplotlib
- Numba

The program also uses Python standard-library modules including:

```text
concurrent.futures
time
```

If a `requirements.txt` file is present:

```bash
python -m pip install -r requirements.txt
```

Otherwise the direct external dependencies can be installed with:

```bash
python -m pip install numpy matplotlib numba
```

## Running the simulation

Run:

```bash
python equilibrium_sampling.py
```

The experiment selected in `main()` will execute.

Large lattices and long runs can require substantial memory and runtime. For a quick functional check, reduce the lattice dimensions, sweep counts, or number of equilibrium samples.

Numba compiles the numerical kernels on first use within a Python process, so the first call includes JIT-compilation overhead.

## Reproducibility and consistency checks

The experiments use fixed random seeds and perform runtime assertions that check important invariants.

Depending on the experiment, these include:

- lattice shape and size remain unchanged;
- total energy quanta remain equal to `Q`;
- no site has negative occupation;
- relaxation histories contain the expected number of measurements;
- each saved equilibrium observation accounts for all `M` sites, including overflow;
- sampled microstates conserve `Q`; and
- calculated one-site probabilities are correctly normalized and reproduce the expected mean occupation.

Changing lattice size, seed values, worker configuration, or other experimental parameters can change individual trajectories while preserving the statistical behavior under study.

## Generated data

The equilibrium-sampling experiment generates:

```text
equilibrium_bin_counts.csv
```

Because this file can be recreated by running the simulation, it is a natural candidate for exclusion through `.gitignore`.

If a particular dataset becomes important to the study record, it can instead be renamed descriptively and committed deliberately rather than treating the automatically generated CSV as permanent source material.

## Notes on interpretation

The simulation is intended as a computational study of statistical-mechanical behavior rather than a general-purpose physics package.

Several distinctions are important:

- `D(t)` measures agreement of an instantaneous occupation distribution with the theoretical geometric distribution.
- A small `D(t)` indicates distributional agreement but does not, by itself, establish statistical independence between measurements.
- The `R_n` diagnostic tests equilibrium occupation-bin means against theory bin by bin.
- Sparse high-occupation bins require care because their theoretical expected counts are small and normalized fluctuations may consequently become large.
- Error bars in the current `R_n` diagnostic are ordinary sample standard errors; autocorrelation corrections require separate analysis.
- The small-system experiment examines complete microstates and occupation macrostates, a different question from studying only the one-site equilibrium distribution.

These distinctions are deliberate. Relaxation toward equilibrium, equilibrium distributional agreement, finite-size fluctuations, temporal independence, and microstate counting are related but nonidentical statistical-mechanics questions.

## Repository organization

The project currently centers on:

```text
README.md
equilibrium_sampling.py
```

The equilibrium experiment may additionally generate:

```text
equilibrium_bin_counts.csv
```

Other analysis scripts or deliberately preserved datasets can be added as the study develops.

## Project status

This is an evolving computational study.

The current program separates three complementary investigations: relaxation toward equilibrium, long-run equilibrium occupation sampling, and finite-system microstate sampling. Raw equilibrium measurements are retained separately from more detailed statistical analysis so that expensive simulation results can be examined repeatedly as additional diagnostics are developed.
