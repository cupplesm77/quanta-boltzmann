# 2-D Statistical-Mechanics Relaxation and Equilibrium Sampling

This project simulates the random exchange of discrete energy quanta among sites on a two-dimensional lattice. It is an informal computational study of relaxation toward equilibrium, equilibrium occupation statistics, finite-size fluctuations, and time-series sampling.

Two implementations are included:

- `two_d_relaxation_equilibrium_sampling.py` - the original single-process implementation.
- `relaxation_equilibrium_sampling_multiprocessing.py` - a multiprocessing version that can run independent relaxation cases concurrently and includes an additional equilibrium occupation-bin diagnostic.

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

The exchange is global rather than restricted to nearest neighbors. One **sweep** is defined as `M` attempted updates.

For this exchange rule, the equilibrium single-site occupation distribution is geometric:

```text
p_n = [1 / (1 + rho)] * [rho / (1 + rho)]^n
```

For the frequently used case `rho = 1`,

```text
p_n = 1 / 2^(n + 1)
```

The code measures approach to equilibrium with the total-variation distance `D(t)` between the observed occupation distribution and the theoretical geometric distribution. The exact theoretical probability in the unobserved high-occupation tail is included in this calculation.

## Experiments

### 1. Independent relaxation histories

Each selected duration begins from the same deterministic, low-disorder initial lattice but uses an independent random-number seed. This allows runs of different lengths to be compared without one run inheriting the history of another.

For each case the program records `D(t)` after every sweep and produces exploratory plots showing:

- the initial and final spatial states;
- the independent `D(t)` relaxation histories; and
- the final occupation-count distribution.

### 2. Equilibrium-fluctuation sampling

A separate lattice is initialized independently, evolved through a chosen equilibration period, and then sampled at fixed sweep intervals.

Each saved equilibrium observation contains:

- absolute sweep number;
- `D_t`, the total-variation distance from geometric equilibrium;
- occupation-bin counts `N_0`, `N_1`, ...; and
- an overflow count for occupations above `max_recorded_n`.

The resulting raw measurements are written to:

```text
equilibrium_bin_counts.csv
```

The CSV is intended to support later analysis of quantities such as mean occupation-bin counts, variances, Fano factors, autocorrelation, and effective sample size without rerunning an expensive simulation.

`max_recorded_n` limits only the individually stored CSV occupation columns. It does **not** truncate the calculation of `D(t)`.

### 3. Equilibrium occupation-bin ratio diagnostic

The multiprocessing implementation also provides a direct comparison of observed equilibrium occupation counts with geometric theory:

```text
R_n = <N_n>_observed / N_n_theory
```

where

```text
N_n_theory = M * p_n
```

Thus `R_n = 1` represents agreement between the sampled mean count and the theoretical equilibrium expectation.

The diagnostic:

- uses the complete saved equilibrium sampling record;
- displays a horizontal reference line at `R_n = 1`;
- normalizes the ordinary standard error of each sampled bin count by its theoretical count; and
- visually distinguishes the main occupation bins from the sparse high-`n` tail without discarding observed tail bins.

The displayed error bars are ordinary standard errors and are **not** corrected for serial autocorrelation. Autocorrelation remains a separate statistical-analysis question.

## Two program versions

### Single-process version

```text
two_d_relaxation_equilibrium_sampling.py
```

This version runs the independent relaxation cases sequentially. It is useful for studying the simulation logic in its simpler form and for smaller experiments.

### Multiprocessing version

```text
relaxation_equilibrium_sampling_multiprocessing.py
```

This version uses Python's `ProcessPoolExecutor` to distribute independent relaxation cases among worker processes. Each worker constructs its own pristine initial lattice and uses its own random-number seed. The Numba relaxation kernel is warmed in each worker process before the timed calculation.

Because the independent relaxation experiments do not depend on one another, they are naturally suited to process-level parallelism. The number of worker processes is controlled by `num_workers`.

The equilibrium-sampling experiment itself remains a single evolving lattice because successive samples belong to one continuous equilibrium trajectory.

## Requirements

- Python 3.10 or newer recommended
- NumPy
- Matplotlib
- Numba

The multiprocessing implementation also uses Python standard-library modules including `concurrent.futures` and `time`.

If a `requirements.txt` file is present, install the direct dependencies with:

```bash
python -m pip install -r requirements.txt
```

Otherwise:

```bash
python -m pip install numpy matplotlib numba
```

## Running the simulations

Single-process version:

```bash
python two_d_relaxation_equilibrium_sampling.py
```

Multiprocessing version:

```bash
python relaxation_equilibrium_sampling_multiprocessing.py
```

Large lattices and long sweep counts can require substantial memory and runtime. For a quick functional check, use a smaller lattice, fewer sweeps, and fewer equilibrium samples.

Numba compiles the numerical kernels on first use within each Python process, so the first call includes JIT-compilation overhead. The programs warm the relaxation kernel before timing the main relaxation calculations; multiprocessing workers warm their own compiled kernel independently.

## Main user-adjustable controls

The experiment configuration is kept near the beginning of `main()` in each program. Important controls include:

```text
Lx
Ly
Q
num_sweeps
equilibration_sweeps
sample_interval_sweeps
num_equilibrium_samples
max_recorded_n
```

The multiprocessing version additionally provides:

```text
num_workers
equilibrium_sampling_flag
diagnostic_cutoff_n
```

Keep these distinctions in mind:

- `Lx`, `Ly`, and `Q` determine system size and mean occupation `rho = Q/M`.
- `num_sweeps` specifies the durations of the independent relaxation experiments.
- `equilibration_sweeps` determines how much transient evolution occurs before equilibrium measurements are saved.
- `sample_interval_sweeps` sets the temporal separation between saved equilibrium observations.
- `num_equilibrium_samples` determines the length of the saved equilibrium time series.
- `max_recorded_n` controls CSV storage columns only and does not truncate `D(t)`.
- `num_workers` controls how many independent relaxation cases may execute concurrently in the multiprocessing version.
- `diagnostic_cutoff_n` is a visual boundary between the main occupation bins and the sparse tail; it does not discard tail data.

## Reproducibility and consistency checks

The programs use fixed random seeds and perform runtime assertions that check important invariants, including:

- lattice shape and size remain unchanged;
- total energy quanta remain equal to `Q`;
- no site has negative occupation;
- relaxation histories contain the expected number of measurements; and
- each saved equilibrium row accounts for all `M` sites, including overflow.

Changing lattice size, run order, seed values, worker configuration, or random-number implementation can change exact trajectories while preserving the expected statistical behavior.

## Generated data

`equilibrium_bin_counts.csv` is generated by the program and can be recreated from a simulation run. It is therefore a natural candidate for exclusion through `.gitignore`.

If a particular dataset is important to a study record, rename it descriptively and commit it deliberately rather than treating the automatically generated CSV as permanent source material.

## Notes on interpretation

The simulation is intended as a computational study of statistical-mechanical behavior rather than a general-purpose physics package.

In particular:

- `D(t)` measures agreement of the instantaneous occupation distribution with the theoretical geometric distribution.
- A small `D(t)` indicates distributional agreement but does not, by itself, establish statistical independence between measurements.
- The `R_n` diagnostic tests equilibrium occupation-bin means against theory bin by bin.
- Sparse high-occupation bins require care because their theoretical expected counts are small and their normalized fluctuations can be large.
- Error bars in the current `R_n` diagnostic are ordinary sample standard errors; autocorrelation corrections require separate analysis.

These distinctions are deliberate because relaxation, equilibrium distributional agreement, finite-size fluctuations, and temporal independence are related but nonidentical questions.

## Repository organization

The project currently centers on the two simulation implementations:

```text
README.md
two_d_relaxation_equilibrium_sampling.py
relaxation_equilibrium_sampling_multiprocessing.py
```

A generated equilibrium-data file may also appear after running an equilibrium-sampling experiment:

```text
equilibrium_bin_counts.csv
```

If this project is placed inside a larger repository, merge repository-level files such as `README_old.md`, `LICENSE`, `.gitignore`, and `requirements.txt` deliberately rather than replacing existing parent files automatically.

## Project status

This is an evolving computational study. The simulation separates data generation from more detailed statistical analysis so that expensive equilibrium runs can be preserved and examined repeatedly as additional diagnostics are developed.
