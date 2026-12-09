# Copilot Experiment Examples

This guide gives a practical starting configuration for each of the three experiments in `equilibrium_sampling.py`. The examples are deliberately smaller than the main research runs so a reader can confirm that the program works, understand the output, and then scale the experiment deliberately.

## Before running an example

Near the bottom of `equilibrium_sampling.py`, `main()` contains:

```python
experiment = "equilibrium_sampling"
```

Set that string to one of:

```text
"relaxation"
"equilibrium_sampling"
"microstate_sampling"
```

The detailed parameters for each experiment are located inside its corresponding function:

```text
run_relaxation_experiment()
run_equilibrium_experiment()
run_microstate_experiment()
```

Run the selected experiment with:

```bash
python equilibrium_sampling.py
```

A sweep is `M = Lx * Ly` attempted single-quantum transfers.

## Example 1: Relaxation toward equilibrium

### Purpose

Use this experiment to watch an initially uniform, low-disorder lattice approach the theoretical geometric occupation distribution. The program records the total-variation distance `D(t)` after every sweep and compares several independent run durations.

### Suggested starter configuration

In `run_relaxation_experiment()`, use:

```python
Lx = 100
Ly = 100
M = Lx * Ly
Q = M
rho = Q / M

num_sweeps = [1, 2, 5, 10, 20, 50]
num_workers = 1
```

Then select:

```python
experiment = "relaxation"
```

### What this run demonstrates

Because `Q = M`, the mean occupation is:

```text
rho = Q/M = 1
```

The deterministic initial state places one quantum at every site. Each entry in `num_sweeps` starts from that same pristine state but follows an independent random trajectory.

The experiment reports:

- runtime for each case;
- `D(0)` and the final `D(t)`;
- time per sweep; and
- total batch wall time.

It also displays:

- the initial lattice and the final lattice from each independent case;
- one `D(t)` history for each case; and
- the final occupation-count distribution from the longest run.

### First questions to ask

- Does `D(t)` fall rapidly from the ordered initial condition?
- At approximately what sweep count does the decline become dominated by finite-system fluctuations?
- How similar are the final occupation-count distribution and the theoretical geometric distribution?

After the serial run works, multiprocessing can be tested by increasing `num_workers`, but it should not exceed the number of relaxation cases being run.

## Example 2: Equilibrium occupation-bin sampling

### Purpose

Use this experiment to discard an explicit equilibration period and then measure equilibrium occupation counts at fixed sweep intervals. It is the appropriate starting point for studying bin means, fluctuations, autocorrelation, effective sample size, and the ratio diagnostic:

```text
R_n = mean observed N_n / theoretical N_n
```

### Suggested starter configuration

In `run_equilibrium_experiment()`, use:

```python
Lx = 100
Ly = 100
M = Lx * Ly
Q = M
rho = Q / M

diagnostic_cutoff_n = 7
equilibration_sweeps = 50
sample_interval_sweeps = 5
num_equilibrium_samples = 500
max_recorded_n = 30
```

Then select:

```python
experiment = "equilibrium_sampling"
```

### What this run demonstrates

The lattice first evolves for `equilibration_sweeps` without saving measurements. The same isolated lattice is then sampled every `sample_interval_sweeps` sweeps.

Each saved observation includes:

- the absolute sweep number;
- `D_t`;
- occupation counts `N_0`, `N_1`, ...; and
- an overflow count for sites above `max_recorded_n`.

The experiment writes:

```text
equilibrium_bin_counts.csv
```

It also displays the occupation-bin ratio diagnostic. Values near:

```text
R_n = 1
```

indicate agreement between the sampled mean bin count and the geometric equilibrium expectation. Filled markers identify the main bins, while open markers identify the sparse tail beyond `diagnostic_cutoff_n`.

The error bars are ordinary standard errors on the `R_n` scale. They are not corrected for serial autocorrelation.

### First questions to ask

- Are the well-populated low-`n` bins centered near `R_n = 1`?
- Where does the high-`n` tail become sparse and visibly noisy?
- Is the chosen sampling interval large enough to reduce strong temporal correlation?
- Does the overflow count remain acceptably small or zero?

For a longer study, increase `num_equilibrium_samples` before enlarging the lattice. This gives a longer time series while keeping the first analysis manageable.

## Example 3: Small-system microstate sampling

### Purpose

Use this experiment to connect complete finite-system microstates with occupation macrostates and one-site probabilities. The deliberately small system allows repeated visits to individual states to be observed directly.

### Suggested starter configuration

The current values in `run_microstate_experiment()` already form a useful example:

```python
Lx = 1
Ly = 5
M = Lx * Ly
Q = 3

equilibration_sweeps = 50
sample_interval_sweeps = 1
num_samples = 10_000
```

Then select:

```python
experiment = "microstate_sampling"
```

### What this run demonstrates

Each saved sample is the complete flattened lattice microstate. The analysis then reports:

- distinct observed microstates and their frequencies;
- occupation macrostates `(N_0, N_1, ..., N_Q)` and their frequencies; and
- observed one-site probabilities `P_n`.

The experiment checks that:

- every saved microstate contains exactly `Q` quanta;
- all site occupations are nonnegative;
- every macrostate accounts for all `M` sites;
- `sum(P_n) = 1`; and
- the mean occupation reconstructed from `P_n` is `Q/M`.

### First questions to ask

- How many distinct microstates are observed?
- Which occupation macrostates occur most frequently?
- How does macrostate frequency reflect the number of compatible microstates?
- Do the measured `P_n` values reproduce the required normalization and mean occupation?

This experiment is intentionally small. Enlarging `M` or `Q` quickly increases the number of possible microstates and makes the printed state tables less compact.

## Scaling up carefully

Once a starter case runs successfully, change one experimental factor at a time:

1. Increase the number of sweeps or samples.
2. Increase the lattice dimensions if lower finite-size noise is needed.
3. Reconsider the equilibration period.
4. Reconsider the spacing between equilibrium samples.
5. Preserve the seed and other parameters when making controlled comparisons.

Large lattices, long histories, and multiple worker processes can require substantial memory. The starter configurations are learning and verification cases, not final production settings.
