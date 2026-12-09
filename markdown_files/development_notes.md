# StatMech Simulation: Development Notes

These notes record the current state of the simulation and distinguish completed work from open investigations. The program now contains three selectable experiments in `equilibrium_sampling.py`:

```text
relaxation
equilibrium_sampling
microstate_sampling
```

## Current model

The lattice contains:

```text
M = Lx * Ly
```

sites and a conserved total of `Q` discrete energy quanta. The mean occupation is:

```text
rho = Q/M
```

One attempted update selects a donor site uniformly. If the donor is occupied, it transfers one quantum to a uniformly selected receiver, provided the two sites differ. Transfers are global rather than nearest-neighbor.

One sweep is `M` attempted updates.

The large-system equilibrium single-site occupation law is geometric:

```text
p_n(eq) = [1/(1+rho)] * [rho/(1+rho)]^n
```

For `rho = 1`:

```text
p_n(eq) = 1 / 2^(n+1)
```

## Completed development

### Time measured in sweeps

Simulation duration is expressed in sweeps rather than raw update counts. This makes comparisons between lattice sizes more meaningful because each sweep represents one attempted update per site.

### Quantitative distance from equilibrium

The program calculates total-variation distance:

```text
D(t) = (1/2) * sum_n |p_n(t) - p_n(eq)|
```

The exact theoretical probability above the largest observed occupation is included. `D(t)` measures distributional agreement, not independence between samples.

### Independent relaxation histories

The relaxation experiment now:

- begins every case from the same deterministic, low-disorder initial lattice;
- gives each case an independent random seed;
- records `D(t)` after every sweep;
- supports serial execution or `ProcessPoolExecutor` multiprocessing;
- reports runtime and time per sweep; and
- plots spatial states, relaxation histories, and the final occupation spectrum.

### Explicit equilibrium sampling

The equilibrium experiment now separates equilibration from measurement. It discards a user-selected number of equilibration sweeps, then samples the same evolving lattice at fixed sweep intervals.

Each observation records:

```text
sweep, D_t, N_0, N_1, ..., overflow
```

The results are written to:

```text
equilibrium_bin_counts.csv
```

`max_recorded_n` limits stored occupation columns only. It does not truncate the calculation of `D(t)`, and an explicit overflow count prevents silent loss of highly occupied sites.

### Equilibrium ratio diagnostic

The program compares sampled mean occupation counts with theory using:

```text
R_n = mean observed N_n / theoretical N_n
```

where:

```text
theoretical N_n = M * p_n(eq)
```

The diagnostic:

- uses the complete saved equilibrium record;
- includes a reference line at `R_n = 1`;
- displays ordinary standard errors normalized by the theoretical count;
- distinguishes principal bins from the sparse high-`n` tail; and
- retains every bin observed at least once.

The cutoff between main bins and tail bins is visual only. The present error bars are not corrected for serial autocorrelation.

### Small-system microstate sampling

The third experiment saves complete microstates for a deliberately small finite system. It counts:

- distinct observed microstates;
- occupation macrostates `(N_0, N_1, ..., N_Q)`;
- frequencies of those states; and
- observed one-site probabilities `P_n`.

Consistency checks verify conservation of `Q`, nonnegative occupations, correct site counts, normalization of `P_n`, and the mean occupation `Q/M`.

### Type annotations and numerical kernels

NumPy array annotations use `numpy.typing.NDArray` where they add useful dtype information. The time-critical numerical routines remain compiled with Numba `@njit`.

## Current interpretation

Several related questions must remain distinct:

- **Relaxation:** How does an ordered initial state approach equilibrium statistics?
- **Distributional agreement:** Does an instantaneous or averaged occupation distribution agree with geometric theory?
- **Finite-size fluctuation:** How strongly do measured bin counts vary around their expectations?
- **Temporal independence:** How correlated are measurements separated by a chosen number of sweeps?
- **State counting:** How are complete microstates, occupation macrostates, and one-site probabilities related?

Equilibrium is statistical, not static. Individual occupancies continue to change even after aggregate statistics become stationary.

## Open investigations

### Autocorrelation and effective sample size

The next major equilibrium-sampling question is whether measurements separated by `sample_interval_sweeps` can be treated as approximately independent.

Useful follow-up work includes:

- estimating the autocorrelation function for selected `N_n` time series;
- estimating integrated autocorrelation times;
- calculating effective sample sizes; and
- replacing ordinary standard errors with autocorrelation-aware uncertainty estimates where appropriate.

### Equilibration period

The equilibration period is now an explicit experimental choice rather than a hidden plotting decision. It should be justified from relaxation behavior, including the stationary region of `D(t)` and possibly other observables.

### Initial-condition dependence

Repeat relaxation experiments from substantially different initial states, such as:

- nearly uniform;
- highly concentrated;
- random; and
- spatially clustered.

Convergence toward the same equilibrium statistics would test loss of memory of the initial condition.

### Lattice-size scaling

Vary `Lx`, `Ly`, and `M` systematically and measure relaxation in sweeps. This can reveal how the relaxation time and finite-size noise floor depend on system size for the present global-exchange dynamics.

### Early-time shape of D(t)

The early relaxation curve may contain more than one regime. The immediate loss of the specially ordered initial state could produce a fast transient followed by slower convergence toward the geometric distribution.

Future work could:

- record `D(t)` at sub-sweep resolution;
- average independent histories;
- compare exponential, stretched-exponential, and multiple-timescale descriptions; and
- inspect residuals rather than assuming a single functional form.

Candidate forms include:

```text
D(t) = A * exp(-t/tau)
D(t) = A * exp[-(t/tau)^beta]
D(t) = A * exp(-t/tau_1) + B * exp(-t/tau_2)
```

### Finite-system theory comparison

The small-system experiment can be extended from empirical bookkeeping to exact comparison with finite-system combinatorics. That would clarify the relationship among equally likely microstates, macrostate multiplicity, and the large-system geometric limit.

## Practical next steps

A sensible sequence is:

1. Analyze autocorrelation in the saved equilibrium-bin time series.
2. Estimate effective sample sizes for several important occupation bins.
3. Revisit the `R_n` uncertainties using the correlation results.
4. Compare relaxation from different initial conditions.
5. Study lattice-size scaling.
6. Develop exact finite-system comparisons for the microstate experiment.

## Working notation

Use compact ASCII notation in Markdown development notes:

```text
M = Lx * Ly
rho = Q/M
p_n(t)
p_n(eq)
p_n(eq) = [1/(1+rho)] * [rho/(1+rho)]^n
D(t) = (1/2) * sum_n |p_n(t) - p_n(eq)|
R_n = mean observed N_n / theoretical N_n
```

This keeps both raw and rendered Markdown readable while preserving the mathematical meaning.
