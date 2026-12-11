"""Simulate relaxation and equilibrium fluctuations on a 2-D Einstein solid.

The lattice contains ``M = Lx * Ly`` sites and a conserved total of ``Q``
discrete energy quanta. A Monte Carlo update selects a donor site uniformly;
when the donor is occupied, one quantum is transferred to a uniformly selected
receiver. Donor and receiver may be anywhere on the lattice, so the model has
global (mean-field) rather than nearest-neighbor exchange.

The script provides three independent experiments selected in ``main()``:

1. Independent relaxation runs of several durations, recording the
   total-variation distance D(t) after every sweep.
2. One long equilibrium run, recording occupation-bin counts at fixed sweep
   intervals for later fluctuation and autocorrelation analysis.
3. A small-system microstate experiment that records complete microstates,
   constructs occupation macrostates, and measures the one-site probabilities P_n.

Raw equilibrium observations are written to ``equilibrium_bin_counts.csv``.
Statistical analysis is intentionally kept outside this simulation so these
results can be reanalyzed without repeating the expensive Monte Carlo run.

Notes
-----
A sweep is defined as ``M`` attempted single-quantum transfers. Random seeds
are fixed for reproducibility. The primary numerical kernels use Numba's
``@njit`` decorator and therefore incur compilation overhead on their first
call in a Python process. Independent relaxation cases run directly in the
main process when ``num_workers == 1`` and use ``ProcessPoolExecutor`` only
when more than one worker is requested.
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from matplotlib.lines import Line2D
from numba import njit
from concurrent.futures import ProcessPoolExecutor
from time import perf_counter

boltz_seed = 78781


import numpy.typing as npt


@njit
def run_simulation_with_snapshots(
        boltz_array: npt.NDArray[np.int64],
        snapshot_iterations: npt.NDArray[np.int64],
        seed: int = boltz_seed,
):
    """
    Simulate random energy quanta exchange on a 2D lattice with snapshot logging.

    This function models the relaxation of an isolated system of discrete
    harmonic oscillators (an Einstein solid) toward statistical equilibrium.
    At each iteration, energy is conserved through pairwise random exchange:
    a donor site is chosen uniformly at random and, if it possesses at least
    one quantum (E >= 1), transfers one quantum to a randomly chosen receiver
    site. Over many iterations, random exchanges maximize system entropy and
    drive the single-site occupancy distribution toward the Boltzmann
    (geometric) distribution.

    Parameters
    ----------
    boltz_array : numpy.ndarray
        2D integer array of shape (Lx, Ly) representing the initial lattice
        microstate, where each element stores the number of energy quanta at
        that site. This array is modified in-place during the simulation.
    snapshot_iterations : numpy.ndarray
        1D integer array of strictly increasing iteration counts (1-based)
        at which to record snapshots of the 2D lattice configuration.
    seed : int, optional
        Seed for the random number generator to ensure reproducible
        simulation trajectories. Default is `boltz_seed`.

    Returns
    -------
    boltz_array : numpy.ndarray
        The modified 2D lattice array representing the final microstate of the
        system after the last requested iteration.
    snapshots : numpy.ndarray
        3D integer array of shape (N, Lx, Ly), where N is the number of
        requested checkpoints, containing copies of the 2D lattice state
        captured at each iteration in `snapshot_iterations`.

    Notes
    -----
    - Physical Conservation: Total quanta Q = sum(boltz_array) and lattice
      size M = Lx * Ly are strictly conserved throughout the simulation.
    - Global Exchange: Energy transfers occur between any two sites across
      the entire lattice (mean-field interaction), rather than strictly nearest
      neighbors, enabling rapid mixing and relaxation toward equilibrium.
    """
    np.random.seed(seed)

    # flat is a view of the same data, not a separate physical system.
    # This preserves the original global-transfer dynamics.
    flat = boltz_array.ravel()
    array_length = flat.size

    snapshots = np.empty(
        (snapshot_iterations.size, boltz_array.shape[0], boltz_array.shape[1]),
        dtype=boltz_array.dtype,
    )

    snapshot_index = 0
    final_iteration = snapshot_iterations[-1]

    for iteration in range(1, final_iteration + 1):
        index1 = np.random.randint(array_length)

        # A transfer is possible only if the source site is occupied.
        if flat[index1] > 0:
            index2 = np.random.randint(array_length)

            # Do nothing if both indices refer to the same site.
            if index2 != index1:
                flat[index1] -= 1
                flat[index2] += 1

        if iteration == snapshot_iterations[snapshot_index]:
            snapshots[snapshot_index, :, :] = boltz_array
            snapshot_index += 1
            if snapshot_index == snapshot_iterations.size:
                break

    return boltz_array, snapshots


def initialize_boltzmann(Q, Lx, Ly):
    """
    Distribute energy quanta across a 2D lattice in a uniform, low-entropy state.

    Calculates the base number of quanta per site q = Q // M and remainder
    r = Q % M for a lattice of total size M = Lx * Ly. Every site receives at
    least q quanta, and the remaining r quanta are dispersed as evenly as
    possible across the lattice sites. This creates a deterministic, minimally
    disordered initial configuration for studying relaxation toward statistical
    equilibrium.

    Parameters
    ----------
    Q : int
        Total number of discrete energy quanta to distribute across the lattice.
    Lx : int
        Number of lattice rows (dimension along the first axis).
    Ly : int
        Number of lattice columns (dimension along the second axis).

    Returns
    -------
    boltzmann : numpy.ndarray
        2D integer array of shape (Lx, Ly) and dtype `numpy.int64` representing
        the initial lattice microstate with sum(boltzmann) == Q.

    Notes
    -----
    - Statistical Mechanics Context: Initializing the system with a nearly
      uniform distribution (minimal variance in local energy) establishes a
      low-entropy microstate. As the simulation runs, random exchanges increase
      entropy until the single-site occupancies reach the Boltzmann (geometric)
      distribution.
    - Uniform Remainder Spacing: When Q is not an exact multiple of M, the r
      excess quanta are assigned to flattened 1D indices `(k * M) // r` for
      `k = 0, 1, ..., r - 1`, ensuring balanced spatial dispersal across the
      lattice.
    """
    # Count the number of oscillators, M = Lx * Ly .
    M: int = Lx * Ly

    # Divide the Q energy quanta among the M oscillators as evenly as possible.
    q, r = divmod(Q, M)

    # Give every oscillator q quanta using np.full().
    boltzmann: npt.NDArray[np.int64] = np.full((Lx, Ly), q, dtype=np.int64)

    # Spread any remaining quanta approximately uniformly using a flat view.
    if r > 0:
        # If there are r quanta left over, use ravel() to treat the 2-D lattice as a simple 1-D sequence of sites.
        flat = boltzmann.ravel()
        # Choose r roughly evenly spaced sites and give each one additional quantum.
        indices = (np.arange(r) * M) // r
        flat[indices] += 1

    assert boltzmann.sum() == Q

    return boltzmann


def equilibrium_dist(boltz_array, rho):
    """Calculate total-variation distance from geometric equilibrium.

    Parameters
    ----------
    boltz_array : numpy.ndarray
        Integer lattice whose entries are site occupation numbers. The array is
        read only and may have any shape.
    rho : float
        Mean occupation ``Q / M``. It determines the equilibrium geometric
        distribution ``p_n = (1 / (1 + rho)) * (rho / (1 + rho))**n``.

    Returns
    -------
    float
        Total-variation distance between the measured occupation-frequency
        distribution and the infinite-support geometric distribution. The
        exact theoretical tail above the largest observed occupation is
        included in the result.
    """

    # counts : numpy.ndarray, 1-D integer array, shape (K + 1,)
    #     Occupation histogram of the lattice, where K is the largest
    #     occupation number currently present in boltz_array.
    #     counts[n] is the number of lattice sites containing exactly n quanta.
    counts = np.bincount(boltz_array.ravel())

    # p_measured : numpy.ndarray, 1-D float array, shape (K + 1,)
    #     Measured probability distribution of site occupations.
    #     p_measured[n] is the fraction of all lattice sites containing
    #     exactly n quanta. Its entries sum to 1.
    p_measured = counts / boltz_array.size

    # n : numpy.ndarray, 1-D integer array, shape (K + 1,)
    #     Occupation-number values corresponding to the histogram bins:
    #     n = [0, 1, 2, ..., K].
    n = np.arange(counts.size)

    # ratio : float scalar
    #     Geometric-distribution ratio rho / (1 + rho).
    #     For rho >= 0, 0 <= ratio < 1.
    ratio = rho / (1.0 + rho)

    # p_equilibrium : numpy.ndarray, 1-D float array, shape (K + 1,)
    #     Theoretical geometric equilibrium probabilities evaluated for
    #     the occupation numbers n = 0, 1, ..., K.
    #     p_equilibrium[n] is the theoretical probability that a site
    #     contains exactly n quanta.
    p_equilibrium = (1.0 / (1.0 + rho)) * ratio**n

    # equilibrium_tail : float scalar
    #     Total theoretical equilibrium probability for occupation numbers
    #     greater than K, where K is the largest occupation currently
    #     observed in boltz_array.
    #     Since counts.size = K + 1, this is
    #         sum_{n=K+1}^infinity p_n = ratio**(K + 1).
    equilibrium_tail = ratio**counts.size

    # Return value : float scalar
    #     Total-variation distance D(t) between the measured occupation
    #     distribution and the full infinite-support geometric equilibrium
    #     distribution. The first term compares occupations 0 through K;
    #     equilibrium_tail accounts exactly for all occupations above K,
    #     for which the measured probability is zero.
    return 0.5 * (
        np.abs(p_measured - p_equilibrium).sum()
        + equilibrium_tail
    )


@njit
def run_relaxation_history(boltz_array, total_sweeps, seed, rho):
    """Run one relaxation experiment and record D(t) after every sweep.

    Parameters
    ----------
    boltz_array : numpy.ndarray
        Initial integer lattice. It is modified in place and returned in its
        final state.
    total_sweeps : int
        Number of sweeps to simulate. One sweep equals one attempted update per
        lattice site, or ``boltz_array.size`` attempted transfers.
    seed : int
        Random-number seed for this independent trajectory.
    rho : float
        Conserved mean occupation ``Q / M`` used to construct the theoretical
        geometric equilibrium distribution.

    Returns
    -------
    boltz_array : numpy.ndarray
        Final lattice microstate after ``total_sweeps`` sweeps.
    distances : numpy.ndarray
        One-dimensional float array of length ``total_sweeps + 1``. Element 0
        is D(0); element ``s`` is the distance after sweep ``s``.

    Notes
    -----
    The distance calculation is written explicitly inside this Numba kernel.
    Calling the separate Python helper would prevent the complete time-critical
    loop from remaining straightforwardly JIT compiled.
    """
    # Seed inside the compiled routine so a run is reproducible in isolation.
    np.random.seed(seed)
    flat = boltz_array.ravel()
    M = flat.size
    distances = np.empty(total_sweeps + 1, dtype=np.float64)

    # D(0): exact initial condition.
    # Inline the distance calculation so this time-critical loop remains JIT compiled.
    max_n = flat.max()
    counts = np.zeros(max_n + 1, dtype=np.int64)
    for value in flat:
        counts[value] += 1
    ratio = rho / (1.0 + rho)
    prefactor = 1.0 / (1.0 + rho)
    distance = 0.0
    for n in range(counts.size):
        p_measured = counts[n] / M
        p_equilibrium = prefactor * ratio**n
        distance += abs(p_measured - p_equilibrium)
    distance += ratio**counts.size
    distances[0] = 0.5 * distance

    for sweep in range(1, total_sweeps + 1):
        # One sweep = M attempted updates.
        for _ in range(M):
            index1 = np.random.randint(M)
            if flat[index1] > 0:
                index2 = np.random.randint(M)
                if index2 != index1:
                    flat[index1] -= 1
                    flat[index2] += 1

        max_n = flat.max()
        counts = np.zeros(max_n + 1, dtype=np.int64)
        for value in flat:
            counts[value] += 1
        distance = 0.0
        for n in range(counts.size):
            p_measured = counts[n] / M
            p_equilibrium = prefactor * ratio**n
            distance += abs(p_measured - p_equilibrium)
        distance += ratio**counts.size
        distances[sweep] = 0.5 * distance

    return boltz_array, distances


@njit
def run_equilibrium_sampling(
        boltz_array,
        equilibration_sweeps,
        sample_interval_sweeps,
        num_samples,
        seed,
        rho,
        max_recorded_n,
):
    """Equilibrate one lattice and sample occupation counts at fixed intervals.

    The relaxation transient is not stored. After the chosen equilibration
    period, the same isolated lattice keeps evolving and is measured every
    ``sample_interval_sweeps`` sweeps. Each measurement records the absolute
    sweep number, D(t), counts N_0 through N_max, and an overflow count.

    Parameters
    ----------
    boltz_array : numpy.ndarray
        Initial integer lattice. It is modified in place.
    equilibration_sweeps : int
        Number of complete sweeps discarded before equilibrium sampling begins.
    sample_interval_sweeps : int
        Sweep spacing between successive saved measurements.
    num_samples : int
        Number of equilibrium measurements to collect.
    seed : int
        Random-number seed for the complete equilibration-and-sampling run.
    rho : float
        Mean occupation ``Q / M`` used for the theoretical equilibrium law.
    max_recorded_n : int
        Largest occupation with its own saved count column. Sites above this
        value are included in the separate overflow count.

    Returns
    -------
    boltz_array : numpy.ndarray
        Final lattice microstate.
    sweep_numbers : numpy.ndarray
        Integer sweep number associated with each saved measurement.
    distances : numpy.ndarray
        Total-variation distance D(t) at each saved measurement.
    occupation_history : numpy.ndarray
        Integer array of shape ``(num_samples, max_recorded_n + 1)``. Entry
        ``[i, n]`` is the number of sites with occupation ``n`` in sample ``i``.
    overflow_history : numpy.ndarray
        Number of sites above ``max_recorded_n`` in each sample.

    Notes
    -----
    D(t) is calculated from the complete observed occupation range, independent
    of ``max_recorded_n``. Thus the storage limit cannot truncate the distance
    calculation. Keeping an explicit overflow count also prevents silent loss
    of sites when an unexpectedly large occupation occurs.
    """
    np.random.seed(seed)
    flat = boltz_array.ravel()
    M = flat.size

    sweep_numbers = np.empty(num_samples, dtype=np.int64)
    distances = np.empty(num_samples, dtype=np.float64)
    occupation_history = np.zeros(
        (num_samples, max_recorded_n + 1), dtype=np.int64
    )
    overflow_history = np.empty(num_samples, dtype=np.int64)

    ratio = rho / (1.0 + rho)
    prefactor = 1.0 / (1.0 + rho)
    final_sweep = equilibration_sweeps + sample_interval_sweeps * num_samples
    sample_index = 0

    for sweep in range(1, final_sweep + 1):
        # One sweep = M attempted single-quantum transfers.
        for _ in range(M):
            index1 = np.random.randint(M)
            if flat[index1] > 0:
                index2 = np.random.randint(M)
                if index2 != index1:
                    flat[index1] -= 1
                    flat[index2] += 1

        # Do not measure the relaxation transient.  Sampling begins only after
        # the chosen equilibration period and then proceeds at a fixed spacing.
        if sweep > equilibration_sweeps and \
                (sweep - equilibration_sweeps) % sample_interval_sweeps == 0:
            counts = np.zeros(max_recorded_n + 1, dtype=np.int64)
            overflow = 0
            for value in flat:
                if value <= max_recorded_n:
                    counts[value] += 1
                else:
                    overflow += 1

            # Compute D(t) exactly from the same equilibrium microstate.
            # This calculation is intentionally independent of max_recorded_n,
            # which is only a storage limit for the CSV occupation columns.
            sample_max_n = flat.max()
            distance_counts = np.zeros(sample_max_n + 1, dtype=np.int64)
            for value in flat:
                distance_counts[value] += 1

            distance = 0.0
            for n in range(distance_counts.size):
                p_measured = distance_counts[n] / M
                p_equilibrium = prefactor * ratio**n
                distance += abs(p_measured - p_equilibrium)
            distance += ratio**distance_counts.size

            sweep_numbers[sample_index] = sweep
            distances[sample_index] = 0.5 * distance
            occupation_history[sample_index, :] = counts
            overflow_history[sample_index] = overflow
            sample_index += 1

    return (
        boltz_array,
        sweep_numbers,
        distances,
        occupation_history,
        overflow_history,
    )

def plot_equilibrium_ratio_diagnostic(
        occupation_history,
        sample_sweeps,
        M,
        Q,
        rho,
        sample_interval_sweeps,
        cutoff_n=7,
):
    """Plot the observed/theoretical equilibrium count ratio by occupation bin.

    The diagnostic is R_n = mean(N_n observed) / N_n theoretical, where
    N_n theoretical = M p_n and p_n is the geometric equilibrium law.  The complete saved equilibrium measurement
    record is used.  Any desired burn-inis therefore an explicit experiment choice made before sampling begins.

    The cutoff is a visual boundary only.  It does not discard tail data.
    Error bars are ordinary standard errors of the sampled N_n values divided by
    N_n theoretical.  They are not yet corrected for serial autocorrelation.
    """
    if occupation_history.ndim != 2:
        raise ValueError("occupation_history must be a two-dimensional array")
    if occupation_history.shape[0] != sample_sweeps.size:
        raise ValueError("occupation_history rows must match sample_sweeps")
    if occupation_history.shape[0] < 2:
        raise ValueError("at least two equilibrium samples are required")
    if cutoff_n < 0:
        raise ValueError("cutoff_n must be nonnegative")

    # Use the complete saved sampling record.  Earlier versions discarded the
    # first half as an implicit burn-in period.  We now keep every saved sample
    # so that burn-in/equilibration is an explicit experimental choice rather
    # than something silently imposed by the plotting routine.
    analysis_counts = occupation_history
    analysis_sweeps = sample_sweeps
    number_of_analysis_samples = analysis_counts.shape[0]

    # Calculate the geometric equilibrium expectation for every recorded bin.
    # N_n_theory is an expected number of sites, not merely a probability.
    n_values = np.arange(occupation_history.shape[1], dtype=np.int64)
    geometric_ratio = rho / (1.0 + rho)
    p_n_theory = (1.0 / (1.0 + rho)) * geometric_ratio**n_values
    N_n_theory = M * p_n_theory

    # Calculate the sample mean and ordinary standard error for each observed
    # occupation-bin count.  Division by theory puts both on the R_n scale.
    mean_observed_counts = analysis_counts.mean(axis=0)
    sem_observed_counts = analysis_counts.std(axis=0, ddof=1) / np.sqrt(
        number_of_analysis_samples
    )
    R_n = mean_observed_counts / N_n_theory
    R_n_sem = sem_observed_counts / N_n_theory

    # Keep every bin observed at least once in the complete sampling record.
    # Filled markers
    # identify the main bins; open markers identify the sparse tail.
    observed_at_least_once = analysis_counts.sum(axis=0) > 0
    main_bins = observed_at_least_once & (n_values <= cutoff_n)
    tail_bins = observed_at_least_once & (n_values > cutoff_n)

    fig, ax = plt.subplots(figsize=(11, 6.5), constrained_layout=True)

    # Main bins: filled blue circles.
    ax.errorbar(
        n_values[main_bins], R_n[main_bins], yerr=R_n_sem[main_bins],
        marker="o", linestyle="None", markersize=6, capsize=3,
        color="tab:blue", markerfacecolor="tab:blue",
        markeredgecolor="tab:blue", zorder=3,
    )

    # Tail bins: open orange circles using the same axes and uncertainty measure.
    ax.errorbar(
        n_values[tail_bins], R_n[tail_bins], yerr=R_n_sem[tail_bins],
        marker="o", linestyle="None", markersize=6, capsize=3,
        color="tab:orange", markerfacecolor="none",
        markeredgecolor="tab:orange", zorder=3,
    )

    # R_n = 1 is exact agreement with the geometric equilibrium expectation.
    ax.axhline(1.0, color="black", linewidth=1.2, linestyle="--", zorder=1)

    # Place the cutoff guide between the final main bin and first tail bin.
    ax.axvline(cutoff_n + 0.5, color="0.45", linewidth=1.0,
               linestyle=":", zorder=1)

    # Explicit handles preserve a clear legend even when a run contains no
    # observed bins in one of the two categories.
    legend_handles = [
        Line2D([0], [0], marker="o", linestyle="None", color="tab:blue",
               markerfacecolor="tab:blue", markeredgecolor="tab:blue",
               label=f"Main bins: n <= {cutoff_n}"),
        Line2D([0], [0], marker="o", linestyle="None", color="tab:orange",
               markerfacecolor="none", markeredgecolor="tab:orange",
               label=f"Sparse-tail bins: n > {cutoff_n}"),
        Line2D([0], [0], color="black", linestyle="--", linewidth=1.2,
               label="Theoretical agreement: R_n = 1"),
    ]
    ax.legend(handles=legend_handles, loc="best", frameon=True)

    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel("Site occupation number, n (quanta at a site)")
    ax.set_ylabel(
        r"Equilibrium count ratio, $R_n = \langle N_n \rangle_{obs} / N_{n,theory}$"
    )
    ax.set_title(
        "Equilibrium occupation-bin diagnostic: observed / geometric theory\n"
        f"M = {M:,} sites, Q = {Q:,} quanta, rho = Q/M = {rho:.6g}  |  "
        f"all samples: {number_of_analysis_samples:,}, "
        f"sweeps {analysis_sweeps[0]:,}-{analysis_sweeps[-1]:,}, "
        f"spacing = {sample_interval_sweeps:,} sweep(s)"
    )
    ax.grid(True, alpha=0.25)
    return fig, ax


def warm_relaxation_worker():
    """Compile the Numba relaxation kernel once in each worker process."""
    warmup = np.ones((2, 5), dtype=np.int64)
    _ = run_relaxation_history(warmup, 1, boltz_seed, 1.0)


def run_relaxation_case(case_arguments):
    """Run one independent relaxation case in the current process."""
    case_index, total_sweeps, Lx, Ly, Q, rho = case_arguments
    M = Lx * Ly
    run_seed = boltz_seed + case_index

    # Build the pristine state inside the worker. This avoids sending an enormous
    # 10,000 x 10,000 array from the parent process to every worker.
    boltz_array = initialize_boltzmann(Q, Lx, Ly)

    start_time = perf_counter()
    boltz_array, distance_data = run_relaxation_history(
        boltz_array,
        total_sweeps,
        run_seed,
        rho,
    )
    elapsed_time = perf_counter() - start_time

    assert boltz_array.shape == (Lx, Ly)
    assert boltz_array.size == M
    assert boltz_array.sum() == Q
    assert boltz_array.min() >= 0
    assert distance_data.size == total_sweeps + 1

    return case_index, total_sweeps, elapsed_time, boltz_array, distance_data


def run_relaxation_cases(case_arguments,
                         num_workers) -> tuple[int, int, float,
                                                   npt.NDArray[np.int64],
                                                   npt.NDArray[np.float64],
                                                  ]:
    """Run independent relaxation cases serially or with multiple processes.

    Parameters
    ----------
    case_arguments : list of tuple
        Arguments for each independent relaxation case.
    num_workers : int
        Number of worker processes requested. A value of 1 bypasses
        ProcessPoolExecutor and runs directly in the main process.

    Returns
    -------
    list
        Results in the same order as case_arguments.

    Notes
    -----
    Serial mode avoids process-pool startup, shutdown, and interprocess-transfer
    overhead. Parallel mode retains executor.map so result ordering is stable.
    """
    if num_workers < 1:
        raise ValueError("num_workers must be at least 1")

    if num_workers == 1:
        # Compile once in the main process before the timed cases begin.
        warm_relaxation_worker()
        return [run_relaxation_case(arguments) for arguments in case_arguments]

    with ProcessPoolExecutor(
            max_workers=num_workers,
            initializer=warm_relaxation_worker,
    ) as executor:
        return list(executor.map(run_relaxation_case, case_arguments))


def run_relaxation_experiment():
    # =============================================================================
    # User-adjustable experiment configuration
    # =============================================================================
    # Lattice geometry and conserved total. Large defaults are intentional: they
    # suppress finite-size noise but require substantial memory and runtime.


    # Lattice setup
    Lx = 600
    Ly = 600
    M = Lx * Ly
    Q = M
    rho = Q / M        # density rho = Q/M = 1


    # Each value is now an independent relaxation experiment.
    # num_sweeps = [1, 2, 100, 1000, 10_000, 100_000]
    # num_sweeps = [1, 2, 10, 100, 10_000, 1_000_000]
    num_sweeps = [1, 2, 5, 10, 20, 50]
    # num_sweeps = [50]
    # num_sweeps = [1, 2, 5, 10, 15, 25, 50, 100]
    # num_sweeps = [1, 5, 25, 50, 70, 100]
    # num_sweeps = [25, 25, 25, 25, 25, 25]

    # Construct one pristine reference state. Every independent relaxation case
    # receives a copy so case duration, rather than inherited history, is compared.
    boltz_array0 = initialize_boltzmann(Q, Lx, Ly)
    assert boltz_array0.shape == (Lx, Ly)
    assert boltz_array0.size == M
    initial_total = boltz_array0.sum()

    # Number of independent relaxation cases allowed to run simultaneously.
    # Start with 6 for the six cases below; reduce this value to benchmark 1, 2, or 4.
    # num_workers = min(6, len(num_sweeps))
    num_workers = 6
    # num_workers = 1

    # Results remain in memory for plotting after all independent runs complete.
    final_snapshots = []
    distance_histories = []
    run_times = []

    case_arguments = [
        (case_index, total_sweeps, Lx, Ly, Q, rho)
        for case_index, total_sweeps in enumerate(num_sweeps)
    ]

    print()
    if num_workers == 1:
        execution_description = "serially in the main process"
    else:
        execution_description = f"with {num_workers} worker processes"
    print(
        f"CHECK: Launching {len(num_sweeps)} independent relaxation cases "
        f"{execution_description}"
    )

    batch_start_time = perf_counter()
    relaxation_results = run_relaxation_cases(case_arguments, num_workers)
    batch_elapsed_time = perf_counter() - batch_start_time

    for (_, total_sweeps, elapsed_time, boltz_array, distance_data,) in relaxation_results:
        run_times.append(elapsed_time)
        final_snapshots.append(boltz_array)
        distance_histories.append(distance_data)

        assert np.isclose(distance_data[0], equilibrium_dist(boltz_array0, rho))

        print()
        print(f"CHECK: Completed independent {total_sweeps:,}-sweep case")
        print(f"Runtime: {elapsed_time:.3f} seconds")
        print(f"D(0):    {distance_data[0]:.6f}")
        print(f"D({total_sweeps:,} sweeps): {distance_data[-1]:.6f}")
        print(f"time-per-sweep({elapsed_time/total_sweeps:,} seconds/sweep) ")

    print()
    print(f"Batch wall time: {batch_elapsed_time:.3f} seconds")

    # =============================================================================
    # Diagnostic graphics
    # =============================================================================
    # These plots are exploratory study aids rather than publication-formatted
    # figures. They display spatial relaxation, D(t), and the final count spectrum.
    # Include the pristine initial state before the independently evolved cases.
    snapshots = np.concatenate((boltz_array0[np.newaxis, :, :], np.stack(final_snapshots) ),axis=0,)

    snapshot_labels = ["Initial"] + [f"{n:,} sweeps" for n in num_sweeps]

    # Plot the initial state followed by the final spatial state
    # from every independent experiment.
    # Use one shared color scale so color has the same meaning in every panel.
    vmax = snapshots.max()
    fig, axes = plt.subplots(
        1,
        snapshots.shape[0],
        figsize=(20, 4),
        constrained_layout=True,
    )
    image = None
    for ax, state, label in zip(axes, snapshots, snapshot_labels):
        image = ax.imshow(
            state,
            origin="lower",
            cmap="viridis",
            vmin=0,
            vmax=vmax,
            interpolation="nearest",
        )
        ax.set_title(label)
        ax.set_xlabel("y site")
        ax.set_ylabel("x site")
    if image is None:
        raise ValueError("No snapshots to plot.")
    colorbar = fig.colorbar(image,
                            ax=axes,
                            shrink=0.82)
    colorbar.set_label("Quanta at site n(x, y)")
    fig.suptitle(f"Independent 2-D relaxation experiments: {Lx} x {Ly}, Q = {Q:,}")

    # One independent D(t) plot for every snapshot case.
    fig2, axes2 = plt.subplots(2, 4, figsize=(15, 8), constrained_layout=True)
    axes2 = axes2.ravel()
    for ax, total_sweeps, distance_data in zip(axes2, num_sweeps, distance_histories):
        sweep_times = np.arange(total_sweeps + 1)
        ax.plot(sweep_times, distance_data, marker="o" if total_sweeps <= 10 else None)
        ax.set_xlabel("Time (sweeps)")
        ax.set_ylabel("D(t)")
        ax.set_title(f"run: {total_sweeps:,} sweeps")
        ax.grid(True, alpha=0.3)

    # Turn off only unused subplot slots
    for ax in axes2[len(num_sweeps):]:
        ax.axis("off")

    fig2.suptitle("Evolution of relaxation toward equilibrium")

    # Retain the final particle-count distribution, using the longest independent run.
    final_state: npt.NDArray[np.int64] = snapshots[-1]
    counts = np.bincount(final_state.ravel())
    values = np.arange(counts.size)
    # sqrt(N) error bars provide a familiar Poisson counting-noise reference.
    # They are not, by themselves, a proof that equilibrium bin fluctuations are
    # Poisson; that question belongs to the separate time-series analysis.
    sigma_poisson = np.sqrt(counts)
    assert (counts * values).sum() == Q
    assert counts.sum() == M
    occupied = counts > 0

    fig3, ax3 = plt.subplots()
    ax3.errorbar(
        values[occupied],
        counts[occupied],
        yerr=sigma_poisson[occupied],
        marker="o",
        linestyle="None",
        capsize=3,
    )
    ax3.set_yscale("log")
    ax3.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax3.set_xlabel("Number (n) of particles at a site")
    ax3.set_ylabel("Number (N) of sites with n particles")
    ax3.set_title(
        f"Final particle-count distribution ({num_sweeps[-1]:,}-sweep run)\n"
        f"M = {M:,} lattice sites, Q = {Q:,} quanta"
    )

    plt.show()



@njit
def run_microstate_sampling(
        boltz_array,
        equilibration_sweeps,
        sample_interval_sweeps,
        num_samples,
        seed,
):
    """
    Equilibrate a small finite system and record complete sampled microstates.

    The lattice is first allowed to evolve for ``equilibration_sweeps`` without
    recording any states. After this equilibration period, the same isolated
    system continues to evolve and its complete microstate is recorded every
    ``sample_interval_sweeps`` sweeps until ``num_samples`` states have been
    collected.

    A microstate is the complete specification of the occupation number at
    every lattice site. For M sites, each stored row therefore has the form

        (n_1, n_2, ..., n_M),

    where n_i is the number of quanta at site i. Since the system is isolated,
    the total number of quanta is conserved, so every sampled microstate
    satisfies

        n_1 + n_2 + ... + n_M = Q.

    Parameters
    ----------
    boltz_array : numpy.ndarray
        Initial integer lattice containing the occupation number at each site.
        The array is modified in place as the system evolves.

    equilibration_sweeps : int
        Number of complete sweeps performed before microstate sampling begins.
        These sweeps allow the initially prepared system to approach
        statistical equilibrium and are not included in the saved history.

    sample_interval_sweeps : int
        Number of complete sweeps between successive saved microstates.
        Must be at least 1.

    num_samples : int
        Number of complete microstates to record after equilibration.
        Must be at least 1.

    seed : int
        Random-number seed used for this complete equilibration-and-sampling
        trajectory.

    Returns
    -------
    boltz_array : numpy.ndarray
        Final lattice microstate after equilibration and all sampling sweeps.

    microstate_history : numpy.ndarray
        Two-dimensional integer array with shape ``(num_samples, M)``.
        Each row is one complete sampled microstate of the M-site system.

    Notes
    -----
    One sweep consists of M attempted single-quantum transfers, where M is the
    number of lattice sites. For each attempt, a donor site is selected at
    random. If it contains at least one quantum, a receiver site is selected
    at random. If donor and receiver are different sites, one quantum is moved
    from donor to receiver.

    The transfer rule therefore conserves the total number of quanta Q exactly.
    Unlike occupation-bin sampling, this experiment preserves the complete
    site-by-site configuration so that individual finite-system microstates
    can later be counted directly.
    """

    # Check the experiment controls before beginning the simulation.
    # Equilibration may be zero sweeps, but the sampling interval and the
    # requested number of samples must both be positive.
    if equilibration_sweeps < 0:
        raise ValueError("equilibration_sweeps must be nonnegative")
    if sample_interval_sweeps < 1:
        raise ValueError("sample_interval_sweeps must be at least 1")
    if num_samples < 1:
        raise ValueError("num_samples must be at least 1")

    # Seed the random-number generator so that this complete trajectory can be
    # reproduced exactly when the same starting state and seed are used.
    np.random.seed(seed)

    # View the 2-D lattice as a 1-D sequence of M sites.
    # ravel() allows us to address sites with a single index while still
    # operating on the same underlying lattice data.
    flat = boltz_array.ravel()
    M = flat.size

    # Allocate storage for the complete sampled microstates.
    #
    # Each ROW corresponds to one sampling time.
    # Each COLUMN corresponds to one particular lattice site.
    #
    # Thus:
    #
    #     microstate_history[s, i]
    #
    # is the number of quanta at site i in sampled microstate s.
    microstate_history = np.empty(
        (num_samples, M),
        dtype=boltz_array.dtype
    )

    # The simulation must run through the equilibration period and then far
    # enough to collect num_samples observations separated by the requested
    # sampling interval.
    #
    # Example:
    #     equilibration_sweeps = 50
    #     sample_interval_sweeps = 1
    #     num_samples = 10,000
    #
    # gives a final sweep number of 50 + 1*10,000 = 10,050.
    final_sweep = (
        equilibration_sweeps
        + sample_interval_sweeps * num_samples
    )

    # Index of the next row of microstate_history to be filled.
    sample_index = 0

    # Evolve one continuous isolated system from its initial state through
    # equilibration and then through the complete sampling period.
    for sweep in range(1, final_sweep + 1):

        # One sweep consists of M attempted single-quantum transfers.
        # The sites are chosen globally rather than as nearest neighbors.
        for _ in range(M):

            # Randomly select a potential donor site.
            index1 = np.random.randint(M)

            # A site can donate one quantum only if it currently has at least
            # one quantum. An empty donor produces no change in the microstate.
            if flat[index1] > 0:

                # Randomly select the potential receiver site.
                index2 = np.random.randint(M)

                # If donor and receiver are different sites, transfer exactly
                # one quantum. Subtracting one here and adding one there keeps
                # the total energy Q unchanged.
                #
                # If both indices identify the same site, no transfer occurs.
                if index2 != index1:
                    flat[index1] -= 1
                    flat[index2] += 1

        # During equilibration no states are recorded.
        #
        # Once equilibration is complete, save a microstate whenever the
        # number of sweeps since equilibration is an exact multiple of the
        # requested sampling interval.
        if (
                sweep > equilibration_sweeps
                and (sweep - equilibration_sweeps)
                % sample_interval_sweeps == 0
        ):
            # Save the COMPLETE state of the system: the occupation number of
            # every one of the M sites. This is what distinguishes this
            # experiment from one that records only occupation-bin counts.
            microstate_history[sample_index, :] = flat

            # Advance to the row reserved for the next sampled microstate.
            sample_index += 1

    # Return both the system's final state and the complete collection of
    # microstates that will subsequently be counted and analyzed.
    return boltz_array, microstate_history


def analyze_microstate_history(microstate_history):
    """Count sampled microstates, occupation macrostates, and observed P_n."""
    if microstate_history.ndim != 2:
        raise ValueError("microstate_history must be a two-dimensional array")
    if microstate_history.shape[0] < 1:
        raise ValueError("microstate_history must contain at least one sample")
    if np.any(microstate_history < 0):
        raise ValueError("microstate_history contains a negative occupation")

    num_samples, M = microstate_history.shape
    Q_values = microstate_history.sum(axis=1)
    if not np.all(Q_values == Q_values[0]):
        raise ValueError("total quanta are not conserved across samples")
    Q = int(Q_values[0])

    microstates, microstate_counts = np.unique(
        microstate_history,
        axis=0,
        return_counts=True,
    )

    occupation_history = np.zeros((num_samples, Q + 1), dtype=np.int64)
    for sample_index, microstate in enumerate(microstate_history):
        occupation_history[sample_index, :] = np.bincount(
            microstate,
            minlength=Q + 1,
        )

    macrostates, macrostate_counts = np.unique(
        occupation_history,
        axis=0,
        return_counts=True,
    )

    total_occupation_counts = occupation_history.sum(axis=0)
    P_n = total_occupation_counts / (num_samples * M)

    # Small, immediate consistency checks for the experimental record.
    assert microstate_counts.sum() == num_samples
    assert macrostate_counts.sum() == num_samples
    assert np.all(occupation_history.sum(axis=1) == M)
    assert np.all(occupation_history @ np.arange(Q + 1) == Q)
    assert np.isclose(P_n.sum(), 1.0)
    assert np.isclose(P_n @ np.arange(Q + 1), Q / M)

    return {
        "M": M,
        "Q": Q,
        "num_samples": num_samples,
        "microstates": microstates,
        "microstate_counts": microstate_counts,
        "macrostates": macrostates,
        "macrostate_counts": macrostate_counts,
        "occupation_history": occupation_history,
        "total_occupation_counts": total_occupation_counts,
        "P_n": P_n,
    }


def print_microstate_analysis(results):
    """Print the observed finite-system bookkeeping in compact tables."""
    num_samples = results["num_samples"]

    print()
    print("SMALL-SYSTEM MICROSTATE EXPERIMENT")
    print(f"M = {results['M']} sites")
    print(f"Q = {results['Q']} quanta")
    print(f"Samples = {num_samples:,}")

    print()
    print("Observed microstates")
    print(f"{'Microstate':>22} {'Count':>10} {'Probability':>14}")
    print("-" * 48)
    for state, count in zip(results["microstates"], results["microstate_counts"]):
        state_label = str(tuple(int(value) for value in state))
        print(f"{state_label:>22} {count:10d} {count / num_samples:14.8f}")

    print()
    print("Observed occupation macrostates (N_0, N_1, ..., N_Q)")
    print(f"{'Macrostate':>22} {'Count':>10} {'Probability':>14}")
    print("-" * 48)
    for state, count in zip(results["macrostates"], results["macrostate_counts"]):
        state_label = str(tuple(int(value) for value in state))
        print(f"{state_label:>22} {count:10d} {count / num_samples:14.8f}")

    print()
    print("Observed one-site occupation probabilities")
    print(f"{'n':>4} {'Site count':>14} {'P_n':>14}")
    print("-" * 36)
    for n, (count, probability) in enumerate(zip(
            results["total_occupation_counts"], results["P_n"]
    )):
        print(f"{n:4d} {count:14d} {probability:14.8f}")


def run_microstate_experiment():
    """Run one deliberately small finite-system state-counting experiment."""
    Lx = 1
    Ly = 4
    M = Lx * Ly
    Q = 3

    equilibration_sweeps = 50
    sample_interval_sweeps = 1
    num_samples = 10_000
    sampling_seed = boltz_seed + 2000

    boltz_array = initialize_boltzmann(Q, Lx, Ly)
    initial_total = int(boltz_array.sum())

    final_array, microstate_history = run_microstate_sampling(
        boltz_array,
        equilibration_sweeps,
        sample_interval_sweeps,
        num_samples,
        sampling_seed,
    )

    # Immediate run checks before analysis.
    assert microstate_history.shape == (num_samples, M)
    assert np.all(microstate_history.sum(axis=1) == Q)
    assert microstate_history.min() >= 0
    assert final_array.sum() == initial_total
    assert final_array.min() >= 0

    results = analyze_microstate_history(microstate_history)
    print_microstate_analysis(results)


def run_equilibrium_experiment():
    """Run the long equilibrium occupation-bin sampling experiment by itself."""
    Lx = 600
    Ly = 600
    M = Lx * Ly
    Q = M
    rho = Q / M

    diagnostic_cutoff_n = 7
    equilibration_sweeps = 50
    sample_interval_sweeps = 5
    num_equilibrium_samples = 2000
    max_recorded_n = 40
    sampling_seed = boltz_seed + 1000

    equilibrium_array = initialize_boltzmann(Q, Lx, Ly)

    print()
    print("CHECK: Beginning equilibrium-fluctuation sampling experiment")
    print(f"Equilibration period: {equilibration_sweeps:,} sweeps")
    print(f"Sampling interval:    {sample_interval_sweeps:,} sweep(s)")
    print(f"Samples requested:    {num_equilibrium_samples:,}")

    sampling_start = perf_counter()
    (
        equilibrium_array,
        equilibrium_sample_sweeps,
        equilibrium_sample_distances,
        equilibrium_counts,
        equilibrium_overflow,
    ) = run_equilibrium_sampling(
        equilibrium_array,
        equilibration_sweeps,
        sample_interval_sweeps,
        num_equilibrium_samples,
        sampling_seed,
        rho,
        max_recorded_n,
    )
    sampling_elapsed = perf_counter() - sampling_start

    assert equilibrium_array.sum() == Q
    assert equilibrium_array.min() >= 0
    assert np.all(equilibrium_counts.sum(axis=1) + equilibrium_overflow == M)

    occupied_columns = np.where(equilibrium_counts.sum(axis=0) > 0)[0]
    highest_recorded_n = int(occupied_columns[-1]) if occupied_columns.size else 0
    counts_to_save = equilibrium_counts[:, :highest_recorded_n + 1]
    output_data = np.column_stack((
        equilibrium_sample_sweeps,
        equilibrium_sample_distances,
        counts_to_save,
        equilibrium_overflow,
    ))
    header_columns = ["sweep", "D_t"]
    header_columns += [f"N_{n}" for n in range(highest_recorded_n + 1)]
    header_columns += [f"N_gt_{max_recorded_n}"]
    np.savetxt(
        "equilibrium_bin_counts.csv",
        output_data,
        delimiter=",",
        header=",".join(header_columns),
        comments="",
        fmt=["%d", "%.12g"] + ["%d"] * (counts_to_save.shape[1] + 1),
    )

    print(f"Sampling runtime:     {sampling_elapsed:.3f} seconds")
    print(f"Samples written:      {num_equilibrium_samples:,}")
    print(f"Highest saved n:      {highest_recorded_n}")
    print(f"Maximum overflow:     {equilibrium_overflow.max():,} site(s)")
    print("Data file:            equilibrium_bin_counts.csv")

    plot_equilibrium_ratio_diagnostic(
        equilibrium_counts,
        equilibrium_sample_sweeps,
        M,
        Q,
        rho,
        sample_interval_sweeps,
        cutoff_n=diagnostic_cutoff_n,
    )
    plt.show()


def main():
    # Change only this line to choose the experiment to run.
    experiment = "microstate_sampling"

    if experiment == "relaxation":
        run_relaxation_experiment()
    elif experiment == "equilibrium_sampling":
        run_equilibrium_experiment()
    elif experiment == "microstate_sampling":
        run_microstate_experiment()
    else:
        raise ValueError(f"Unknown experiment: {experiment}")


if __name__ == "__main__":
    main()
