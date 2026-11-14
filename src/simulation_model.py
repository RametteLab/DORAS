import numpy as np
import random
import logging
import hashlib
import numpy.typing as npt
from scipy.stats import gamma


def simulate_pores_decay(
    ratio_roi: npt.NDArray,
    ratio_roi_alone: npt.NDArray,
    size_dist: npt.NDArray,
    simulation_time: int,
    initial_pores: int,
    max_pores: int,
    decay: bool,
    debug=False,
    WGS: bool = False,
):

    logging.info(
        f"Enrichment mode simulation to evaluate the optimal reference length:\nLength distribution mean: {np.mean(size_dist)}, initial number of pores: {initial_pores} \n simulation time (hours) {simulation_time / 3600}"
    )

    # Initialize simulation state
    pores = [0] * initial_pores  # Time remaining for each pore (0 if free)

    accepted_molecules = []
    current_time = 0
    num_pores = initial_pores
    p = 0
    ## dead pores
    alive_pores = [1] * initial_pores  # Track which pores are dead

    if WGS:
        p = random.choice(ratio_roi_alone)
    else:
        p = random.choice(ratio_roi)  # probablity of finding a read mapping to the ROI
    total_reads = 0
    while current_time < simulation_time:
        for i in range(num_pores):
            if pores[i] <= 0:  # Pore is free                # Generate a new molecule
                # if the pore is dead and decay is on, it should be not be processing reads
                if decay:
                    if alive_pores[i] == 0:
                        # print(f"Pore number {i} is dead continue to next")
                        continue
                total_reads += 1

                if random.random() < p:  # Molecule is accepted
                    length = random.choice(
                        size_dist
                    )  # get a random size from the distribution
                    pores[i] = length / 400  # Time proportional to length
                    logging.debug(f"Molecule accepted with probability {p}")
                    accepted_molecules.append(length)
                else:  # Molecule is rejected
                    if WGS:  # WGS mode will sequence everything
                        length = random.choice(
                            size_dist
                        )  # get a random size from the distribution
                        pores[i] = length / 400
                        # accepted_molecules.append(length)
                    else:
                        pores[i] = 2  # Fixed rejection time

            else:
                pores[i] -= 1  # Decrement time remaining for this pore

        current_time += 1

    return {
        "total_reads": total_reads,
        "accepted_molecules": accepted_molecules,
        "alive_pores": alive_pores.count(1),
    }


def size_dist_ratio_from_array(
    size,
    k=1000,
    q=0.99,
    roi_count=7,
    roi_length=500,
    m=100,
    _e=500,
    ref_size=0,
    genome_size=4_600_000,
):
    """
    This function takes as input a mean size for the reads and ouputs ratio of kmers
    from the ROI or the optimal Ref with regard to total amount kmers present in 1 single genome

    """

    raw_reads_len = size
    total_kmers = np.int32(genome_size) - raw_reads_len
    if ref_size == 0:
        _roi_size_optimal = (
            2 * gamma_mle_q(raw_reads_len, q)["q_hat"] - roi_length
        )  # full region for a full refere
    else:
        _roi_size_optimal = ref_size

    roi_kmers = roi_count * (
        _roi_size_optimal + raw_reads_len - 2 * m
    )  ## Kmers mapping to the chosen reference (Default: optimal size)

    # TODO add a condition for reads longer than s-2e where s is the size of ref and *e* is the distance of detection (500bp)
    raw_reads_len_alt_mask = raw_reads_len > (_roi_size_optimal - (2 * _e))
    roi_kmers[raw_reads_len_alt_mask] = roi_count * (
        2 * (_e + _roi_size_optimal - 2 * 100)
    )
    ## Kmers mapping to the ROI alone
    roi_kmers_alone = roi_count * (roi_length + raw_reads_len - (2 * m))

    # TODO fix the ratio that shoot over 1 when the size of the Ref decreases
    roi_ratio_alone = roi_kmers_alone / total_kmers

    ratio_roiandoptimal_ref = (
        roi_kmers_alone / roi_kmers
    )  # ratio of reads containing the full ROI out of the reads falling into the optimal ref
    ratio_roiandoptimal_ref[raw_reads_len_alt_mask] = 0

    total_kmers - roi_kmers
    ratio_opt_ref_kmers = roi_kmers / total_kmers  # optimal ref accepting ratio

    return (
        ratio_opt_ref_kmers,
        raw_reads_len,
        ratio_roiandoptimal_ref,
        _roi_size_optimal,
        roi_ratio_alone,
    )


def find_optimal_quantile(
    size,
    time,
    q_start=0.5,
    q_end=0.99,
    steps=10,
    wgs=False,
    genome_size=4_600_000,
    roi_length=500,
    _num_sim=3,
    _roi_count=7,
    number_bc=1,
    refit_gamma=True,
    n_reads=2000,
    percent_pores=0.8,
    conc=10.0,
    seed=1234,
):
    """Infer the optimal reference-extension size with the DORAS PyMC model.

    Same input/output contract as before (returns ``{"q_max", "ext_length"}``): the
    read-length distribution is fitted with a Gamma (MLE), a grid of quantiles is
    evaluated, and for each quantile the reference size is derived exactly as in
    :func:`size_dist_ratio_from_array`; the enrichment metric is the mean adaptive
    sampling depth at the ROI loci, averaged over ``_num_sim`` prior-predictive
    realizations of the DORAS PyMC model (:func:`src.pymc_doras_model.data_gen_wgs_as`).

    ``size`` is the array of read lengths; ``time`` (seconds) is mapped to the
    model's sequencing time (``time / 3600`` hours). ``number_bc`` is the number of
    barcodes simulated jointly (default ``1`` — the model is run per barcode).
    """
    # Imported lazily so this module stays importable when pymc is not installed.
    from src.pymc_doras_model import data_gen_wgs_as

    gamma_fit = gamma_mle_q(size, q=q_end)
    rng = np.random.default_rng(seed=seed)

    if refit_gamma:
        size_sim = np.int64(
            rng.gamma(shape=gamma_fit["shape"], scale=gamma_fit["scale"], size=n_reads)
        )
    else:
        size_sim = np.asarray(size, dtype=np.int64)
        if size_sim.size > n_reads:
            size_sim = rng.choice(size_sim, size=n_reads, replace=False)
        elif size_sim.size == 0:
            size_sim = np.int64(
                rng.gamma(
                    shape=gamma_fit["shape"], scale=gamma_fit["scale"], size=n_reads
                )
            )

    # Dedicated generator for the prior-predictive draws so the draw sequence is
    # independent of how many values the read regeneration consumed.
    draw_rng = np.random.default_rng(rng.integers(0, 2**63, dtype=np.uint64))
    _hours = float(time) / 3600.0
    _setting = "wgs" if wgs else "as"
    _set_val = 0.0 if wgs else 1.0

    q_range = np.linspace(q_start, q_end, steps)
    q_list = []
    _mean_count = []
    _opt_size_list = []

    for _q in q_range:
        _ratio_roi, _size_dist, _ratio_roi_opt, _optimal_size, _ratio_roi_alone = (
            size_dist_ratio_from_array(
                size=size_sim,
                roi_count=_roi_count,
                q=_q,
                roi_length=roi_length,
                genome_size=genome_size,
            )
        )
        _read_length = (
            np.asarray(_ratio_roi),
            np.asarray(_size_dist),
            np.asarray(_ratio_roi_opt),
            np.asarray(_optimal_size),
            np.asarray(_ratio_roi_alone),
        )
        _depths = []
        for _ in range(_num_sim):
            _real_rng = np.random.default_rng(
                draw_rng.integers(0, 2**63, dtype=np.uint64)
            )
            _d = data_gen_wgs_as(
                read_length=_read_length,
                number_roi=_roi_count,
                number_bc=number_bc,
                rng=_real_rng,
                _hours=_hours,
                percent_pores=percent_pores,
                _bases=0,
                conc_bc=20,
                conc_roi=conc,
                bad_ref=False,
                setting=_setting,
            )
            _sub = _d[_d["setting"] == _set_val]
            _depths.append(
                float(_sub.groupby(["barcodes", "ROI"])["values"].mean().mean())
            )
        q_list.append(_q)
        _opt_size_list.append(_optimal_size)
        _mean_count.append(float(np.mean(_depths)))

    _idx = int(np.argmax(_mean_count))
    q_max = q_list[_idx]
    _opt_size = _opt_size_list[_idx]
    print(
        f"PyMC max enrichment {max(_mean_count):.3f} found at {round(q_max, 2)} "
        f"with ext size of {int(_opt_size)}"
    )
    return {"q_max": round(float(q_max), 2), "ext_length": int(_opt_size)}


def find_optimal_quantile_per_barcode(
    barcode_reads,
    time,
    max_read=50000,
    q_start=0.5,
    q_end=0.99,
    steps=10,
    wgs=False,
    genome_size=4_600_000,
    roi_length=500,
    _num_sim=3,
    _roi_count=7,
    number_bc=1,
    refit_gamma=True,
    n_reads=2000,
    percent_pores=0.8,
    conc=10.0,
    seed=1234,
):
    """Run :func:`find_optimal_quantile` independently for each barcode.

    ``barcode_reads`` is a ``dict`` mapping ``barcode -> array-like of read
    lengths`` or a pandas ``DataFrame`` with ``barcode`` and ``length`` columns.
    Reads longer than ``max_read`` are dropped per barcode before fitting (matching
    the workflow filter ``query_length <= 50000``). Returns a dict mapping
    ``barcode (str) -> {"q_max", "ext_length"}``; a barcode with no reads left
    after the filter maps to ``{"q_max": nan, "ext_length": 0}``.
    """
    if isinstance(barcode_reads, dict):
        items = list(barcode_reads.items())
    else:  # pandas DataFrame with 'barcode' and 'length' columns
        items = [
            (str(bc), grp.to_numpy())
            for bc, grp in barcode_reads.groupby("barcode")["length"]
        ]

    if not items:
        return {}

    out = {}
    for barcode, reads in items:
        reads = np.asarray(reads, dtype=np.int64)
        reads = reads[reads <= max_read]
        if reads.size == 0:
            out[str(barcode)] = {"q_max": np.nan, "ext_length": 0}
            continue
        # Stable, independent seed per barcode (order- and run-independent).
        b_seed = int.from_bytes(
            hashlib.sha256(f"{seed}:{barcode}".encode()).digest()[:8], "little"
        )
        out[str(barcode)] = find_optimal_quantile(
            size=reads,
            time=time,
            q_start=q_start,
            q_end=q_end,
            steps=steps,
            wgs=wgs,
            genome_size=genome_size,
            roi_length=roi_length,
            _num_sim=_num_sim,
            _roi_count=_roi_count,
            number_bc=number_bc,
            refit_gamma=refit_gamma,
            n_reads=n_reads,
            percent_pores=percent_pores,
            conc=conc,
            seed=b_seed,
        )
    return out


def gamma_size(mu, sigma, n: int, seed=1234):
    """
    Wrapper function to create gamma distributed reads with
    mu and sigma and n(how many samples) as a an input
    """
    rng = np.random.default_rng(seed=seed)

    a_gen = (mu / sigma) ** 2
    b_gen = mu / sigma**2

    return np.int64(rng.gamma(shape=a_gen, scale=1 / b_gen, size=n))


def gamma_mle_q(x, q=0.9, bootstrap=False, n_boot=1000, ci=0.95, random_state=None):
    """
    Estimate a quantile (default q90) assuming Gamma distribution via MLE.

    Parameters
    ----------
    x : array-like
        Positive observations (e.g., read lengths)
    q : float
        Quantile to estimate (default 0.9)
    bootstrap : bool
        Whether to compute bootstrap CI
    n_boot : int
        Number of bootstrap samples
    ci : float
        Confidence interval level (e.g., 0.95)
    random_state : int or None
        Seed for reproducibility

    Returns
    -------
    dict with:
        - q_hat: estimated quantile
        - shape: k
        - scale: theta
        - (optional) ci_low, ci_high
    """

    x = np.asarray(x)

    # --- basic validation ---
    if np.any(x == 0):
        print(f"{len(x[x == 0])} reads are zero setting them to 1")
        x[x <= 0] = 1

    if np.any(x < 0):
        raise ValueError("All observations must be positive for Gamma MLE.")
    if not (0 < q < 1):
        raise ValueError("q must be in (0,1).")

    # --- fit gamma (MLE) ---
    # force loc=0 → standard gamma
    k, loc, theta = gamma.fit(x, floc=0)

    # --- compute quantile ---
    q_hat = gamma.ppf(q, a=k, scale=theta)

    result = {"q_hat": q_hat, "shape": k, "scale": theta}

    # --- optional bootstrap ---
    if bootstrap:
        rng = np.random.default_rng(random_state)
        boot_q = []

        for _ in range(n_boot):
            sample = rng.choice(x, size=len(x), replace=True)
            k_b, _, theta_b = gamma.fit(sample, floc=0)
            boot_q.append(gamma.ppf(q, a=k_b, scale=theta_b))

        alpha = 1 - ci
        low = np.percentile(boot_q, 100 * (alpha / 2))
        high = np.percentile(boot_q, 100 * (1 - alpha / 2))

        result["ci_low"] = low
        result["ci_high"] = high

    return result
