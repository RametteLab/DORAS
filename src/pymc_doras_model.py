# PyMC (prior-predictive) implementation of the DORAS ``data_gen_wgs_as`` simulator.
# Ported from the original ``src/pymc_doras_model.py`` (RametteLab/DORAS, commit 4147f39,
# "Add per-barcode PyMC optimal-reference finder + comparison"). The model math is
# unchanged; the optional ``draws``/``as_array`` arguments (defaults reproduce the
# original one-realization long DataFrame) let callers batch prior-predictive draws.
import numpy as np
import pandas as pd
import pymc as pm
import pytensor.tensor as pt


def data_gen_wgs_as(
    read_length,
    number_roi,
    number_bc,
    rng,
    _hours=1,
    pores=500,
    percent_pores=0.8,
    _bases=0,
    conc_bc=20,
    conc_roi=None,
    bad_ref=False,
    setting="both",
    draws=1,
    as_array=False,
    rejection_bp=800.0,
):
    """PyMC (prior-predictive) version of the DORAS ``data_gen_wgs_as`` simulator.

    ``read_length`` is the 5-tuple returned by
    :func:`src.simulation_model.size_dist_ratio_from_array`:

    * ``r[0]`` -> per-position ratio of reads accepted into the reference (AS branch)
    * ``r[1]`` -> per-position read length (drives the reference-size mix)
    * ``r[2]`` -> per-position probability that a read contains the full ROI
    * ``r[3]`` -> optimal reference size (unused here)
    * ``r[4]`` -> per-position ratio of reads accepted into the WGS branch

    Returns a long-format DataFrame with columns ``[values, ROI, barcodes,
    setting]`` where ``setting`` is ``1.0`` (AS) or ``0.0`` (WGS); one row per
    (draw, position, barcode, ROI). ``draws`` samples that many prior-predictive
    realizations in one call. With ``as_array=True`` the AS branch is returned as
    a ``(draws, k, number_bc, number_roi)`` integer array instead; the default
    ``draws=1, as_array=False`` reproduces the original behaviour.

    ``rejection_bp`` is the length-equivalent of a rejected molecule. The DORAS
    original used 500 bp (1.25 s at 400 bp/s); the ONT pore simulator uses a
    fixed 2 s rejection, so the default here is 800 bp (2 s at 400 bp/s).
    """
    _s = str(setting).upper()
    if _s not in ("AS", "WGS", "BOTH"):
        raise ValueError(f"setting must be 'AS', 'WGS' or 'both', got {setting!r}")
    do_as = _s in ("AS", "BOTH")
    do_wgs = _s in ("WGS", "BOTH")

    if conc_roi is None:
        try:
            conc_roi = conc_loci  # notebook global, as in the original
        except NameError:
            conc_roi = 20

    r = read_length
    _r0 = np.minimum(np.asarray(r[0], dtype=np.float64), 1.0)
    _r1 = np.maximum(np.asarray(r[1], dtype=np.float64), 800.0)
    _p = np.asarray(r[2], dtype=np.float64)
    _r4 = np.minimum(np.asarray(r[4], dtype=np.float64), 1.0)
    _k = _r0.shape[0]

    _bc = int(number_bc)
    _roi = int(number_roi)
    _pores = int(pores * percent_pores)
    _total_bases = (
        float(_hours) * 3600 * 400 * _pores if _bases == 0 else float(_bases) * 10**9
    )
    _conc_bc = float(conc_bc)
    _conc_roi = float(conc_roi)

    a_as = _conc_roi * np.ones((_bc, _roi))
    if bad_ref:
        a_as[:, 2] = 0.6 * _conc_roi
    a_w = _conc_roi * np.ones((_bc, _roi))

    with pm.Model() as model:
        if do_as:
            acc_as = pm.Poisson("acc_as", mu=10000.0 * _r0)
            as_size = pm.Deterministic(
                "as_size",
                ((10000.0 - acc_as) * rejection_bp + acc_as * _r1) / 10000.0,
            )
            reads_as = pm.Deterministic("reads_as", _total_bases / as_size)
            T_as = pm.Poisson("T_as", mu=reads_as * _r0)
            bc_prior = pm.Dirichlet("bc_prior", a=_conc_bc * np.ones(_bc))
            loci_prior = pm.Dirichlet("loci_prior", a=a_as)
            q_as = pm.Deterministic(
                "q_as", (bc_prior[..., None] * loci_prior).reshape((-1,))
            )
            roi_reads_as = pm.Binomial("roi_reads_as", n=T_as, p=pt.as_tensor(_p))
            pm.Multinomial(
                "per_loci_as",
                n=roi_reads_as,
                p=pt.broadcast_to(q_as, (_k, _bc * _roi)),
            )
        if do_wgs:
            reads_wgs = pm.Deterministic("reads_wgs", _total_bases / pt.as_tensor(_r1))
            T_wgs = pm.Poisson("T_wgs", mu=reads_wgs * _r4)
            bc_prior_w = pm.Dirichlet("bc_prior_wgs", a=_conc_bc * np.ones(_bc))
            loci_prior_w = pm.Dirichlet("loci_prior_wgs", a=a_w)
            q_w = pm.Deterministic(
                "q_wgs", (bc_prior_w[..., None] * loci_prior_w).reshape((-1,))
            )
            pm.Multinomial(
                "per_loci_wgs",
                n=T_wgs,
                p=pt.broadcast_to(q_w, (_k, _bc * _roi)),
            )

    out = pm.sample_prior_predictive(
        draws=int(draws),
        model=model,
        random_seed=rng,
        return_inferencedata=False,
    )

    if as_array:

        def _arr(name):
            return (
                np.asarray(out[name])
                .reshape(int(draws), _k, _bc, _roi)
                .astype(np.int64)
            )

        if as_array == "both":
            return {
                "as": _arr("per_loci_as") if do_as else None,
                "wgs": _arr("per_loci_wgs") if do_wgs else None,
            }
        if as_array == "wgs":
            if not do_wgs:
                raise ValueError("as_array='wgs' requires setting='WGS' or 'both'")
            return _arr("per_loci_wgs")
        if not do_as:
            raise ValueError("as_array=True requires setting='AS' or 'both'")
        return _arr("per_loci_as")

    roi_idx = np.arange(_roi)
    bc_idx = np.arange(_bc)
    roi_col = np.tile(roi_idx, _k * _bc)
    bc_col = np.tile(np.repeat(bc_idx, _roi), _k)
    roi_all = np.tile(roi_col, int(draws))
    bc_all = np.tile(bc_col, int(draws))

    values, settings, rois, bcs = [], [], [], []
    if do_as:
        pl_as = np.asarray(out["per_loci_as"]).reshape(int(draws), _k, _bc, _roi)
        values.append(pl_as.flatten())
        settings.append(np.full(pl_as.size, 1.0))
        rois.append(roi_all)
        bcs.append(bc_all)
    if do_wgs:
        pl_w = np.asarray(out["per_loci_wgs"]).reshape(int(draws), _k, _bc, _roi)
        values.append(pl_w.flatten())
        settings.append(np.full(pl_w.size, 0.0))
        rois.append(roi_all)
        bcs.append(bc_all)

    return pd.DataFrame(
        {
            "values": np.concatenate(values).astype(np.int64),
            "ROI": np.concatenate(rois),
            "barcodes": np.concatenate(bcs),
            "setting": np.concatenate(settings),
        }
    )
