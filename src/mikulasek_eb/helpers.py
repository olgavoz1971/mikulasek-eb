"""Time conversion, template completion and fit reporting helpers."""

from __future__ import annotations

import logging

import numpy as np

from .model import EBModel, phase
from .fitting import FitResult, _Nuisance
from .tuning import binned_residuals

# MJD = JD - JD_TO_MJD. The same offset is volightcurve.JD_TO_MJD. This package
# does not import volightcurve to obtain it.
JD_TO_MJD = 2400000.5

# Phase half-width for out-of-eclipse residual clip (cycles).
OUT_OF_ECLIPSE_PHASE_HALF = 0.12


def mjd_to_jd(t_mjd: np.ndarray | float) -> np.ndarray:
    """Add ``JD_TO_MJD`` to convert Modified Julian Date to Julian Date.

    Args:
        t_mjd (ndarray or float): Modified Julian Date.

    Returns:
        ndarray: Julian Date, same shape as the input.
    """
    return np.asarray(t_mjd, dtype=float) + JD_TO_MJD


def absolute_jd_to_mjd(t_jd: np.ndarray | float) -> np.ndarray:
    """Subtract ``JD_TO_MJD`` to convert Julian Date to Modified Julian Date.

    Args:
        t_jd (ndarray or float): Absolute JD (J0 = 0).

    Returns:
        ndarray: MJD, same shape as the input.
    """
    return np.asarray(t_jd, dtype=float) - JD_TO_MJD


def complete_template(p: dict, model: EBModel) -> dict:
    """Fill the curvature, harmonics and O'Connell term that the model can use.

    The shape of eclipse 2 is not filled in. Without D2, G2 and C2 both eclipses have the
    shape D1, G1, C1 in every step of a fit; a copy would stay behind when D1 changes. Use
    ``separate_shapes`` to start a fit with two shapes.

    Args:
        p (dict): Partial template dict.
        model (EBModel): Model that defines harmonics and O'Connell.

    Returns:
        dict: Copy with C1, H_k and S1 present.
    """
    q = dict(p)
    q.setdefault("C1", 0.0)
    for k in model.harmonics:
        q.setdefault(f"H{k}", 0.0)
    if model.ocon:
        q.setdefault("S1", 0.0)
    return q


def separate_shapes(p: dict, model: EBModel) -> dict:
    """Template whose eclipse 2 has its own D2, G2 and C2, equal to eclipse 1 if absent.

    Args:
        p (dict): Template dict.
        model (EBModel): Model that defines harmonics and O'Connell.

    Returns:
        dict: ``complete_template`` with D2, G2 and C2 present.
    """
    q = complete_template(p, model)
    for name in ("D", "G", "C"):
        q.setdefault(f"{name}2", q[f"{name}1"])
    return q


def out_of_eclipse_phase_mask(
    theta: np.ndarray, half: float = OUT_OF_ECLIPSE_PHASE_HALF
) -> np.ndarray:
    """Boolean mask of points away from both eclipse centres.

    Args:
        theta (ndarray): Fitted phase (cycles).
        half (float): Half-width around phase 0 and 0.5 (cycles).

    Returns:
        ndarray: True out of eclipse.
    """
    ph = theta - np.round(theta)
    d2 = ph - 0.5
    d2 = d2 - np.round(d2)
    return (np.abs(ph) > half) & (np.abs(d2) > half)


def primary_ripple_mmag(res: np.ndarray, th: np.ndarray) -> float:
    """Peak absolute binned residual around the primary (mmag).

    Args:
        res (ndarray): Residuals (mag).
        th (ndarray): Phase (cycles).

    Returns:
        float: Max |binned mean| in mmag; NaN if empty.
    """
    b = binned_residuals(res, th)
    vals = np.asarray(b["primary"], dtype=float)
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return float("nan")
    return float(np.max(np.abs(vals)))


def report_fit(tag: str, r: FitResult, noise: float) -> None:
    """Log one staged-fit attempt: chi-squared, rms vs noise floor, parameters.

    Args:
        tag (str): Attempt label.
        r (FitResult): Global-fit result.
        noise (float): Robust white-noise floor (mag).
    """
    log = logging.getLogger(__name__)
    log.info(
        "[%s] success=%s nfev=%d chi2=%.1f rchi2=%.2f rms=%.5f mag rms/noise=%.2f",
        tag,
        r.success,
        r.nfev,
        r.chi2,
        r.rchi2,
        r.rms,
        r.rms / noise,
    )
    vals = {**r.p, **r.ephem}
    for n in r.names:
        log.info("  %s = %.6f +- %.6f", n, vals[n], r.err[n])


def predicted_magnitude(t, mag, sig, model, p, ephem, seg, order):
    """Return the global-fit prediction, including per-segment polynomial baselines.

    Args:
        t (ndarray): Time in days (MJD for fits in this project).
        mag (ndarray): Observed magnitudes.
        sig (ndarray): Magnitude uncertainties.
        model (EBModel): Phenomenological eclipse model.
        p (dict): Fitted template parameters.
        ephem (dict): Fitted ephemeris (M0, P0, optional Pdot).
        seg (ndarray): Segment indices used in ``fit_global``.
        order (int): Polynomial degree used in ``fit_global``.

    Returns:
        tuple[ndarray, ndarray, ndarray]: Full prediction ``yhat``, template
        ``F`` (no baselines), and fitted phase ``theta``.
    """
    w = 1.0 / sig
    theta = phase(t, ephem["M0"], ephem["P0"], ephem.get("Pdot", 0.0))
    f_template = model(theta, p)
    nui = _Nuisance(t, w, seg, order)
    yhat = mag - nui.project(w * (mag - f_template)) / w
    return yhat, f_template, theta
