"""Both-walls virtual minima and ASCII times-of-minima files (JD, error).

Numbering follows the standing T0 rule: ``E = round(2*(JD - T0)/P)/2``. T0 is the VOTable epoch, not fitted M0. Integer E is the eclipse nearest phase 0 of that T0 fold, which need not be the deeper minimum in the data.
"""

from __future__ import annotations

import dataclasses
import hashlib
import json
import logging

import numpy as np

from .config import (  # noqa: F401
    BALANCE_RATIO,
    HALF_ORBIT_WINDOW,
    MIN_POINTS_EACH_SIDE,
    MIN_POINTS_PER_EVENT,
    LOCAL_WINDOWS,
    MAX_SIGMA_FACTOR,
    TIMING_BASELINE_ORDER,
    TimingRecipe,
)
from .tuning import clip_timings, wall_band
from .timing import fit_ephemeris, virtual_minima
from .helpers import mjd_to_jd
from .model import predicted_time
from pathlib import Path

logger = logging.getLogger(__name__)


# Defaults of the timing recipe live in ``config``; re-exported under their old names.
# HALF_ORBIT_WINDOW is quadrature to quadrature; the engine caps virtual_minima there.


# Column separator in the two-column ASCII files.
COL_SEP = "   "


# Integer E if |E - round(E)| is below this (primary on the T0 fold).
INTEGER_E_ABS_TOL = 1e-6


def eclipse_number_from_t0(t_jd: np.ndarray, t0_jd: float, period: float) -> np.ndarray:
    """Eclipse number from T0: integer primary-on-T0-fold, n+0.5 secondary.

    Args:
        t_jd (ndarray): Times of minima as absolute JD (days).
        t0_jd (float): VOTable epoch as absolute JD.
        period (float): Orbital period (days).

    Returns:
        ndarray: ``E = round(2 (JD - T0) / P) / 2``.
    """
    return np.round(2.0 * (np.asarray(t_jd, dtype=float) - t0_jd) / period) / 2.0


def assign_e_from_t0(vm: dict, t0_jd: float, period: float) -> dict:
    """Replace fitted eclipse numbers by E counted from the VOTable epoch.

    Args:
        vm (dict): Timing arrays; ``T`` must be absolute JD.
        t0_jd (float): Folding T0 as absolute JD.
        period (float): Orbital period (days).

    Returns:
        dict: Copy with ``E`` from T0.
    """
    out = {k: np.asarray(v) for k, v in vm.items()}
    out["E"] = eclipse_number_from_t0(out["T"], t0_jd, period)
    return out


def is_primary_on_t0_fold(e_num: np.ndarray) -> np.ndarray:
    """True for integer E (eclipse nearest phase 0 of the T0 fold).

    Args:
        e_num (ndarray): Eclipse numbers E.

    Returns:
        ndarray: Boolean mask.
    """
    e_num = np.asarray(e_num, dtype=float)
    return np.abs(e_num - np.round(e_num)) < INTEGER_E_ABS_TOL


def empty_timings() -> dict:
    """Return an empty virtual-minima dict.

    Returns:
        dict: Zero-length arrays.
    """
    return {
        k: np.array([])
        for k in (
            "E",
            "T",
            "sigma",
            "delta",
            "n",
            "rchi2",
            "walls_ok",
            "n_before",
            "n_after",
            "balanced",
            "coverage",
            "window_complete",
            "outlier",
        )
    }


def has_timings(vm: dict | None) -> bool:
    """True if ``vm`` contains at least one time of minimum.

    Args:
        vm (dict | None): Timing arrays, or None.

    Returns:
        bool: Whether any events are present.
    """
    return vm is not None and len(np.asarray(vm.get("T", []))) > 0


def select_eclipses(vm: dict, which: str) -> dict:
    """Keep T0-fold primary, secondary, or all events.

    Args:
        vm (dict): Timing arrays with E from T0.
        which (str): ``all``, ``primary``, or ``secondary``.

    Returns:
        dict: Filtered copy (may be empty).

    Raises:
        ValueError: If ``which`` is unknown.
    """
    n = len(np.asarray(vm.get("E", [])))
    if n == 0:
        return empty_timings()
    if which == "all":
        keep = np.ones(n, dtype=bool)
    elif which == "primary":
        keep = is_primary_on_t0_fold(vm["E"])
    elif which == "secondary":
        keep = ~is_primary_on_t0_fold(vm["E"])
    else:
        raise ValueError(f"Unknown eclipse selection {which!r}.")
    return {k: np.asarray(v)[keep] for k, v in vm.items()}


def find_outliers(
    vm: dict, deg: int = 1, max_sigma_factor: float = MAX_SIGMA_FACTOR
) -> np.ndarray:
    """Minima with a very large error, or far from a polynomial ephemeris.

    An outlier is not always a bad time: a real change of the period can look the same.

    Args:
        vm (dict): Timing arrays with ``E``, ``T`` and ``sigma``.
        deg (int): Degree of the ephemeris (1: constant period).
        max_sigma_factor (float): An error above this times the median error is an outlier.

    Returns:
        ndarray: True for an outlier: the error is too large, or the O-C of the others is
        exceeded by 4 sigma (``tuning.clip_timings``).
    """
    if not has_timings(vm):
        return np.zeros(0, dtype=bool)
    good = vm["sigma"] < max_sigma_factor * np.median(vm["sigma"])
    if good.any():
        good[good] = clip_timings({k: np.asarray(vm[k])[good] for k in ("E", "T", "sigma")}, deg)
    return ~good


def time_both_walls(
    t_mjd,
    mag,
    sig,
    model,
    r,
    window: float,
    which: str,
    t0_jd: float,
    period: float,
    *,
    require_contact_walls: bool = False,
    clip_outliers: bool = False,
    rejected: list | None = None,
    baseline_order: int = TIMING_BASELINE_ORDER,
    max_sigma_factor: float = MAX_SIGMA_FACTOR,
    min_points: int = MIN_POINTS_PER_EVENT,
    min_each_side: int = MIN_POINTS_EACH_SIDE,
    allow_overlap: bool = False,
) -> dict:
    """Time eclipses; convert T to JD and number E from T0.

    The 90-to-10 percent wall test is always computed and stored as ``walls_ok``.
    ``require_contact_walls=True`` also refuses events that fail it. The default
    is False: those events are timed and flagged.

    Args:
        t_mjd (ndarray): Optimiser times (MJD).
        mag (ndarray): Magnitudes.
        sig (ndarray): Catalogue magnitude uncertainties.
        model: Frozen ``EBModel``.
        r: Global fit (template and ephemeris in MJD).
        window (float): Phase half-width (capped at 0.25 by ``virtual_minima`` unless
            ``allow_overlap``).
        which (str): ``all``, ``primary``, or ``secondary`` on the T0 fold.
        t0_jd (float): VOTable epoch as absolute JD.
        period (float): Period used to number E (VOTable PARAM, days).
        require_contact_walls (bool): If True, refuse events that fail the wall test.
            False (default) times them and sets ``walls_ok``.
        clip_outliers (bool): If True, outliers (``find_outliers``) are removed and recorded in
            ``rejected``. False (default) keeps them, with the flag ``outlier``.
        rejected (list | None): If given, receives one dict per eclipse of
            type ``which`` that was not timed: ``E`` (from T0), ``T_pred_jd``
            (predicted mid-eclipse, absolute JD), ``reason`` and ``detail``
            (see ``virtual_minima``).
        baseline_order (int): Per-event polynomial degree.
        max_sigma_factor (float): An error above this times the median marks an outlier.
        min_points (int): Minimum points in the window of one event.
        min_each_side (int): Minimum points on each side of the predicted centre.
        allow_overlap (bool): Allow windows above 0.25 (overlapping events).

    Returns:
        dict: Timings with ``T`` as absolute JD and E from T0.
    """
    wb = wall_band(model, r.p)
    engine_rejected: list = []
    vm = virtual_minima(
        t_mjd,
        mag,
        sig,
        model,
        r.p,
        r.ephem,
        window=window,
        order=baseline_order,
        free=(),
        min_points=min_points,
        min_each_side=min_each_side,
        wall_band=wb,
        reject_uncovered_walls=require_contact_walls,
        rejected=engine_rejected,
        allow_overlap=allow_overlap,
    )
    if rejected is not None:
        rejected.extend(
            _annotate_rejections(engine_rejected, r.ephem, which, t0_jd, period)
        )
    if not has_timings(vm):
        logger.warning("No events at window=%.2f (%s).", window, which)
        return empty_timings()
    vm = {k: np.asarray(v) for k, v in vm.items()}
    vm["T"] = mjd_to_jd(vm["T"])
    vm = assign_e_from_t0(vm, t0_jd, period)
    vm = select_eclipses(vm, which)
    vm["outlier"] = find_outliers(vm, max_sigma_factor=max_sigma_factor)
    found = np.flatnonzero(vm["outlier"])
    if len(found):
        logger.warning(
            "%s: %d of %d minima are outliers (%s): %s",
            which,
            len(found),
            len(vm["T"]),
            "removed" if clip_outliers else "kept and flagged",
            ", ".join(f"E={vm['E'][i]:g}" for i in found),
        )
    if clip_outliers:
        if rejected is not None:
            rejected.extend(
                dict(
                    E=float(vm["E"][i]),
                    T_pred_jd=float(vm["T"][i] - vm["delta"][i]),
                    reason="outlier",
                    detail=f"T_jd={vm['T'][i]:.6f} sigma_days={vm['sigma'][i]:.6f}",
                )
                for i in found
            )
        vm = {k: v[~vm["outlier"]] for k, v in vm.items()}
    if not has_timings(vm):
        logger.warning("No %s events left at window=%.2f.", which, window)
    return vm


def time_with_recipe(
    t_mjd,
    mag,
    sig,
    model,
    r,
    which: str,
    t0_jd: float,
    period: float,
    recipe: TimingRecipe,
    rejected: list | None = None,
) -> dict:
    """Time one eclipse type with a ``TimingRecipe`` (the same recipe can serve many light curves).

    Args:
        t_mjd (ndarray): Times (MJD).
        mag (ndarray): Magnitudes.
        sig (ndarray): Magnitude errors.
        model (EBModel): Template model.
        r (FitResult): Fit providing the template and ephemeris (``template = "own"``).
        which (str): ``all``, ``primary`` or ``secondary`` on the T0 fold.
        t0_jd (float): Folding T0 as absolute JD.
        period (float): Period for T0 numbering (days).
        recipe (TimingRecipe): Timing method.
        rejected (list | None): Receives the events that could not be timed.

    Returns:
        dict: Timings, see ``time_both_walls``.
    """
    return time_both_walls(
        t_mjd,
        mag,
        sig,
        model,
        r,
        recipe.window,
        which,
        t0_jd,
        period,
        require_contact_walls=recipe.require_contact_walls,
        clip_outliers=recipe.clip_outliers,
        rejected=rejected,
        baseline_order=recipe.baseline_order,
        max_sigma_factor=recipe.max_sigma_factor,
        min_points=recipe.min_points,
        min_each_side=recipe.min_each_side,
        allow_overlap=recipe.allow_overlapping_windows,
    )


def _annotate_rejections(
    engine_rejected: list, ephem: dict, which: str, t0_jd: float, period: float
) -> list:
    """Convert engine rejections to T0-fold numbering and select one eclipse type.

    Args:
        engine_rejected (list): Dicts from ``virtual_minima`` (``E`` counted from
            the fitted M0).
        ephem (dict): Fitted ephemeris in MJD (M0, P0, optional Pdot).
        which (str): ``all``, ``primary`` or ``secondary`` on the T0 fold.
        t0_jd (float): Folding T0 as absolute JD.
        period (float): Period used for T0 numbering (days).

    Returns:
        list: Dicts with ``E`` from T0, ``T_pred_jd``, ``reason`` and ``detail``.
    """
    out = []
    for row in engine_rejected:
        t_pred_jd = float(
            mjd_to_jd(
                predicted_time(
                    row["E"], ephem["M0"], ephem["P0"], ephem.get("Pdot", 0.0)
                )
            )
        )
        e_t0 = float(eclipse_number_from_t0(t_pred_jd, t0_jd, period))
        primary = bool(is_primary_on_t0_fold(e_t0))
        if which == "primary" and not primary:
            continue
        if which == "secondary" and primary:
            continue
        out.append(
            dict(
                E=e_t0, T_pred_jd=t_pred_jd, reason=row["reason"], detail=row["detail"]
            )
        )
    return out


def choose_local_window(
    t_mjd,
    mag,
    sig,
    model,
    r,
    which: str,
    t0_jd: float,
    period: float,
) -> tuple[float | None, dict]:
    """Pick the local window with the smallest O-C rms (both-walls only).

    Args:
        t_mjd (ndarray): Optimiser times (MJD).
        mag (ndarray): Magnitudes.
        sig (ndarray): Uncertainties.
        model: Frozen template.
        r: Global fit.
        which (str): ``primary`` or ``secondary`` on the T0 fold.
        t0_jd (float): VOTable epoch as absolute JD.
        period (float): Period (days).

    Returns:
        tuple[float | None, dict]: Chosen window and timings, or (None, empty).
    """
    rows = []
    by_w = {}
    logger.info("local window scan (%s, both-walls only)", which)
    for w in LOCAL_WINDOWS:
        v = time_both_walls(t_mjd, mag, sig, model, r, w, which, t0_jd, period)
        if not has_timings(v):
            logger.info("  window=%.2f  N=0 (skip)", w)
            continue
        _, res, _ = fit_ephemeris(v["T"], v["sigma"], v["E"], deg=1)
        med_s = 86400.0 * np.median(v["sigma"])
        oc_rms = 86400.0 * res.std()
        logger.info(
            "  window=%.2f  N=%s  med.sigma=%.1f s  O-C rms=%.1f s",
            w,
            len(v["T"]),
            med_s,
            oc_rms,
        )
        rows.append((w, oc_rms))
        by_w[w] = v
    if not rows:
        logger.warning("No local window with both-walls %s events.", which)
        return None, empty_timings()
    win = min(rows, key=lambda row: row[1])[0]
    logger.info("Chosen local window for %s: %.2f (smallest O-C rms)", which, win)
    return win, by_w[win]


def write_timing_ascii(
    path: Path,
    vm: dict,
    *,
    lightcurve: Path,
    period: float,
    t0_jd: float,
    method: str,
    window: float,
    events: str,
    extra_comments: list[str],
    timescale: str | None = None,
    coverage_line: str = (
        "coverage: observations on both sides of mid-eclipse; "
        "90-10 percent contact wall_band not required"
    ),
    rejected: list | None = None,
    recipe: TimingRecipe | None = None,
    features=None,
) -> None:
    """Write times of minima as two-column ASCII (JD, error in days).

    Args:
        path (Path): Output file.
        vm (dict): Cleaned timings (T, sigma in absolute JD days).
        lightcurve (Path): Source VOTable.
        period (float): Period used for O-C numbering (days).
        t0_jd (float): T0 as absolute JD.
        method (str): Timing method label.
        window (float): Phase window used.
        events (str): Which eclipses are in the file.
        extra_comments (list[str]): Extra metadata lines (without the hash).
        timescale (str, optional): TIMESYS timescale for the header.
        coverage_line (str): Header line describing the coverage cut.
        rejected (list | None): Eclipses of this type that were not timed (from
            ``time_both_walls``); written to the header with their reason.
        recipe (TimingRecipe | None): Recipe used; its JSON and hash go to the header and
            its baseline order replaces the default one.
        features (Features | None): Measured light-curve features; their JSON and hash go
            to the header.
    """
    if not has_timings(vm):
        logger.warning("skip %s: no timings to write", path)
        return
    jd = np.asarray(vm["T"], dtype=float)
    err = np.asarray(vm["sigma"], dtype=float)
    order = np.argsort(jd)
    ts_label = timescale if timescale else "undeclared"
    lines = [
        f"# lightcurve: {lightcurve}",
        f"# period_days: {period}",
        f"# t0_jd: {t0_jd:.10f}",
        "# folding: E = round(2*(JD-T0)/P)/2 from the VOTable epoch T0",
        "# T0 is the numbering origin, not required to be Min I in this light curve",
        "# integer E: eclipse nearest phase 0 of that T0 fold; n+0.5: nearest 0.5",
        f"# method: {method}",
        f"# window_phase: {window}",
        f"# events: {events}",
        f"# {coverage_line}",
        f"# timing_baseline_order: {recipe.baseline_order if recipe else TIMING_BASELINE_ORDER}",
        f"# time_system: Julian Date, J0=0 (TIMESYS timescale={ts_label})",
        "# columns: jd   error_of_time_of_minimum",
        "# units: day   day",
        "# quoted errors are formal fit sigma, not empirical O-C scatter",
    ]
    for c in extra_comments:
        lines.append(f"# {c}")
    if recipe is not None:
        recipe_json = json.dumps(
            dataclasses.asdict(recipe), sort_keys=True, separators=(",", ":")
        )
        lines.append(f"# timing_recipe: {recipe_json}")
        lines.append(
            f"# timing_recipe_hash: {hashlib.sha256(recipe_json.encode()).hexdigest()[:12]}"
        )
    if features is not None:
        lines.append(f"# features: {features.to_json(indent=None)}")
        lines.append(f"# features_hash: {features.features_hash()}")
    if rejected is not None:
        reasons = sorted({row["reason"] for row in rejected})
        counts = ", ".join(
            f"{reason}={sum(1 for row in rejected if row['reason'] == reason)}"
            for reason in reasons
        )
        lines.append(
            f"# rejected_events: {len(rejected)}" + (f" ({counts})" if counts else "")
        )
        for row in sorted(rejected, key=lambda x: x["E"]):
            lines.append(
                f"# rejected E={row['E']:+.1f} T_pred_jd={row['T_pred_jd']:.5f} "
                f"{row['reason']} {row['detail']}"
            )
    if "coverage" in vm:
        cut = [i for i in order if not vm["window_complete"][i]]
        lines.append(f"# incomplete_windows: {len(cut)} (timed; errors can be larger than quoted)")
        for i in cut:
            lines.append(
                f"# incomplete window E={vm['E'][i]:+.1f} jd={jd[i]:.5f} "
                f"coverage={vm['coverage'][i]:.2f}"
            )
    if "outlier" in vm:
        odd = [i for i in order if vm["outlier"][i]]
        lines.append(f"# outliers: {len(odd)} (kept; large error or far from a linear ephemeris)")
        for i in odd:
            lines.append(f"# outlier E={vm['E'][i]:+.1f} jd={jd[i]:.5f}")
    for i in order:
        lines.append(f"{jd[i]:.10f}{COL_SEP}{err[i]:.10f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    logger.info("wrote %s N=%s", path, len(order))
