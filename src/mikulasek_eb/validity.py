"""Verdict on a finished fit: is the adopted template a believable eclipse model?

A converged least-squares fit is not a good fit. On under-sampled eclipses the solver can
return ``success`` with a template that has no eclipse at the data (a needle of
Gamma -> 0 and A -> infinity), and the rms on the samples stays modest. This module
looks at the finished template and the data and gives one of three statuses:

``ok``
    No check failed.
``bound-active``
    A parameter or a derived width is outside the range of a real eclipse
    (Gamma, FWHM, depth). The numbers describe a numerical artefact, not a star.
``unresolved``
    The checks could not confirm the template: it does not follow the data in an
    eclipse core, the exposure integral has not converged, or there is no data in a core.

Only ``ok`` can be timed (``api.time`` refuses the rest). The limits below are design
choices of this package, not values from Mikulasek (2015); the paper sets no bounds.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

import numpy as np

from .errors import UnreliableSolution
from .model import PROFILES, EBModel
from .tuning import initial_guess, noise_floor, out_of_eclipse_mask, residuals

logger = logging.getLogger(__name__)

STATUS_OK = "ok"
STATUS_BOUND_ACTIVE = "bound-active"
STATUS_UNRESOLVED = "unresolved"

# Gamma of a real eclipse. Paper Table 1 has 0.62 to 1.7; Fig. 1 draws 1/2. Total or
# contact eclipses with a flat bottom need a large Gamma, hence the high cap.
GAMMA_MIN = 0.3
GAMMA_MAX = 30.0
# Width D of one profile copy (cycles). The ceiling only keeps D finite; the FWHM limit
# below is the one that judges the eclipse.
D_MIN = 1e-3
D_MAX = 0.5
# A value this close to a bound (relative, absolute for a bound of zero) is on the bound.
AT_BOUND_REL = 1e-4
AT_BOUND_ABS = 1e-6
# Largest full width at half depth of one component (cycles): a primary eclipse of a
# circular binary cannot be wider than about half an orbit.
FWHM_MAX = 0.5
# Smallest full width at half depth, as a fraction of the exposure in phase.
FWHM_MIN_OVER_EXPOSURE = 0.5
# Amplitude of one profile copy against the peak-to-peak range of the data. A is measured
# from the template's out-of-eclipse mean, and harmonics can offset it, so it may exceed the
# depth below the local continuum (XY Boo does); it cannot exceed the data range by a factor.
AMPLITUDE_MAX_OVER_RANGE = 2.0
RANGE_PERCENTILES = (0.5, 99.5)
# Core of an eclipse for the agreement test, as a fraction of the data FWHM (each side).
CORE_HALF_OVER_FWHM = 0.5
# The template may miss the core mean by this fraction of the folded depth.
CORE_MISS_OVER_DEPTH = 0.2
CORE_MISS_OVER_SE = 5.0
CORE_MIN_POINTS = 3
# Curvature range for a warning only (paper Table 1: -0.34 to +0.10).
C_WARN = (-0.6, 0.3)
# rms over the noise floor above which a warning says the residuals are structured.
RMS_NOISE_WARN = 1.5
FINE_GRID_N = 4001
FWHM_GRID_N = 40001
SUBSAMPLE_FACTOR = 4


@dataclass
class FitVerdict:
    """Outcome of ``assess_fit``.

    Attributes:
        status (str): ``ok``, ``bound-active`` or ``unresolved``.
        reasons (list[str]): Why the status is not ``ok``; empty when it is.
        warnings (list[str]): Notes that do not change the status.
    """

    status: str
    reasons: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        """True when the status is ``ok``."""
        return self.status == STATUS_OK

    def to_stats(self) -> dict:
        """Entries for ``ModelSolution.stats``.

        Returns:
            dict: ``status``, ``status_reasons``, ``status_warnings``.
        """
        return dict(
            status=self.status,
            status_reasons=list(self.reasons),
            status_warnings=list(self.warnings),
        )


def verdict_from_stats(stats: dict) -> FitVerdict:
    """Rebuild a verdict from ``ModelSolution.stats``.

    Args:
        stats (dict): Statistics of a solution.

    Returns:
        FitVerdict: The stored verdict.

    Raises:
        UnreliableSolution: If the solution carries no status (it was made by an older
            version, or by code that skipped the assessment). Refit it.
    """
    if "status" not in stats:
        raise UnreliableSolution(
            "The solution has no fit status (made before the validity check). Refit it."
        )
    return FitVerdict(
        status=stats["status"],
        reasons=list(stats.get("status_reasons", [])),
        warnings=list(stats.get("status_warnings", [])),
    )


def require_ok(stats: dict) -> None:
    """Refuse a solution whose status is not ``ok``.

    Args:
        stats (dict): Statistics of a solution.

    Raises:
        UnreliableSolution: If the status is missing or is not ``ok``.
    """
    verdict = verdict_from_stats(stats)
    if not verdict.ok:
        raise UnreliableSolution(
            f"Fit status is '{verdict.status}': " + "; ".join(verdict.reasons)
        )


def components(model: EBModel, p: dict) -> list[dict]:
    """List the profile copies of a template, with their own shape parameters.

    Args:
        model (EBModel): Model that defines the profile.
        p (dict): Template parameters.

    Returns:
        list[dict]: One entry per copy: ``name``, ``centre`` (0 or 0.5), ``A``, ``D``,
        ``G``, ``C``.
    """
    out = []
    for k in (1, 2):
        out.append(
            dict(
                name=f"eclipse {k}",
                centre=0.5 * (k - 1),
                A=float(p[f"A{k}"]),
                D=float(p.get(f"D{k}", p["D1"])),
                G=float(p.get(f"G{k}", p["G1"])),
                C=float(p.get(f"C{k}", p.get("C1", 0.0))),
                signed=False,
            )
        )
        if f"A{k}b" in p:
            out.append(
                dict(
                    name=f"eclipse {k} second component",
                    centre=0.5 * (k - 1),
                    A=float(p[f"A{k}b"]),
                    D=float(p[f"D{k}b"]),
                    G=float(p[f"G{k}b"]),
                    C=0.0,
                    signed=True,
                )
            )
    return out


def component_fwhm(model: EBModel, comp: dict) -> float:
    """Full width at half depth of one profile copy, measured on a fine grid.

    Args:
        model (EBModel): Model that defines the profile.
        comp (dict): One entry of ``components``.

    Returns:
        float: FWHM in cycles (grid step 2.5e-5). A needle narrower than the step
        returns the step.
    """
    phi = np.linspace(-0.5, 0.5, FWHM_GRID_N)
    with np.errstate(all="ignore"):
        values = PROFILES[model.profile](phi, D=comp["D"], G=comp["G"], C=comp["C"])
    peak = float(values[len(values) // 2])
    if not np.isfinite(peak) or peak <= 0.0:
        return 0.0
    above = np.isfinite(values) & (values >= 0.5 * peak)
    return max(float(np.count_nonzero(above)), 1.0) * (phi[1] - phi[0])


def amplitude_scale(mag: np.ndarray) -> float:
    """Peak-to-peak range of the magnitudes, robust to a few outliers.

    Args:
        mag (ndarray): Magnitudes.

    Returns:
        float: Range between the 0.5 and 99.5 percentiles (mag).
    """
    low, high = np.percentile(np.asarray(mag, float), RANGE_PERCENTILES)
    return float(high - low)


def shape_bounds(scale: float) -> dict:
    """Bounds on the eclipse-shape parameters, shared by the solver and the verdict.

    Args:
        scale (float): ``amplitude_scale`` of the data (mag).

    Returns:
        dict: ``{name: (low, high)}`` for A, D and G of both eclipses and of their
        second components. The curvature C and the ephemeris are not bounded.
    """
    limit = AMPLITUDE_MAX_OVER_RANGE * scale
    out = {}
    for k in (1, 2):
        out[f"A{k}"] = (0.0, limit)
        out[f"A{k}b"] = (-limit, limit)
        for key in (f"{k}", f"{k}b"):
            out[f"D{key}"] = (D_MIN, D_MAX)
            out[f"G{key}"] = (GAMMA_MIN, GAMMA_MAX)
    return out


def _on_bound(value: float, low: float, high: float) -> str | None:
    """Say which bound a value is on or beyond.

    Args:
        value (float): Parameter value.
        low (float): Lower bound.
        high (float): Upper bound.

    Returns:
        str | None: ``"low"`` or ``"high"``, or None when the value is inside.
    """

    def close(edge: float) -> bool:
        """True when the value is within tolerance of the edge."""
        tol = AT_BOUND_ABS if edge == 0.0 else AT_BOUND_REL * abs(edge)
        return abs(value - edge) <= tol

    if not np.isfinite(value) or value < low or close(low):
        return "low"
    if value > high or close(high):
        return "high"
    return None


def limit_reasons(
    model: EBModel,
    p: dict,
    scale: float,
    exposure_phase: float | None,
    *,
    shape: bool = True,
) -> list[str]:
    """Limits on Gamma, FWHM and depth of each profile copy.

    Args:
        model (EBModel): Model.
        p (dict): Template parameters.
        scale (float): ``amplitude_scale`` of the data (mag).
        exposure_phase (float | None): Exposure in cycles, or None.
        shape (bool): Check the shape limits (D, Gamma, FWHM). False checks the
            depth limits only.

    Returns:
        list[str]: One sentence per violated limit.
    """
    reasons = []
    for key, (low, high) in shape_bounds(scale).items():
        if key not in p or (not shape and not key.startswith("A")):
            continue
        side = _on_bound(float(p[key]), low, high)
        if side is not None:
            reasons.append(
                f"{key}={p[key]:.4g} is on or beyond its {side} bound "
                f"({low:.4g} to {high:.4g})"
            )
    if not shape:
        return reasons
    for comp in components(model, p):
        name = comp["name"]
        if comp["D"] <= 0.0:
            reasons.append(f"{name}: width D={comp['D']:.3g} is not positive")
            continue
        fwhm = component_fwhm(model, comp)
        if fwhm > FWHM_MAX:
            reasons.append(f"{name}: FWHM={fwhm:.3g} cycles is wider than {FWHM_MAX}")
        if exposure_phase is not None and fwhm < FWHM_MIN_OVER_EXPOSURE * exposure_phase:
            reasons.append(
                f"{name}: FWHM={fwhm:.3g} cycles is narrower than "
                f"{FWHM_MIN_OVER_EXPOSURE} of the exposure ({exposure_phase:.3g} cycles)"
            )
    return reasons


def _core_reasons(res: np.ndarray, th: np.ndarray, g: dict, noise: float) -> list[str]:
    """Check that the template follows the data in each eclipse core.

    A template with the primary removed leaves the whole eclipse depth in the residual of
    the core. This is tested per minimum, so a healthy secondary cannot hide it.

    Args:
        res (ndarray): Residuals after template and baseline (mag).
        th (ndarray): Phase (cycles).
        g (dict): Folded start: ``A1``, ``A2``, ``fwhm``.
        noise (float): Out-of-eclipse noise (mag).

    Returns:
        list[str]: One sentence per minimum that fails.
    """
    reasons = []
    half = CORE_HALF_OVER_FWHM * float(g["fwhm"])
    for k, centre in ((1, 0.0), (2, 0.5)):
        d = th - centre
        d = d - np.round(d)
        core = np.abs(d) < half
        n = int(np.count_nonzero(core))
        if n < CORE_MIN_POINTS:
            reasons.append(
                f"eclipse {k}: only {n} points in the core, the template cannot be checked"
            )
            continue
        mean = float(np.mean(res[core]))
        se = noise / np.sqrt(n)
        depth = max(float(g[f"A{k}"]), 0.0)
        if abs(mean) > max(CORE_MISS_OVER_DEPTH * depth, CORE_MISS_OVER_SE * se):
            reasons.append(
                f"eclipse {k}: the template misses the data in the core by "
                f"{mean:.4g} mag (folded depth {depth:.3f} mag, {n} points)"
            )
    return reasons


def _exposure_reason(model: EBModel, p: dict, noise: float) -> str | None:
    """Check that the exposure integral has converged.

    The template is evaluated with the phase grid of the model (or with ``nsub`` for the
    older average in magnitudes) and with one ``SUBSAMPLE_FACTOR`` times finer. A spike
    narrower than a step gives a different result on the two.

    Args:
        model (EBModel): Model with exposure integration.
        p (dict): Template parameters.
        noise (float): Out-of-eclipse noise (mag).

    Returns:
        str | None: A sentence when the two differ by more than the noise, else None.
    """
    if model.exposure_days is None or model.nsub == 1:
        return None
    name = "exposure_grid" if model.nsub is None else "nsub"
    steps = getattr(model, name)
    fine = EBModel(
        profile=model.profile,
        harmonics=model.harmonics,
        ocon=model.ocon,
        kterm=model.kterm,
        exposure_days=model.exposure_days,
        period_days=model.period_days,
        **{name: SUBSAMPLE_FACTOR * steps},
    )
    grid = np.linspace(-0.5, 0.5, FINE_GRID_N)
    with np.errstate(all="ignore"):
        diff = float(np.max(np.abs(model(grid, p) - fine(grid, p))))
    if not np.isfinite(diff) or diff > noise:
        return (
            f"the exposure integral has not converged: {name}={steps} and "
            f"{SUBSAMPLE_FACTOR * steps} differ by {diff:.4g} mag (noise {noise:.4g} mag)"
        )
    return None


def assess_fit(
    t_mjd: np.ndarray,
    mag: np.ndarray,
    sig: np.ndarray,
    period_days: float,
    model: EBModel,
    result,
    *,
    seg: np.ndarray | None = None,
    order: int = 1,
    start: dict | None = None,
    noise: float | None = None,
    scale: float | None = None,
    frozen_shape: bool = False,
) -> FitVerdict:
    """Decide whether the adopted template is a believable eclipse model.

    With ``frozen_shape=True`` (a borrowed fit whose eclipse shape is held at the values
    of a reference solution, which was judged on its own data) the shape limits (D,
    Gamma, FWHM against the cycle and against the exposure) and the core point count
    do not decide the status: they are reported as warnings. The depth limits, the
    core-miss test and the exposure-integral test still decide it.

    Args:
        t_mjd (ndarray): Times used in the fit (MJD).
        mag (ndarray): Magnitudes.
        sig (ndarray): Catalogue errors (mag).
        period_days (float): Period used to fold the data (days).
        model (EBModel): Fitted model.
        result (FitResult): Adopted fit.
        seg (ndarray | None): Baseline segment ids.
        order (int): Baseline polynomial degree.
        start (dict | None): Folded start with ``A1``, ``A2``, ``fwhm``. None measures it
            from the data.
        noise (float | None): Out-of-eclipse noise (mag). None measures it from the data.
        scale (float | None): ``amplitude_scale`` used for the solver bounds. None measures it
            from ``mag``.
        frozen_shape (bool): The eclipse shape was not fitted (see above).

    Returns:
        FitVerdict: Status, reasons and warnings.
    """
    g = initial_guess(t_mjd, mag, period_days) if start is None else start
    if noise is None:
        ephem0 = dict(M0=g["M0"], P0=period_days, Pdot=0.0)
        noise = noise_floor(t_mjd, mag, mask=out_of_eclipse_mask(t_mjd, ephem0, g["fwhm"]))
    if scale is None:
        scale = amplitude_scale(mag)
    exposure_phase = (
        None if model.exposure_days is None else model.exposure_days / model.period_days
    )
    bound_reasons = limit_reasons(
        model, result.p, scale, exposure_phase, shape=not frozen_shape
    )
    warnings = []
    if frozen_shape:
        warnings += [
            f"shape frozen from the reference, not judged here: {r}"
            for r in limit_reasons(model, result.p, scale, exposure_phase)
            if r not in bound_reasons
        ]

    unresolved = [] if result.success else [result.stop_note or "the fit did not converge"]
    with np.errstate(all="ignore"):
        res, th = residuals(t_mjd, mag, sig, model, result, seg=seg, order=order)
    if not np.all(np.isfinite(res)):
        unresolved.append("the residuals are not finite")
    else:
        for reason in _core_reasons(res, th, g, noise):
            if frozen_shape and "points in the core" in reason:
                warnings.append(f"shape frozen from the reference: {reason}")
            else:
                unresolved.append(reason)
    comb = _exposure_reason(model, result.p, noise)
    if comb:
        unresolved.append(comb)

    for key in ("C1", "C2"):
        if key in result.p and not C_WARN[0] <= result.p[key] <= C_WARN[1]:
            warnings.append(f"{key}={result.p[key]:.3g} outside {C_WARN}")
    if result.rms > RMS_NOISE_WARN * noise:
        warnings.append(
            f"rms/noise={result.rms / noise:.2f} exceeds {RMS_NOISE_WARN}: the template "
            "leaves structure in the residuals (status ok means numerically sound, not a good fit)"
        )
    if result.rank_deficient:
        warnings.append("the Jacobian is rank deficient: parameter errors are unreliable")

    if bound_reasons:
        verdict = FitVerdict(STATUS_BOUND_ACTIVE, bound_reasons + unresolved, warnings)
    elif unresolved:
        verdict = FitVerdict(STATUS_UNRESOLVED, unresolved, warnings)
    else:
        verdict = FitVerdict(STATUS_OK, [], warnings)
    if verdict.ok:
        logger.info("fit status ok%s", f" ({'; '.join(warnings)})" if warnings else "")
    else:
        logger.error("fit status %s: %s", verdict.status, "; ".join(verdict.reasons))
    return verdict
