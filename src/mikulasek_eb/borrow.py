"""Borrowing a model between light curves of the same star.

A reference ``ModelSolution`` (for example from a high-cadence light curve) supplies the
model structure and the starting values. A ``ParameterPlan`` names the parameter groups
that are fitted to the new light curve; all other parameters stay at the reference values.
The new light curve keeps its own exposure, baseline and clipping settings (``DataSetup``).

Groups:
    ``shape``       D, Gamma, C, K of every eclipse and second component.
    ``widths``      D alone of every eclipse and second component (Gamma, C, K stay).
    ``amplitudes``  A of every eclipse and second component.
    ``harmonics``   H<k> and the O'Connell term S1.
    ``zero_phase``  M0, the epoch of the primary minimum.
    ``period``      P0.

``shift_per_interval`` applies ``fit_borrowed`` to each of several intervals (for example
TESS sectors) and returns one time of minimum per interval: one shift of the whole
template, Mikulasek (2015) Eq. 9 with one interval per sector.

Borrowed values are fixed, not "soft starts": the fit is linear-baseline plus the free
groups only. Parameter errors are reported for the free parameters only.

When the plan frees neither ``shape`` nor ``widths``, the eclipse shape is the reference's,
which was judged on its own data. The status of the borrowed fit is then decided without
the shape limits and the core point count (``validity.assess_fit(frozen_shape=True)``):
they are listed in ``status_warnings``. This lets a template from a short cadence be
applied to a long cadence whose exposure is wider than the narrowest eclipse.
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field, replace

import numpy as np

from .api import FitOutput, validate_lightcurve
from .config import Config, DataSetup
from .errors import ConfigError, InvalidLightCurve
from .exposure import suggest_nsub
from .fitting import fit_global
from .model import PROFILES, EBModel
from .solution import ModelSolution, package_version, plain
from .helpers import absolute_jd_to_mjd, mjd_to_jd, out_of_eclipse_phase_mask
from .tuning import residuals
from .validity import amplitude_scale, assess_fit, shape_bounds

logger = logging.getLogger(__name__)

GROUPS = ("shape", "widths", "amplitudes", "harmonics", "zero_phase", "period")

_PARAMETER_PATTERNS = {
    "shape": re.compile(r"^[DGCK]\d+b?$"),
    "widths": re.compile(r"^D\d+b?$"),
    "amplitudes": re.compile(r"^A\d+b?$"),
    "harmonics": re.compile(r"^(H\d+|S1)$"),
}
_EPHEMERIS_GROUPS = {"zero_phase": "M0", "period": "P0"}


@dataclass(frozen=True)
class ParameterPlan:
    """Which parameter groups are fitted; the others keep the reference values.

    Attributes:
        free (tuple of str): Names from ``GROUPS`` that are fitted.
    """

    free: tuple = ("amplitudes", "zero_phase")

    def validate(self) -> ParameterPlan:
        """Check the group names.

        Returns:
            ParameterPlan: ``self``.

        Raises:
            ConfigError: If a group name is unknown or repeated.
        """
        bad = [g for g in self.free if g not in GROUPS]
        if bad:
            raise ConfigError(f"Unknown parameter groups {bad}; use {list(GROUPS)}.")
        if len(set(self.free)) != len(self.free):
            raise ConfigError(f"Repeated parameter groups in {list(self.free)}.")
        return self

    def to_dict(self) -> dict:
        """Plain-data form.

        Returns:
            dict: ``{"free": [...]}``.
        """
        return {"free": list(self.free)}

    @classmethod
    def from_dict(cls, data: dict) -> ParameterPlan:
        """Build a plan from ``to_dict`` output.

        Args:
            data (dict): Dictionary with the key ``free``.

        Returns:
            ParameterPlan: Validated plan.
        """
        return cls(free=tuple(data["free"])).validate()

    def free_names(self, params: dict) -> tuple[list, list]:
        """Split the parameter names into template and ephemeris names to fit.

        Args:
            params (dict): Template parameters of the reference solution.

        Returns:
            tuple: (template names, ephemeris names).
        """
        template = [
            n
            for n in params
            if any(
                g in self.free and rx.match(n) for g, rx in _PARAMETER_PATTERNS.items()
            )
        ]
        ephemeris = [e for g, e in _EPHEMERIS_GROUPS.items() if g in self.free]
        return template, ephemeris


def _narrowest_fwhm_cycles(profile: int, p: dict) -> float:
    """Narrowest full width at half depth of the main eclipse profiles (cycles).

    Args:
        profile (int): Table 2 profile number.
        p (dict): Template parameters (eclipse 2 shape defaults to eclipse 1).

    Returns:
        float: FWHM in cycles.
    """
    fn = PROFILES[profile]
    phi = np.linspace(0.0, 0.25, 20001)
    widths = []
    for k in (1, 2):
        D = p.get(f"D{k}", p["D1"])
        G = p.get(f"G{k}", p.get("G1"))
        C = p.get(f"C{k}", p.get("C1", 0.0))
        K = p.get(f"K{k}", p.get("K1", 0.0))
        y = np.asarray(fn(phi, D, G, C, K), float)
        widths.append(2.0 * phi[np.argmax(y < 0.5 * y[0])])
    return float(min(widths))


def fit_borrowed(
    t_mjd,
    mag,
    sig,
    reference: ModelSolution,
    data: DataSetup,
    plan: ParameterPlan | None = None,
    *,
    data_id: str | None = None,
) -> FitOutput:
    """Fit a light curve with a model borrowed from a reference solution.

    The model structure, ephemeris numbering (T0 and period of the reference input) and
    the policy and timing recipe come from the reference; the exposure, baseline and gap
    settings come from ``data``. Out-of-eclipse outliers are clipped as in the staged
    pipeline (``policy.clip_nsig``), then the fit is repeated once.

    Args:
        t_mjd (ndarray): Times (MJD), strictly increasing.
        mag (ndarray): Magnitudes.
        sig (ndarray): Magnitude errors.
        reference (ModelSolution): Solution to borrow from.
        data (DataSetup): Properties of this light curve.
        plan (ParameterPlan | None): Groups to fit; default amplitudes and zero phase.
        data_id (str | None): Identifier of the data for provenance.

    Returns:
        FitOutput: New solution (``pipeline`` is None) and the arrays used by the fit.

    Raises:
        InvalidLightCurve: If the input is invalid.
        ConfigError: If the plan or the data setup is invalid.
        FitDidNotConverge: If the solver fails.
    """
    plan = (plan or ParameterPlan()).validate()
    prov = reference.provenance
    validate_lightcurve(t_mjd, mag, sig, prov["period_input_days"], prov["epoch_jd"])
    t, y, s = (np.asarray(a, dtype=float) for a in (t_mjd, mag, sig))
    config = Config(
        reference.config.model,
        data,
        reference.config.policy,
        reference.config.timing,
        notes=reference.config.notes,
    ).validate()
    names, eph_names = plan.free_names(reference.p)
    if not names and not eph_names:
        raise ConfigError("The plan frees no parameter present in the reference.")
    if len(t) < 3 * (len(names) + len(eph_names)) + 10:
        raise InvalidLightCurve("Too few points for the free parameters of the plan.")

    spec = config.model
    period = prov["period_input_days"]
    if data.exposure_days is None:
        model = EBModel(spec.profile, spec.harmonics, spec.ocon, spec.kterm)
        exposure = None
    else:
        fwhm_days = _narrowest_fwhm_cycles(spec.profile, reference.p) * period
        nsub = data.exposure_nsub or suggest_nsub(data.exposure_days, fwhm_days)
        model = EBModel(
            spec.profile,
            spec.harmonics,
            spec.ocon,
            spec.kterm,
            exposure_days=data.exposure_days,
            nsub=nsub,
            period_days=period,
        )
        exposure = dict(days=data.exposure_days, nsub=nsub)
        logger.info(
            "borrowed fit: exposure %.1f s in %d sub-samples",
            86400.0 * data.exposure_days,
            nsub,
        )
    seg = (
        None
        if data.gap_split_days is None
        else np.cumsum(np.r_[0, np.diff(t) > data.gap_split_days])
    )
    order = data.baseline_order
    ephem0 = reference.ephem

    def run(tt, yy, ss, gg):
        """Fit the free groups to the given points."""
        return fit_global(
            tt,
            yy,
            ss,
            model,
            reference.p,
            names,
            ephem0,
            eph_names,
            seg=gg,
            order=order,
            bounds=bounds,
            max_evaluations=config.policy.max_evaluations,
        )

    amp_scale = amplitude_scale(y)
    bounds = shape_bounds(amp_scale) if config.policy.bounded_solver else None
    r = run(t, y, s, seg)
    res, th = residuals(t, y, s, model, r, seg=seg, order=order)
    oo = out_of_eclipse_phase_mask(th)
    mad = 1.4826 * np.median(np.abs(res[oo] - np.median(res[oo])))
    keep = np.ones(len(t), dtype=bool)
    keep[oo] = np.abs(res[oo]) < config.policy.clip_nsig * max(mad, 1e-8)
    n_clip = int((~keep).sum())
    logger.info("borrowed fit: clipped %d points (mad %.2f mmag)", n_clip, 1e3 * mad)
    if n_clip:
        t, y, s = t[keep], y[keep], s[keep]
        seg = None if seg is None else seg[keep]
        r = run(t, y, s, seg)

    stats = dict(
        chi2=r.chi2,
        dof=r.dof,
        rchi2=r.rchi2,
        rms_mag=r.rms,
        n_points=len(t),
        n_input=len(t_mjd),
        n_clipped=n_clip,
        rank_deficient=r.rank_deficient,
        two_component="A1b" in r.p,
    )
    stats.update(
        assess_fit(
            t,
            y,
            s,
            period,
            model,
            r,
            seg=seg,
            order=order,
            scale=amp_scale,
            frozen_shape=not ({"shape", "widths"} & set(plan.free)),
        ).to_stats()
    )
    solution = ModelSolution(
        config=config,
        params=plain(r.p),
        errors=plain(r.err),
        ephemeris=plain(r.ephem),
        stats=plain(stats),
        exposure=exposure,
        provenance=dict(
            data_id=data_id,
            epoch_jd=prov["epoch_jd"],
            period_input_days=period,
            package_version=package_version(),
            borrowed_from=reference.solution_hash(),
            plan=plan.to_dict(),
        ),
    )
    logger.info(
        "borrowed solution %s: rms %.2f mmag, %d of %d points",
        solution.solution_hash(),
        1e3 * r.rms,
        len(t),
        len(t_mjd),
    )
    return FitOutput(solution, t, y, s, None)


@dataclass
class IntervalShift:
    """One whole-template shift of one interval (``shift_per_interval``).

    Attributes:
        label (str): Name of the interval.
        E (int): Primary cycle number from T0 of the reference input, nearest to the
            middle of the interval; ``T`` is the primary of that cycle.
        T_jd (float): Fitted time of that primary (absolute JD): the fitted M0.
        sigma_days (float): Formal error of T (days).
        oc_days (float): T minus (T0 + E * P), with T0 and P of the reference input.
        status (str): Status of the interval fit; T is quotable only when ``ok``.
        status_reasons (list): Why it is not ``ok``.
        status_warnings (list): Warnings of the interval fit.
        rms_mag (float): Residual rms of the interval fit.
        n_points (int): Points used (after the out-of-eclipse clip).
        sigma_emp_days (float): Empirical error: standard deviation of the chunk times
            about their mean divided by the square root of their number; NaN with
            fewer than 3 ``ok`` chunks or when chunks are off.
        n_chunks (int): Chunks with status ``ok`` used for ``sigma_emp_days``.
        chunks (list): Per chunk: ``t_mid_mjd``, ``oc_days``, ``sigma_days``, ``n``,
            ``status``.
        solution (ModelSolution): The interval fit.
    """

    label: str
    E: int
    T_jd: float
    sigma_days: float
    oc_days: float
    status: str
    status_reasons: list
    status_warnings: list
    rms_mag: float
    n_points: int
    sigma_emp_days: float
    n_chunks: int
    chunks: list = field(default_factory=list)
    solution: ModelSolution | None = None

    def row(self) -> dict:
        """Plain-data form without the solution and the chunks (one table row).

        Returns:
            dict: Scalars, times in JD and errors in seconds.
        """
        return dict(
            label=self.label,
            E=self.E,
            T_jd=self.T_jd,
            oc_s=self.oc_days * 86400.0,
            sigma_s=self.sigma_days * 86400.0,
            sigma_emp_s=self.sigma_emp_days * 86400.0,
            n_chunks=self.n_chunks,
            status=self.status,
            status_reasons="; ".join(map(str, self.status_reasons)),
            rms_mmag=1e3 * self.rms_mag,
            n_points=self.n_points,
        )


def _interval_fit(t, y, s, reference, data, plan, data_id):
    """``fit_borrowed`` with M0 started at the primary nearest to the middle of ``t``.

    Returns:
        tuple: (FitOutput, E, T_jd, sigma_days, oc_days).
    """
    prov = reference.provenance
    period = float(prov["period_input_days"])
    t0_mjd = float(absolute_jd_to_mjd(prov["epoch_jd"]))
    E = int(round((float(np.mean(t)) - t0_mjd) / period))
    ref = replace(
        reference,
        ephemeris=dict(reference.ephem, M0=t0_mjd + E * period, P0=period, Pdot=0.0),
    )
    out = fit_borrowed(t, y, s, ref, data, plan, data_id=data_id)
    sol = out.solution
    m0 = float(sol.ephem["M0"])
    # the fitted M0 may have moved by whole cycles only if the start was far off
    E = int(round((m0 - t0_mjd) / period))
    return (
        out,
        E,
        float(mjd_to_jd(m0)),
        float(sol.errors["M0"]),
        m0 - (t0_mjd + E * period),
    )


def _chunk_index(t, chunk_days, gap_days, min_points):
    """Index arrays of pieces of ``chunk_days``, also split at gaps longer than ``gap_days``."""
    piece = np.floor((t - t[0]) / chunk_days).astype(int)
    if gap_days is not None:
        piece = piece * 100000 + np.cumsum(np.r_[0, np.diff(t) > gap_days])
    out = []
    for k in np.unique(piece):
        idx = np.flatnonzero(piece == k)
        if len(idx) >= min_points:
            out.append(idx)
    return out


def shift_per_interval(
    t_mjd,
    mag,
    sig,
    reference: ModelSolution,
    data: DataSetup,
    intervals=None,
    plan: ParameterPlan | None = None,
    *,
    chunk_days: float | None = 1.0,
    min_chunk_points: int = 30,
) -> list[IntervalShift]:
    """One time of minimum per interval: one shift of the whole borrowed template.

    For each interval the reference template is fitted with ``fit_borrowed`` (default
    plan: amplitudes and M0; ``zero_phase`` must be in the plan). M0 starts at the
    primary nearest to the middle of the interval, so the fitted M0 is the primary
    time of that cycle. The period is the input period of the reference
    (``provenance["period_input_days"]``, the numbering ephemeris), not the period
    fitted to the reference light curve, and Pdot is 0; the period is fitted only if
    the plan frees it. This is Mikulasek (2015) Eq. 9 with one interval per sector. The status of each
    interval fit is judged as for any borrowed fit (``frozen_shape`` when the shape is
    not in the plan).

    The empirical error cuts the interval into pieces of ``chunk_days`` (split also at
    gaps longer than ``data.gap_split_days``) and fits each with the same plan. The
    standard deviation of the ``ok`` chunk times divided by the square root of their
    number is ``sigma_emp_days``; compare it with the formal error: much larger means
    correlated noise or a varying shape within the interval.

    Args:
        t_mjd (ndarray): Times (MJD), strictly increasing.
        mag (ndarray): Magnitudes.
        sig (ndarray): Magnitude errors.
        reference (ModelSolution): Template (status ``ok``) and T0/P numbering.
        data (DataSetup): Baseline, gaps and exposure of this light curve.
        intervals (dict | None): ``{label: (start_mjd, end_mjd)}``; None makes one
            interval of all points, labelled ``"all"``.
        plan (ParameterPlan | None): Groups to fit; default amplitudes and zero phase.
        chunk_days (float | None): Chunk length for the empirical error; None skips it.
        min_chunk_points (int): Fewest points in a chunk.

    Returns:
        list[IntervalShift]: One entry per interval with points, in the order given.

    Raises:
        ConfigError: If the plan does not free ``zero_phase``, or the reference is not ok.
        InvalidLightCurve: If an interval holds too few points for the plan.
    """
    plan = (plan or ParameterPlan()).validate()
    if "zero_phase" not in plan.free:
        raise ConfigError("shift_per_interval needs 'zero_phase' in the plan.")
    if reference.stats.get("status") != "ok":
        raise ConfigError(
            f"The reference status is {reference.stats.get('status')!r}; it must be 'ok'."
        )
    t, y, s = (np.asarray(a, dtype=float) for a in (t_mjd, mag, sig))
    if intervals is None:
        intervals = {"all": (float(t[0]), float(t[-1]))}
    out = []
    for label, (lo, hi) in intervals.items():
        sel = (t >= lo) & (t <= hi)
        if not sel.any():
            logger.warning("interval %s has no points", label)
            continue
        ti, yi, si = t[sel], y[sel], s[sel]
        fit, E, T_jd, sigma, oc = _interval_fit(ti, yi, si, reference, data, plan, str(label))
        sol = fit.solution
        chunks = []
        if chunk_days is not None:
            for idx in _chunk_index(ti, chunk_days, data.gap_split_days, min_chunk_points):
                try:
                    cf, _, _, cs, coc = _interval_fit(
                        ti[idx], yi[idx], si[idx], reference, data, plan, f"{label} chunk"
                    )
                except (InvalidLightCurve, ConfigError) as exc:
                    logger.info("interval %s chunk skipped: %s", label, exc)
                    continue
                chunks.append(
                    dict(
                        t_mid_mjd=float(ti[idx].mean()),
                        oc_days=coc,
                        sigma_days=cs,
                        n=int(len(idx)),
                        status=cf.solution.stats["status"],
                    )
                )
        good = np.array([c["oc_days"] for c in chunks if c["status"] == "ok"])
        emp = float(np.std(good, ddof=1) / np.sqrt(len(good))) if len(good) >= 3 else np.nan
        out.append(
            IntervalShift(
                label=str(label),
                E=E,
                T_jd=T_jd,
                sigma_days=sigma,
                oc_days=oc,
                status=sol.stats["status"],
                status_reasons=list(sol.stats.get("status_reasons") or []),
                status_warnings=list(sol.stats.get("status_warnings") or []),
                rms_mag=float(sol.stats["rms_mag"]),
                n_points=int(sol.stats["n_points"]),
                sigma_emp_days=emp,
                n_chunks=int(len(good)),
                chunks=chunks,
                solution=sol,
            )
        )
        logger.info(
            "interval %s: E=%d O-C=%+.1f s sigma=%.1f s emp=%.1f s (%d chunks) status %s",
            label, E, oc * 86400, sigma * 86400, emp * 86400, len(good), sol.stats["status"],
        )
    return out
