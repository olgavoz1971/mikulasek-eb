"""Light-curve input: TESS VOTable through volightcurve, returned as plain arrays and metadata."""

from __future__ import annotations

import logging

import numpy as np

from pathlib import Path
from volightcurve import PhotCalError, read_lightcurve
from volightcurve.time_reference import (
    normalise_table_epoch_to_absolute_jd,
    resolve_observation_timesys,
    time_offset_to_absolute_jd,
)
import astropy.units as u

logger = logging.getLogger(__name__)


def _column_as_mag(quantity) -> np.ndarray:
    """Return a magnitude column as a float array in mag.

    Args:
        quantity: Astropy column or Quantity from PhotCal.

    Returns:
        ndarray: Magnitudes (mag).
    """
    unit = getattr(quantity, "unit", None)
    if unit is not None:
        converted = quantity.to(u.mag)
        return np.asarray(getattr(converted, "value", converted), dtype=float)
    return np.asarray(quantity, dtype=float)


def _magnitudes(volc, flux: str | None, flux_err: str | None):
    """Magnitude and magnitude-error columns, through volightcurve.

    Args:
        volc: A ``VOLightCurve``.
        flux (str | None): Flux column to convert. None uses column discovery,
            which requires exactly one magnitude column or exactly one flux column.
        flux_err (str | None): Error column of ``flux``. Required when ``flux`` is set.

    Returns:
        tuple: Magnitude quantity and magnitude-error quantity.

    Raises:
        PhotCalError: If PhotCal cannot convert the flux, or the flux column has no
            calibration.
        ValueError: If the columns are missing or ambiguous, if only one of
            ``flux`` and ``flux_err`` was given, or if the flux column has several
            calibrations (nothing is chosen between them).
    """
    if (flux is None) != (flux_err is None):
        raise ValueError("Pass flux and flux_err together, or neither.")
    if flux is not None:
        flux_cols = volc.get_flux_colnames()
        err_cols = volc.get_flux_error_colnames()
        if flux not in flux_cols:
            raise ValueError(f"{flux!r} is not a flux column. Found {flux_cols!r}.")
        if flux_err not in err_cols:
            raise ValueError(
                f"{flux_err!r} is not a flux-error column. Found {err_cols!r}."
            )
        problems = volc.conversion_problems(flux)
        if problems:
            raise PhotCalError(problems)
        photdm = volc.calibration_of(flux)
        if photdm is None or photdm.photcal is None:
            raise PhotCalError([f"Column {flux!r} has no PhotCal calibration."])
        photcal = photdm.photcal
        mag_col = volc.add_mag_column_from_flux(flux)
        return volc.table[mag_col], photcal.flux_err_to_mag_err(
            volc.table[flux], volc.table[flux_err]
        )

    mag_cols = volc.get_mag_colnames()
    flux_cols = volc.get_flux_colnames()
    if mag_cols:
        if len(mag_cols) != 1:
            raise ValueError(f"Need exactly one magnitude column, found {mag_cols!r}.")
        mag_err_cols = volc.get_mag_error_colnames()
        if len(mag_err_cols) != 1:
            raise ValueError(
                f"Need exactly one magnitude-error column, found {mag_err_cols!r}."
            )
        return volc.table[mag_cols[0]], volc.table[mag_err_cols[0]]
    if flux_cols:
        if len(flux_cols) != 1:
            raise ValueError(
                f"Need exactly one flux column, found {flux_cols!r}. "
                "Name the one to use, for example flux='sap_flux' and its error."
            )
        flux_err_cols = volc.get_flux_error_colnames()
        if len(flux_err_cols) != 1:
            raise ValueError(
                f"Need exactly one flux-error column, found {flux_err_cols!r}."
            )
        return _magnitudes(volc, flux_cols[0], flux_err_cols[0])
    raise ValueError("No magnitude or flux column via UCD discovery.")


def load_tess_votable(
    path: str | Path,
    *,
    flux: str | None = None,
    flux_err: str | None = None,
    period: float | None = None,
    epoch_jd: float | None = None,
) -> dict:
    """Load time, magnitude, period and folding epoch from a VOTable.

    Ingest is ``read_lightcurve``. Magnitudes come from a declared mag column
    or from ``add_mag_column_from_flux`` / PhotCal. Times and the ``epoch``
    PARAM are converted to absolute Julian Date with TIMESYS. Period is the
    TABLE PARAM ``period``.

    A SPOC file usually has both ``sap_flux`` and ``pdcsap_flux``. With no
    ``flux`` argument that file is refused, because the choice is not obvious.
    Pass ``flux="sap_flux"`` and ``flux_err="sap_flux_err"``. SAP is the flux
    to fit: PDCSAP is the mission's own detrended product and can change the
    eclipse shape.

    The VOTable standard does not require a ``period`` or ``epoch`` TABLE
    PARAM; a file fetched straight from an archive can easily have neither,
    unlike the test files shipped under ``data/``. Pass ``period`` and
    ``epoch_jd`` explicitly when the researcher already has an ephemeris (their
    own, or looked up, for example at AAVSO VSX) and the file does not need to
    supply one. A value passed this way always wins over the file's own PARAM,
    and no VOTable TABLE PARAM is read for that quantity.

    Args:
        path (str | Path): Path to a VOTable.
        flux (str | None): Flux column, one of ``get_flux_colnames``. None uses
            discovery and requires a single flux or magnitude column.
        flux_err (str | None): Error column of ``flux``.
        period (float | None): Period (days) to use instead of the VOTable's
            TABLE PARAM ``period``. None requires the file to carry one.
        epoch_jd (float | None): Folding epoch to use instead of the VOTable's
            TABLE PARAM ``epoch``, as an absolute JD already in the light
            curve's own time system (no TIMESYS conversion is applied to this
            value, unlike the file's own PARAM). None requires the file to
            carry one. Convert an epoch from another source (for example AAVSO
            VSX, which documents its epoch as HJD) to the light curve's time
            system yourself before passing it, and say that you did.

    Returns:
        dict: ``t`` (absolute JD, d), ``mag``, ``sig``, ``title``, ``period``,
        ``epoch_jd`` (absolute JD, T0 for eclipse numbering), ``timescale``,
        ``timeorigin``.

    Raises:
        FileNotFoundError: If ``path`` does not exist.
        PhotCalError: If PhotCal cannot convert flux to magnitude.
        ValueError: If columns, TIMESYS, period or epoch are missing or
            ambiguous, or if no finite rows remain.
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"VOTable not found: {path}")

    volc = read_lightcurve(path, filename=path.name, strict=True)
    convert_blockers = [
        p
        for p in volc.time_problems()
        if "time origin" in p or "No observation time column" in p
    ]
    if convert_blockers:
        raise ValueError(
            "TIMESYS cannot convert times to Julian Date:\n"
            + "\n".join(convert_blockers)
        )

    time_cols = volc.get_time_colnames()
    if len(time_cols) != 1:
        raise ValueError(f"Need exactly one time column, found {time_cols!r}.")
    tcol = time_cols[0]
    ts = resolve_observation_timesys(volc)

    mag_q, sig_q = _magnitudes(volc, flux, flux_err)

    mag = _column_as_mag(mag_q)
    sig = _column_as_mag(sig_q)
    raw_t = np.asarray(volc.table[tcol], dtype=float)
    t_jd = np.full(raw_t.shape, np.nan, dtype=float)
    finite_t = np.isfinite(raw_t)
    t_jd[finite_t] = [
        time_offset_to_absolute_jd(float(v), ts.timeorigin) for v in raw_t[finite_t]
    ]
    ok = np.isfinite(mag) & np.isfinite(sig) & np.isfinite(t_jd)
    n_drop = int((~ok).sum())
    if n_drop:
        logger.info("dropped %s non-finite rows", n_drop)
    if not np.any(ok):
        raise ValueError("No finite magnitude and time rows in the VOTable.")
    mag, sig, t_jd = mag[ok], sig[ok], t_jd[ok]

    if period is not None:
        period = float(period)
        if not np.isfinite(period) or period <= 0:
            raise ValueError(f"period={period!r} is not a positive finite period.")
    else:
        period_meta = volc.table.meta.get("period")
        if period_meta is None:
            raise ValueError(
                "VOTable has no TABLE PARAM period, and no period= was given. "
                "A VOTable is not required to carry one: pass period= explicitly "
                "when the researcher has an ephemeris (their own, or looked up, "
                "for example at AAVSO VSX)."
            )
        period = float(period_meta)
        if not np.isfinite(period) or period <= 0:
            raise ValueError(
                f"VOTable period={period!r} is not a positive finite period."
            )

    if epoch_jd is not None:
        epoch_jd = float(epoch_jd)
        if not np.isfinite(epoch_jd):
            raise ValueError(f"epoch_jd={epoch_jd!r} is not finite.")
    else:
        raw_epoch = volc.table.meta.get("epoch")
        if raw_epoch is None:
            raise ValueError(
                "VOTable has no TABLE PARAM epoch (folding T0), and no epoch_jd= "
                "was given. Pass epoch_jd= explicitly (absolute JD, already in "
                "this light curve's own time system) when the researcher has an "
                "epoch (their own, or looked up, for example at AAVSO VSX)."
            )
        epoch_jd = normalise_table_epoch_to_absolute_jd(volc, raw_epoch)
        if epoch_jd is None or not np.isfinite(epoch_jd):
            raise ValueError(
                "Could not convert TABLE PARAM epoch to absolute JD via TIMESYS."
            )

    title = volc.table.meta.get("title") or volc.table.meta.get("name") or path.name
    logger.info(
        "loaded %s points from %s  title=%s  period=%s d  T0=%.10f JD",
        len(t_jd),
        path.name,
        title,
        period,
        epoch_jd,
    )
    return {
        "t": t_jd,
        "mag": mag,
        "sig": sig,
        "title": str(title),
        "period": period,
        "epoch_jd": float(epoch_jd),
        "timescale": ts.timescale,
        "timeorigin": ts.timeorigin,
    }
