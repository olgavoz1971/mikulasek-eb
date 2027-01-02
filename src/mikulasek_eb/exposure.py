"""Exposure time helpers: estimate it from the cadence and choose the phase grid.

The exposure integration itself is done by ``EBModel(exposure_days=..., period_days=...)``:
the flux of the model is averaged over the exposure, which is what an integrating detector
records (a boxcar in time). The paper does not include it.

The exposure of a given mission or survey (for example the TESS duty cycle) is a rule of
that survey. It lives in the survey adapter, not here. The core takes the exposure as a
number of days.
"""

from __future__ import annotations

import logging

import numpy as np

logger = logging.getLogger(__name__)

# Fraction of consecutive time steps that must agree with the median cadence.
MIN_REGULAR_FRACTION = 0.5

# Relative tolerance for "agrees with the median cadence".
CADENCE_RELATIVE_TOL = 0.1

# Cadences that differ by more than this fraction belong to different exposures.
OTHER_CADENCE_TOL = 0.2

# Solutions without a stored cadence: an exposure below this fraction of the cadence is suspicious.
MIN_DUTY_CYCLE = 0.5

# Phase grid of the average in flux: fewest steps per cycle, fewest steps in one exposure and
# in one FWHM, and the most steps. The error is below about 0.02 mmag for normal eclipses.
MIN_GRID = 8000
STEPS_PER_EXPOSURE = 10
STEPS_PER_FWHM = 50
MAX_GRID = 200000


def estimate_cadence_days(t: np.ndarray) -> float:
    """Median time step of a light curve.

    Args:
        t (ndarray): Observation times (days).

    Returns:
        float: Cadence (days).

    Raises:
        ValueError: If there are fewer than 3 points, or fewer than half of the steps
            agree with the median (a mixed or irregular cadence: give the exposure
            explicitly instead).
    """
    t = np.sort(np.asarray(t, dtype=float))
    if len(t) < 3:
        raise ValueError("Need at least 3 points to estimate the cadence.")
    steps = np.diff(t)
    cadence = float(np.median(steps))
    if not cadence > 0:
        raise ValueError("Median time step is not positive (duplicate times?).")
    regular = np.mean(np.abs(steps - cadence) < CADENCE_RELATIVE_TOL * cadence)
    if regular < MIN_REGULAR_FRACTION:
        raise ValueError(
            f"Only {regular:.0%} of the time steps agree with the median cadence "
            f"{cadence * 86400:.1f} s: irregular or mixed cadence; set the exposure explicitly."
        )
    return cadence


def cadence_or_none(t: np.ndarray) -> float | None:
    """Cadence of a light curve, or None if it is irregular.

    Args:
        t (ndarray): Observation times (days).

    Returns:
        float | None: Cadence (days).
    """
    try:
        return estimate_cadence_days(t)
    except ValueError:
        return None


def warn_if_other_cadence(t: np.ndarray, solution) -> bool:
    """Warn if the timed data have another cadence than the data of the template.

    The template is averaged over the exposure of its own data. With another exposure its
    minimum has the wrong shape and the times can be wrong by many seconds. The cadence of
    the template's data is stored since version 0.4.1. For an older solution the cadence of
    the timed data is compared with the stored exposure: the exposure cannot be longer than
    the cadence, and is rarely shorter than half of it.

    Args:
        t (ndarray): Times of the timed data (days).
        solution (ModelSolution): Template.

    Returns:
        bool: True if a warning was given. False also if a cadence is unknown.
    """
    cadence = cadence_or_none(t)
    if cadence is None:
        return False
    own = solution.provenance.get("cadence_days")
    exposure = None if solution.exposure is None else solution.exposure["days"]
    if own is not None:
        differs = abs(cadence / own - 1.0) > OTHER_CADENCE_TOL
        source = f"the template comes from data with a cadence of {own * 86400:.0f} s"
    elif exposure is not None:
        ratio = exposure / cadence
        differs = ratio > 1.0 + CADENCE_RELATIVE_TOL or ratio < MIN_DUTY_CYCLE
        source = f"the template is averaged over {exposure * 86400:.0f} s"
    else:
        return False
    if differs:
        logger.warning(
            "the timed data have a cadence of %.0f s, but %s: its exposure average does not fit "
            "and the times can be wrong; use fit_borrowed with the exposure of the timed data",
            cadence * 86400.0,
            source,
        )
    return bool(differs)


def estimate_exposure_days(t: np.ndarray, duty_cycle: float = 1.0) -> float:
    """Estimate the exposure time as ``duty_cycle`` times the cadence.

    ``duty_cycle = 1`` is the upper limit (no dead time). Real detectors often integrate
    for less than the cadence (readout, onboard cosmic-ray mitigation; see the mission
    handbook), so pass the mission's value when it is known.

    Args:
        t (ndarray): Observation times (days).
        duty_cycle (float): Exposure divided by cadence, in (0, 1].

    Returns:
        float: Exposure time (days).

    Raises:
        ValueError: If ``duty_cycle`` is outside (0, 1] or the cadence is irregular.
    """
    if not 0.0 < duty_cycle <= 1.0:
        raise ValueError(f"duty_cycle must be in (0, 1], got {duty_cycle!r}.")
    exposure = duty_cycle * estimate_cadence_days(t)
    logger.info(
        "estimated exposure %.1f s (duty cycle %.2f of the cadence)",
        exposure * 86400.0,
        duty_cycle,
    )
    return exposure


def suggest_grid(exposure_cycles: float, fwhm_cycles: float | None = None) -> int:
    """Steps per cycle of the phase grid on which the flux of the model is integrated.

    Args:
        exposure_cycles (float): Exposure time divided by the period.
        fwhm_cycles (float | None): Width of the narrowest eclipse at half depth (cycles).

    Returns:
        int: Even number between ``MIN_GRID`` and ``MAX_GRID``; even, so that both eclipse
        centres are grid points.

    Raises:
        ValueError: If an argument is not positive.
    """
    if not exposure_cycles > 0 or (fwhm_cycles is not None and not fwhm_cycles > 0):
        raise ValueError("The exposure and the FWHM must be positive.")
    steps = STEPS_PER_EXPOSURE / exposure_cycles
    if fwhm_cycles is not None:
        steps = max(steps, STEPS_PER_FWHM / fwhm_cycles)
    return 2 * int(np.ceil(np.clip(steps, MIN_GRID, MAX_GRID) / 2))
