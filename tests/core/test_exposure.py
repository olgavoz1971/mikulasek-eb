"""Exposure-time integration of the model and the cadence helpers."""

from __future__ import annotations

import numpy as np
import pytest

from mikulasek_eb import EBModel, phase
from mikulasek_eb.exposure import (
    estimate_cadence_days,
    estimate_exposure_days,
    suggest_grid,
)
from mikulasek_eb.fitting import fit_global

PERIOD_D = 0.5
M0_D = 0.1
CADENCE_D = 10.0 / 1440.0
TRUE_PARAMS = dict(A1=0.40, A2=0.25, D1=0.012, G1=1.3, C1=0.0)
TRUTH_NSUB = 61
FIT_NSUB = 7
NOISE_MAG = 0.001


def test_model_integrates_a_boxcar_in_time():
    """The exposure model equals a fine numerical average over the exposure window."""
    exposure = CADENCE_D
    model = EBModel(
        profile=1, harmonics=(), exposure_days=exposure, nsub=201, period_days=PERIOD_D
    )
    plain = EBModel(profile=1, harmonics=())
    theta = np.linspace(-0.05, 0.05, 41)
    offsets = np.linspace(-0.5, 0.5, 4001) * exposure / PERIOD_D
    expected = np.array([plain(th + offsets, TRUE_PARAMS).mean() for th in theta])
    assert np.allclose(model(theta, TRUE_PARAMS), expected, atol=2e-5)
    # The eclipse is shallower and the area is conserved (smearing, not shifting).
    assert (
        model(np.array([0.0]), TRUE_PARAMS)[0] < plain(np.array([0.0]), TRUE_PARAMS)[0]
    )


def test_single_sample_and_no_exposure_are_instantaneous():
    """nsub=1 and exposure_days=None both give the instantaneous model."""
    theta = np.linspace(-0.05, 0.05, 11)
    plain = EBModel(profile=1, harmonics=())(theta, TRUE_PARAMS)
    one = EBModel(
        profile=1, harmonics=(), exposure_days=CADENCE_D, nsub=1, period_days=PERIOD_D
    )
    assert np.allclose(one(theta, TRUE_PARAMS), plain)


def test_exposure_settings_are_validated():
    """Inconsistent exposure arguments raise."""
    with pytest.raises(ValueError):
        EBModel(profile=1, exposure_days=CADENCE_D)
    with pytest.raises(ValueError):
        EBModel(profile=1, period_days=PERIOD_D)
    with pytest.raises(ValueError):
        EBModel(profile=1, exposure_days=-1.0, period_days=PERIOD_D)
    with pytest.raises(ValueError):
        EBModel(profile=1, exposure_days=CADENCE_D, nsub=0, period_days=PERIOD_D)


def test_integration_removes_the_width_bias_of_long_cadence():
    """Long-cadence data of a narrow eclipse: only the integrating fit recovers D."""
    rng = np.random.default_rng(3)
    t = np.arange(0.0, 40.0, CADENCE_D)
    truth_model = EBModel(
        profile=1,
        harmonics=(),
        exposure_days=CADENCE_D,
        nsub=TRUTH_NSUB,
        period_days=PERIOD_D,
    )
    mag = truth_model(phase(t, M0_D, PERIOD_D), TRUE_PARAMS) + rng.normal(
        0, NOISE_MAG, len(t)
    )
    sig = np.full(len(t), NOISE_MAG)
    free = ["A1", "A2", "D1", "G1"]
    start = dict(TRUE_PARAMS, A1=0.3, A2=0.2, D1=0.015, G1=1.0)
    ephem = dict(M0=M0_D, P0=PERIOD_D)
    plain = fit_global(
        t, mag, sig, EBModel(profile=1, harmonics=()), start, free, ephem
    )
    integrating = fit_global(
        t,
        mag,
        sig,
        EBModel(
            profile=1,
            harmonics=(),
            exposure_days=CADENCE_D,
            nsub=FIT_NSUB,
            period_days=PERIOD_D,
        ),
        start,
        free,
        ephem,
    )
    assert integrating.rms < plain.rms
    assert abs(integrating.p["D1"] - TRUE_PARAMS["D1"]) < 5 * integrating.err["D1"]
    assert plain.p["D1"] - TRUE_PARAMS["D1"] > 5 * plain.err["D1"]  # biased wide


def test_cadence_and_exposure_estimates():
    """The helpers return the median step and refuse irregular sampling."""
    t = np.arange(0.0, 1.0, 120.0 / 86400.0)
    t = np.delete(t, slice(200, 260))  # a gap does not change the median step
    assert estimate_cadence_days(t) == pytest.approx(120.0 / 86400.0)
    assert estimate_exposure_days(t, duty_cycle=0.8) == pytest.approx(96.0 / 86400.0)
    with pytest.raises(ValueError):
        estimate_exposure_days(t, duty_cycle=1.5)
    rng = np.random.default_rng(1)
    with pytest.raises(ValueError, match="irregular"):
        estimate_cadence_days(np.cumsum(rng.uniform(0.001, 0.05, 500)))
    with pytest.raises(ValueError):
        estimate_cadence_days(np.array([0.0, 1.0]))


def test_suggest_grid():
    """At least 8000 steps, 10 per exposure and 50 per FWHM, even, with an upper limit."""
    assert suggest_grid(0.05) == 8000
    assert suggest_grid(0.0005) == 20000
    assert suggest_grid(0.05, 0.003) == 16668
    assert suggest_grid(1e-9) == 200000
    with pytest.raises(ValueError):
        suggest_grid(0.0)
    with pytest.raises(ValueError):
        suggest_grid(0.05, 0.0)


SECOND = dict(A1b=0.2, D1b=0.004, G1b=3.0)


@pytest.mark.parametrize(
    "profile, exposure, period, change",
    [
        (3, 480.0, 0.34, dict(D1=0.09, G1=1.0)),  # contact
        (1, 96.0, 2.8, dict(D1=0.012, G1=0.6)),  # detached, short exposure
        (1, 1440.0, 0.5, dict(D1=0.012, G1=0.6)),  # exposure longer than the eclipse
        (1, 1440.0, 1.5, dict(D1=0.012, G1=6.0)),  # flat bottom
        (1, 480.0, 1.3, dict(D1=0.02, G1=2.0, **SECOND)),  # second component
    ],
)
def test_average_is_the_mean_flux(profile, exposure, period, change):
    """The model agrees with a dense average of the flux over every exposure."""
    p = {**TRUE_PARAMS, "H2": 0.05, "S1": 0.01, **change}
    plain = EBModel(profile, (2,), True)
    model = EBModel(profile, (2,), True, exposure_days=exposure / 86400, period_days=period)
    theta = np.concatenate((np.linspace(-0.06, 0.06, 61), np.linspace(0.4, 0.6, 21)))
    window = ((np.arange(20001) + 0.5) / 20001 - 0.5) * exposure / 86400 / period
    flux = np.array([np.mean(10 ** (-0.4 * plain(x + window, p))) for x in theta])
    assert np.allclose(model(theta, p), -2.5 * np.log10(flux), rtol=0, atol=5e-5)
    # The same in any cycle, and after a call with other parameters.
    model(theta, dict(p, A1=0.1))
    assert np.allclose(model(theta + 40.0, p), model(theta, p), rtol=0, atol=1e-9)


def test_stored_settings_give_the_same_model():
    """A solution keeps the way of averaging: flux now, magnitudes for older ones."""
    base = dict(exposure_days=0.02, period_days=0.5)
    assert EBModel(**base).exposure_settings() == dict(days=0.02, average="flux", grid=8000)
    assert EBModel(**base, nsub=21).exposure_settings() == dict(days=0.02, nsub=21)
    assert EBModel().exposure_settings() is None
    with pytest.raises(ValueError):
        EBModel(**base, nsub=21, exposure_grid=8000)
    with pytest.raises(ValueError):
        EBModel(**base, exposure_grid=8001)


def test_runaway_parameters_stay_finite():
    """Depths of thousands of magnitudes, of either sign, do not overflow."""
    model = EBModel(1, (), exposure_days=0.0167, period_days=0.34)
    theta = np.linspace(-0.5, 0.5, 501)
    for depth in (5000.0, -5000.0):
        assert np.all(np.isfinite(model(theta, dict(TRUE_PARAMS, A1=depth))))
