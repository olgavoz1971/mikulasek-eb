"""The exposure average is used whenever the exposure time is known."""

import logging

import numpy as np
import pytest

import mikulasek_eb as eb
import mikulasek_eb_tess as tess
from mikulasek_eb.config import Config, DataSetup, ModelSpec
from mikulasek_eb.model import EBModel, phase
from mikulasek_eb.selection import extract_features, propose_candidates

P, M0, EXPOSURE = 2.5, 59000.3, 480.0 / 86400.0
TRUE = dict(A1=0.6, A2=0.5, D1=0.02, G1=0.9, C1=0.0, H2=0.01)


def _curve(cadence_s=600.0, exposure=EXPOSURE, days=20.0):
    """A detached star with narrow eclipses: times, magnitudes, errors."""
    t = 59000.0 + np.arange(0.0, days, cadence_s / 86400.0)
    model = EBModel(1, (2,), exposure_days=exposure, period_days=P)
    noise = np.random.default_rng(4).normal(0.0, 0.001, len(t))
    return t, model(phase(t, M0, P), TRUE) + noise, np.full(len(t), 0.001)


def test_average_is_on_also_when_the_exposure_is_short():
    """An exposure far below 0.1 of the eclipse width is still used."""
    f = tess.extract_features(*_curve(), P, M0 + 2400000.5)
    assert f.geometry["exposure_over_fwhm"] < 0.1
    for c in tess.propose_candidates(f):
        assert c.config.data.exposure_days == pytest.approx(EXPOSURE, rel=1e-3)
        assert any("averaged over the exposure of 480 s" in r for r in c.reasons)


def test_unknown_exposure_is_reported(caplog):
    """Without an exposure time the model is not averaged; reasons and log say so."""
    f = extract_features(*_curve(), P, M0 + 2400000.5, tess.FEATURES)
    with caplog.at_level(logging.WARNING):
        cands = propose_candidates(f, tess.RULES)
    for c in cands:
        assert c.config.data.exposure_days is None
        assert any("exposure time unknown" in r for r in c.reasons)
    assert "exposure time unknown" in caplog.text


def _fit(exposure, curve):
    """Fit with a configuration of the user."""
    cfg = Config(ModelSpec(1, (2,), ocon=False), DataSetup(0, None, exposure_days=exposure))
    return eb.fit(*curve, P, M0 + 2400000.5, cfg).solution


def test_the_user_can_switch_the_average_off():
    """``exposure_days=None`` in a given configuration is respected."""
    assert _fit(None, _curve()).exposure is None


def test_borrowed_fit_uses_the_exposure_of_the_timed_data():
    """A template from 600 s data, fitted to 1800 s data, is averaged over 1440 s."""
    reference = _fit(EXPOSURE, _curve())
    slow = _curve(1800.0, 3 * EXPOSURE)
    out = eb.fit_borrowed(*slow, reference, DataSetup(0, None, exposure_days=3 * EXPOSURE))
    assert reference.exposure["days"] == pytest.approx(EXPOSURE)
    assert out.solution.exposure["days"] == pytest.approx(3 * EXPOSURE)
    assert out.solution.stats["rchi2"] < 1.2
