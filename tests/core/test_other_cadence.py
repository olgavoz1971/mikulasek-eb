"""Warning when a template is used for data with another cadence."""

import logging
from dataclasses import replace

import numpy as np
import pytest

import mikulasek_eb as eb
from mikulasek_eb.config import Config, DataSetup, ModelSpec
from mikulasek_eb.model import EBModel, phase

P, M0 = 1.7, 59000.3
TRUE = dict(A1=0.6, A2=0.5, D1=0.03, G1=0.9, C1=0.0, H2=0.01)
WARNING = "its exposure average does not fit"


def _curve(cadence_s):
    """A detached star observed with an exposure of 0.8 of the cadence."""
    t = 59000.0 + np.arange(0.0, 12.0, cadence_s / 86400.0)
    model = EBModel(1, (2,), exposure_days=0.8 * cadence_s / 86400, period_days=P)
    noise = np.random.default_rng(4).normal(0.0, 0.001, len(t))
    return t, model(phase(t, M0, P), TRUE) + noise, np.full(len(t), 0.001)


def _setup(cadence_s):
    """Data layer with the exposure of ``_curve``."""
    return DataSetup(0, None, exposure_days=0.8 * cadence_s / 86400)


@pytest.fixture(scope="module")
def template():
    """Solution from 600 s data."""
    cfg = Config(ModelSpec(1, (2,), ocon=False), _setup(600.0))
    return eb.fit(*_curve(600.0), P, M0 + 2400000.5, cfg).solution


def _old(solution):
    """The same solution as stored before the cadence was recorded."""
    prov = {k: v for k, v in solution.provenance.items() if k != "cadence_days"}
    return replace(solution, provenance=prov)


@pytest.mark.parametrize("make", [lambda s: s, _old])
@pytest.mark.parametrize("cadence_s, warns", [(600.0, False), (1800.0, True), (120.0, True)])
def test_warning_only_for_another_cadence(template, caplog, make, cadence_s, warns):
    """Both timing functions warn for other data and stay silent for the own data."""
    for timing in (eb.time, eb.time_cycles):
        caplog.clear()
        with caplog.at_level(logging.WARNING):
            timing(*_curve(cadence_s), make(template))
        assert (WARNING in caplog.text) is warns


def test_borrowed_fit_removes_the_warning(template, caplog):
    """After ``fit_borrowed`` the template belongs to the timed data."""
    out = eb.fit_borrowed(*_curve(1800.0), template, _setup(1800.0))
    assert out.solution.provenance["cadence_days"] == pytest.approx(1800.0 / 86400)
    with caplog.at_level(logging.WARNING):
        eb.time(out.t_mjd, out.mag, out.sig, out.solution)
    assert WARNING not in caplog.text


def test_warning_does_not_change_the_times(template):
    """The stored cadence is information only."""
    a, b = (eb.time(*_curve(1800.0), s).timings["primary"] for s in (template, _old(template)))
    assert np.array_equal(a["T"], b["T"])


def test_irregular_data_are_timed_without_a_cadence_warning(template, caplog):
    """If the cadence of the timed data is unknown nothing is claimed."""
    t, m, s = _curve(600.0)
    keep = np.random.default_rng(1).random(len(t)) < 0.4
    with caplog.at_level(logging.WARNING):
        eb.time(t[keep], m[keep], s[keep], template)
    assert WARNING not in caplog.text
