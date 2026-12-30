"""Acceptance of the second profile component (extension)."""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from mikulasek_eb import pipeline
from mikulasek_eb.config import Config, DataSetup, FitPolicy, ModelSpec
from mikulasek_eb.errors import ConfigError
from mikulasek_eb.extensions import confirm_two_component, refine_two_component
from mikulasek_eb.fitting import fit_global
from mikulasek_eb.model import EBModel, phase
from mikulasek_eb.pipeline import run_staged_fit

P, M0 = 1.3, 58000.4
TWO = dict(
    A1=0.25, D1=0.045, G1=2.0, C1=0.0, A1b=0.20, D1b=0.015, G1b=3.0,
    A2=0.15, D2=0.045, G2=2.0, C2=0.0,
)


@pytest.fixture(scope="module")
def data():
    """Two components in the primary, 1 mmag noise."""
    t = 58000.0 + np.arange(0.0, 13.0, 0.004)
    y = EBModel(1, ())(phase(t, M0, P), TWO) + np.random.default_rng(3).normal(0, 0.001, len(t))
    return t, y, np.full(len(t), 0.001)


def _run(data, **policy):
    """Staged fit with a second component allowed."""
    cfg = Config(ModelSpec(1, (), False), DataSetup(1, None), FitPolicy(**policy))
    return run_staged_fit(*data, P, M0 + 2400000.5, cfg.to_fit_config())


def test_a_real_second_component_is_accepted(data):
    """The true shape is found, and the record says how many restarts returned."""
    r = _run(data)
    trial = r.two_component_trial
    assert trial["adopted"] and trial["restarts_returned"] >= 3
    assert r.verdict.ok
    assert r.adopted.rms == pytest.approx(0.001, rel=0.05)
    assert r.adopted.p["A1"] + r.adopted.p["A1b"] == pytest.approx(0.45, abs=0.003)


def test_too_few_returning_restarts_refuse_it(data, monkeypatch):
    """The number of returning restarts decides; the older rule does not use it."""
    monkeypatch.setattr(pipeline, "confirm_two_component", lambda *a, **k: (a[4], 2))
    refused = _run(data)
    assert "A1b" not in refused.adopted.p
    assert refused.two_component_trial["failed_gates"] == ["restarts that return 2 below 3"]
    older = _run(data, two_comp_min_returning_restarts=None)
    assert older.two_component_trial["restarts_returned"] is None


def test_a_component_outside_the_limits_is_refused(data, monkeypatch):
    """The single profile is kept instead of a bound-active fit, without any restart."""
    original = pipeline.refine_two_component

    def beyond(*args, **kwargs):
        """The best solution with Gamma of the second component above its limit."""
        best, rows = original(*args, **kwargs)
        return dataclasses.replace(best, p=dict(best.p, G1b=40.0)), rows

    monkeypatch.setattr(pipeline, "refine_two_component", beyond)
    r = _run(data)
    assert "A1b" not in r.adopted.p
    assert any("G1b=40" in x for x in r.two_component_trial["failed_gates"])
    assert r.two_component_trial["restarts_returned"] is None


def test_restarts_move_to_a_better_solution(data):
    """From a point that is not the minimum the restarts find it and then return to it."""
    model = EBModel(1, ())
    free = ["A1", "A2", "D1", "G1", "D2", "G2"]
    single = fit_global(*data, model, TWO | dict(A1=0.45, A1b=0.0), free, dict(M0=M0, P0=P))
    best, _ = refine_two_component(*data, model, single)
    worse = dataclasses.replace(best, chi2=best.chi2 * 1.5)
    found, returned = confirm_two_component(*data, model, worse)
    assert found.chi2 == pytest.approx(best.chi2, rel=0.001)
    assert returned >= 3


def test_stored_configuration_keeps_the_older_rule_and_its_hash():
    """Without the key: None, not written, same hash. A wrong number is an error."""
    cfg = Config(ModelSpec(1, (), False), DataSetup(1, None), FitPolicy())
    stored = cfg.to_dict()
    del stored["policy"]["two_comp_min_returning_restarts"]
    again = Config.from_dict(stored)
    assert again.policy.two_comp_min_returning_restarts is None
    assert again.to_dict() == stored
    wrong = FitPolicy(two_comp_min_returning_restarts=7)
    with pytest.raises(ConfigError):
        Config(ModelSpec(1, (), False), DataSetup(1, None), wrong).validate()
