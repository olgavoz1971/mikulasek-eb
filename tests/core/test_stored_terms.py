"""Terms kept by EBModel change the speed, never the result."""

from __future__ import annotations

import copy

import numpy as np
import pytest

from mikulasek_eb import model as module
from mikulasek_eb.fitting import fit_global
from mikulasek_eb.model import EBModel, phase

P = dict(
    A1=0.4, A2=0.2, D1=0.03, G1=1.5, C1=-0.1, K1=0.01, D2=0.04, G2=0.8, C2=0.0,
    A1b=0.1, D1b=0.01, G1b=3.0, H1=0.01, H2=0.05, S1=0.02,
)
THETA = np.sort(np.random.default_rng(1).uniform(-3.0, 40.0, 3000))


def _new(profile, exposure):
    """A model with every kind of term."""
    extra = dict(exposure_days=0.02, period_days=0.8) if exposure else {}
    return EBModel(profile, (1, 2), True, kterm=profile == 1, **extra)


@pytest.mark.parametrize("exposure", [False, True])
@pytest.mark.parametrize("profile", [1, 3, 4])
def test_results_are_identical_to_a_new_model(profile, exposure):
    """Random changes of parameters and phases, against a model without memory."""
    rng = np.random.default_rng(profile)
    kept, p, theta = _new(profile, exposure), dict(P), THETA
    for _ in range(120):
        if rng.random() < 0.2:
            theta = THETA + rng.choice([0.0, 1e-9, 0.01])
        name = rng.choice(list(P))
        p = dict(p, **{name: P[name] * rng.choice([1.0, 1.0 + 1e-8, 1.1])})
        assert np.array_equal(kept(theta, p), _new(profile, exposure)(theta, p))


def test_changed_arrays_are_noticed():
    """Neither the caller's phases nor a returned array are part of the memory."""
    model, theta = _new(1, False), THETA.copy()
    first = model(theta, P)
    first += 1.0
    assert np.array_equal(model(theta, P), _new(1, False)(THETA, P))
    theta += 0.1
    assert np.array_equal(model(theta, P), _new(1, False)(theta, P))


def test_an_amplitude_change_calculates_no_profile(monkeypatch):
    """This is the gain: only a new shape needs a new profile."""
    calls = []

    def counted(*args, **kwargs):
        """Profile 3 that counts its calls."""
        calls.append(1)
        return module.prof3(*args, **kwargs)

    monkeypatch.setitem(module.PROFILES, 3, counted)
    model = EBModel(3, (2,))
    p = dict(A1=0.4, A2=0.2, D1=0.03, G1=1.5, H2=0.05)
    model(THETA, p)
    assert len(calls) == 2
    model(THETA, dict(p, A1=0.5, H2=0.0))
    assert len(calls) == 2
    model(THETA, dict(p, G1=1.6))
    assert len(calls) == 4


def test_copies_and_finished_fits_hold_no_arrays():
    """The memory is not copied, and a fit leaves none behind."""
    model = EBModel(1, (2,))
    p = dict(A1=0.4, A2=0.2, D1=0.03, G1=1.5, C1=0.0, H2=0.05)
    t = np.arange(0.0, 12.0, 0.004)
    y = model(phase(t, 0.3, 0.9), p) + np.random.default_rng(2).normal(0, 0.001, len(t))
    assert model._terms is not None
    assert copy.deepcopy(model)._terms is None
    fit_global(t, y, np.full(len(t), 0.001), model, p, ["A1", "D1"], dict(M0=0.3, P0=0.9))
    assert model._terms is None
