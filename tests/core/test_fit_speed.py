"""Reuse of identical fits and the evaluation limit."""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from mikulasek_eb import Config
from mikulasek_eb.config import MAX_EVALUATIONS, DataSetup, FitPolicy, ModelSpec
from mikulasek_eb.errors import ConfigError, EvaluationLimitReached
from mikulasek_eb.fitting import fit_global
from mikulasek_eb.model import EBModel, phase
from mikulasek_eb.reuse import active_store, share_fits

TRUE = dict(A1=0.40, A2=0.20, D1=0.05, G1=1.5, C1=0.0, H2=0.02)
P = 0.9
FREE = ["A1", "A2", "D1", "G1", "H2"]


@pytest.fixture(scope="module")
def data():
    """Noisy synthetic curve and a rough start."""
    t = np.arange(58000.0, 58010.0, 0.01)
    y = EBModel(1, (2,))(phase(t, 58000.3, P), TRUE)
    y = y + np.random.default_rng(2).normal(0.0, 0.003, len(t))
    return t, y, np.full(len(t), 0.003), dict(TRUE, A1=0.3, G1=1.0), dict(M0=58000.301, P0=P)


def _fit(data, **changes):
    """One global fit with some arguments replaced."""
    t, y, s, p0, e0 = data
    args = dict(t=t, y=y, sigma=s, model=EBModel(1, (2,)), p0=p0, free=FREE, ephem0=e0, order=1)
    return fit_global(**{**args, **changes})


def _same(a, b):
    """Two results hold exactly the same numbers."""
    assert (a.p, a.ephem, a.err, a.chi2, a.dof, a.nfev) == (
        b.p, b.ephem, b.err, b.chi2, b.dof, b.nfev)
    np.testing.assert_array_equal(a.cov, b.cov)
    np.testing.assert_array_equal(a.resid, b.resid)


def test_a_repeated_fit_is_reused_and_identical(data):
    """The second call is not fitted, and changing its result does not harm the next."""
    alone = _fit(data)
    with share_fits() as store:
        first = _fit(data)
        first.p["A1"] = -1.0
        first.resid[:] = 0.0
        second = _fit(data)
    assert store.counts() == dict(calls=2, reused=1, stopped=0)
    _same(second, alone)
    assert active_store() is None


def test_any_change_of_the_input_makes_a_new_fit(data):
    """Everything that affects the result is part of the key."""
    t, y, s, p0, e0 = data
    y2, seg = y.copy(), (t > 58005.0).astype(int)
    y2[7] += 1e-9
    changes = [
        dict(y=y2), dict(sigma=2 * s), dict(t=t + 1e-9), dict(seg=seg), dict(order=2),
        dict(p0=dict(p0, G1=1.1)), dict(p0=dict(p0, C1=0.01)), dict(free=FREE[:-1]),
        dict(ephem0=dict(e0, M0=e0["M0"] + 1e-6)), dict(free_ephem=("M0",)),
        dict(rescale=False), dict(bounds=dict(D1=(1e-3, 0.3))), dict(max_evaluations=1500),
        dict(model=EBModel(2, (2,))),
        dict(model=EBModel(1, (2,), exposure_days=0.02, nsub=3, period_days=P)),
        dict(model=EBModel(1, (2,), exposure_days=0.02, nsub=5, period_days=P)),
    ]
    with share_fits() as store:
        _fit(data)
        for change in changes:
            _fit(data, **change)
    assert store.counts() == dict(calls=len(changes) + 1, reused=0, stopped=0)


def test_a_nested_block_uses_the_outer_store(data):
    """The steps of a search share their fits."""
    with share_fits() as outer:
        _fit(data)
        with share_fits() as inner:
            _fit(data)
    assert inner is outer and outer.reused == 1


def test_a_stopped_fit_raises_and_is_counted_once(data, caplog):
    """The limit makes the fit fail as not converged, also when it is reused."""
    with pytest.raises(EvaluationLimitReached):
        _fit(data, max_evaluations=10)
    assert "max_evaluations=10" in caplog.text
    with share_fits() as store:
        for _ in range(2):
            with pytest.raises(EvaluationLimitReached):
                _fit(data, max_evaluations=10)
    assert store.counts() == dict(calls=2, reused=1, stopped=1)


def test_evaluation_limit_in_the_configuration():
    """Default, validation, and a policy stored before the limit existed."""
    cfg = Config(ModelSpec(1, (2,), False), DataSetup(1, None))
    assert cfg.policy.max_evaluations == cfg.to_fit_config().max_evaluations == MAX_EVALUATIONS
    assert Config.from_dict(cfg.to_dict()) == cfg
    old = cfg.to_dict()
    del old["policy"]["max_evaluations"]
    loaded = Config.from_dict(old)
    assert loaded.policy.max_evaluations is None
    assert loaded.to_dict() == old  # so its hash is the one it had
    assert loaded.config_hash() != cfg.config_hash()
    for bad in (0, -5, 1.5, True):
        with pytest.raises(ConfigError, match="max_evaluations"):
            dataclasses.replace(cfg, policy=FitPolicy(max_evaluations=bad)).validate()
