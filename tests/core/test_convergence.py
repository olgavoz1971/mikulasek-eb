"""The solver reaches the minimum whatever the origin of the times."""

from __future__ import annotations

import numpy as np
import pytest

from mikulasek_eb.fitting import fit_global
from mikulasek_eb.model import EBModel, phase

TRUE = dict(A1=0.40, A2=0.20, D1=0.03, G1=2.0, C1=0.0, H2=0.02)
P = 0.9
FREE = ["A1", "A2", "D1", "G1", "H2"]


def _fit(origin, start, m0_shift=0.002):
    """Fit the same noisy curve with its times counted from ``origin``."""
    t = np.arange(0.0, 12.0, 0.004)
    model = EBModel(1, (2,))
    y = model(phase(t, 0.3, P), TRUE) + np.random.default_rng(5).normal(0, 0.001, len(t))
    s = np.full(len(t), 0.001)
    e0 = dict(M0=origin + 0.3 + m0_shift, P0=P)
    return fit_global(t + origin, y, s, model, start, FREE, e0, order=1)


@pytest.mark.parametrize("origin", [58000.0, 2458000.0])
def test_result_does_not_depend_on_the_time_origin(origin):
    """MJD and JD give the fit of the times counted from zero."""
    start = dict(TRUE, A1=0.35, G1=1.0)
    near, far = _fit(0.0, start), _fit(origin, start)
    assert far.chi2 == pytest.approx(near.chi2, abs=0.05)
    assert far.ephem["M0"] - origin == pytest.approx(near.ephem["M0"], abs=0.05 * near.err["M0"])
    assert far.err["M0"] == pytest.approx(near.err["M0"], rel=0.01)
    for name in FREE:
        assert far.p[name] == pytest.approx(near.p[name], abs=0.1 * near.err[name])


@pytest.mark.parametrize("factor", [0.8, 0.95, 1.01, 1.05, 1.2])
def test_different_starts_reach_the_same_chi2(factor):
    """Small and large changes of the start end at the same minimum."""
    best = _fit(58000.0, TRUE, m0_shift=0.0)
    start = dict(TRUE, D1=TRUE["D1"] * factor, G1=TRUE["G1"] / factor)
    r = _fit(58000.0, start)
    assert r.success
    assert r.chi2 == pytest.approx(best.chi2, abs=0.2)
