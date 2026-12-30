"""The stored baseline basis gives the same residuals as a least-squares solution."""

from __future__ import annotations

import numpy as np
import pytest

from mikulasek_eb.fitting import _Nuisance


@pytest.mark.parametrize("sizes", [(300,), (200, 90, 10), (200, 1, 2, 3)])
@pytest.mark.parametrize("order", [0, 1, 3])
def test_projection_equals_least_squares(sizes, order):
    """The stored basis gives the residuals of ``lstsq``, also for very short segments."""
    rng = np.random.default_rng(3)
    t = 58000.0 + np.sort(rng.uniform(0, 20, sum(sizes)))
    seg = np.repeat(np.arange(len(sizes)), sizes)
    w = rng.uniform(100, 300, len(t))
    rw = rng.normal(size=len(t)) + 1e-3 * w * (t - 58000.0)
    nui = _Nuisance(t, w, seg, order)
    expect = rw.copy()
    for idx, V in nui.blocks:
        expect[idx] = rw[idx] - V @ np.linalg.lstsq(V, rw[idx], rcond=None)[0]
    np.testing.assert_allclose(nui.project(rw), expect, atol=1e-10)


def test_projection_with_a_degenerate_segment():
    """Two points at the same time: the slope is undefined, as ``lstsq`` treats it."""
    t = np.r_[np.linspace(0, 1, 20), 5.0, 5.0]
    nui = _Nuisance(t, np.ones(22), np.r_[np.zeros(20, int), 1, 1], 1)
    out = nui.project(np.r_[np.zeros(20), 1.0, 3.0])
    np.testing.assert_allclose(out[-2:], [-1.0, 1.0], atol=1e-12)
