"""Coverage check of ``time_cycles``: a cycle cut by a gap or by the data edge is refused."""

from __future__ import annotations

import numpy as np
import pytest

import mikulasek_eb as eb
from mikulasek_eb.api import cycle_coverage
from mikulasek_eb.config import DataSetup, ModelSpec
from mikulasek_eb.helpers import absolute_jd_to_mjd
from mikulasek_eb.model import EBModel, phase

TRUE = dict(A1=0.40, A2=0.20, D1=0.05, G1=1.5, C1=0.0, H2=0.02)
P = 0.9
T0_JD = 2458000.6
M0 = float(absolute_jd_to_mjd(T0_JD))
NOISE = 0.002


def _solution():
    """Hand-built solution with the true parameters."""
    config = eb.Config(
        ModelSpec(profile=1, harmonics=(2,), ocon=False),
        DataSetup(baseline_order=0, gap_split_days=None),
    )
    return eb.ModelSolution(
        config=config, params=dict(TRUE), errors={},
        ephemeris=dict(M0=M0, P0=P, Pdot=0.0), stats=dict(status="ok"), exposure=None,
        provenance=dict(data_id="synthetic", epoch_jd=T0_JD, period_input_days=P,
                        package_version="test"),
    )


def _curve(points_per_cycle):
    """Four whole cycles (numbers 0 to 3 from M0), evenly sampled."""
    n = 4 * points_per_cycle
    th = -0.25 + (np.arange(n) + 0.5) / points_per_cycle
    t = M0 + P * th
    y = EBModel(1, (2,), False)(phase(t, M0, P), TRUE)
    y = y + np.random.default_rng(1).normal(0.0, NOISE, n)
    return t, y, np.full(n, NOISE), th


def _time(t, y, s, keep, **kwargs):
    """Time the cycles of the kept points."""
    return eb.time_cycles(t[keep], y[keep], s[keep], _solution(), **kwargs)


@pytest.mark.parametrize("points", [5, 10, 40, 1000])
def test_complete_cycles_are_timed(points):
    """Normal sampling is not a gap, also with few points in a cycle."""
    t, y, s, _ = _curve(points)
    out = _time(t, y, s, slice(None))
    np.testing.assert_array_equal(out.cycles["E_m0"], [0, 1, 2, 3])
    np.testing.assert_allclose(out.cycles["coverage"], 1.0, atol=1e-9)


@pytest.mark.parametrize("points", [10, 40, 1000])
def test_one_missing_point_does_not_reject(points):
    """A single lost point, inside a cycle or at its edge, leaves the coverage at 1."""
    t, y, s, _ = _curve(points)
    keep = np.ones(len(t), bool)
    keep[[points + 3, 2 * points]] = False
    out = _time(t, y, s, keep)
    assert len(out.cycles["E"]) == 4
    np.testing.assert_allclose(out.cycles["coverage"], 1.0, atol=1e-6)


@pytest.mark.parametrize("points", [10, 40, 1000])
def test_cycle_with_a_gap_is_rejected_with_its_coverage(points):
    """A gap of 30 percent of cycle 1 refuses that cycle only."""
    t, y, s, th = _curve(points)
    keep = ~((th > 1.06) & (th < 1.36))
    out = _time(t, y, s, keep)
    np.testing.assert_array_equal(out.cycles["E_m0"], [0, 2, 3])
    (item,) = out.rejected
    assert item["reason"] == "incomplete_cycle"
    assert float(item["detail"].split("=")[1]) == pytest.approx(0.7, abs=0.01)


def test_cycles_cut_by_the_data_edges_are_rejected():
    """Data starting and ending inside a cycle."""
    t, y, s, th = _curve(200)
    out = _time(t, y, s, (th > 0.0) & (th < 3.55))
    np.testing.assert_array_equal(out.cycles["E_m0"], [1, 2])
    assert [r["reason"] for r in out.rejected] == ["incomplete_cycle"] * 2


def test_limit_can_be_changed_and_does_not_touch_the_times():
    """With the check off all cycles are timed; the common ones are identical."""
    t, y, s, th = _curve(200)
    keep = ~((th > 1.06) & (th < 1.36))
    on, off = _time(t, y, s, keep), _time(t, y, s, keep, min_coverage=0.0)
    assert len(off.cycles["E"]) == 4 and not off.rejected
    same = np.isin(off.cycles["E"], on.cycles["E"])
    for key in on.cycles:
        np.testing.assert_array_equal(on.cycles[key], off.cycles[key][same])
    assert (on.min_coverage, off.min_coverage) == (0.95, 0.0)
    with pytest.raises(ValueError, match="min_coverage"):
        _time(t, y, s, keep, min_coverage=95)


def test_coverage_uses_the_sampling_of_the_cycle_itself():
    """Merged data: cycle 0 at a short step, cycle 1 at a 20 times longer one."""
    for n in (200, 10):
        assert cycle_coverage((np.arange(n) + 0.5) / n - 0.5) == pytest.approx(1.0)
    assert cycle_coverage([0.1]) == 0.0
