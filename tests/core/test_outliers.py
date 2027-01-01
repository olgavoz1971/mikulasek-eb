"""Outliers are kept and flagged; on request they are removed with a record."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from mikulasek_eb.config import TimingRecipe
from mikulasek_eb.model import EBModel, phase
from mikulasek_eb.timing import combined_flags
from mikulasek_eb.tom import empty_timings, find_outliers, time_with_recipe, write_timing_ascii

P, M0 = 1.0, 58000.0
SHAPE = dict(A1=0.4, A2=0.2, D1=0.03, G1=1.5, C1=0.0)


@pytest.fixture(scope="module")
def curve():
    """Twelve cycles; the primary of cycle 5 comes 3 minutes late."""
    t = M0 + np.arange(-0.4, 11.6, 0.004)
    th = phase(t, M0, P)
    th = np.where(np.abs(th - 5.0) < 0.25, th - 180.0 / 86400.0, th)
    y = EBModel(1, ())(th, SHAPE) + np.random.default_rng(4).normal(0, 0.001, len(t))
    return t, y, np.full(len(t), 0.001)


def _time(curve, recipe):
    """Times of the primary minima and the rejected events."""
    template = SimpleNamespace(p=SHAPE, ephem=dict(M0=M0, P0=P))
    rejected = []
    out = time_with_recipe(
        *curve, EBModel(1, ()), template, "primary", M0 + 2400000.5, P, recipe, rejected
    )
    return out, rejected


def test_an_outlier_is_kept_and_flagged(curve, tmp_path):
    """Default: every minimum stays, one has the flag, and the file says so."""
    out, rejected = _time(curve, TimingRecipe())
    assert len(out["E"]) == 12 and rejected == []
    assert list(out["E"][out["outlier"]]) == [5.0]
    path = tmp_path / "t.dat"
    write_timing_ascii(
        path, out, lightcurve="x", period=P, t0_jd=M0 + 2400000.5, method="m",
        window=0.25, events="primary", extra_comments=[],
    )
    text = path.read_text()
    assert "# outliers: 1" in text and "# outlier E=+5.0" in text
    assert combined_flags(True, True, True, True) == "outlier"


def test_removal_on_request_is_recorded(curve):
    """The other times are the same; the removed one is listed with its time."""
    kept, _ = _time(curve, TimingRecipe())
    out, rejected = _time(curve, TimingRecipe(clip_outliers=True))
    assert np.array_equal(out["T"], kept["T"][~kept["outlier"]])
    assert [(r["E"], r["reason"]) for r in rejected] == [(5.0, "outlier")]
    assert rejected[0]["T_pred_jd"] == pytest.approx(M0 + 2400000.5 + 5.0, abs=1e-4)


def test_a_large_error_is_an_outlier_and_empty_input_is_allowed():
    """The error test works alone; no minima give no flags."""
    e = np.arange(8.0)
    vm = dict(E=e, T=e.copy(), sigma=np.where(e == 3, 0.1, 0.001))
    assert list(np.flatnonzero(find_outliers(vm))) == [3]
    assert len(find_outliers(empty_timings())) == 0
