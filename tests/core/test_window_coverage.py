"""A cut eclipse window is flagged and still timed."""

from __future__ import annotations

import numpy as np
import pytest

from mikulasek_eb.model import EBModel, phase
from mikulasek_eb.timing import combined_flags, virtual_minima, window_coverage
from mikulasek_eb.tom import empty_timings, write_timing_ascii

P, M0 = 1.0, 0.0
SHAPE = dict(A1=0.4, A2=0.2, D1=0.03, G1=1.5, C1=0.0)


def _times(t):
    """Time a noisy curve sampled at ``t`` with its true template."""
    model = EBModel(1, ())
    y = model(phase(t, M0, P), SHAPE) + np.random.default_rng(1).normal(0, 0.001, len(t))
    return virtual_minima(t, y, np.full(len(t), 0.001), model, SHAPE, dict(M0=M0, P0=P))


def test_coverage_is_the_observed_fraction():
    """Full window, one missing point, a gap, a cut end."""
    full = np.arange(-0.2475, 0.25, 0.005)
    assert window_coverage(full, 0.25) == pytest.approx(1.0)
    assert window_coverage(np.delete(full, 50), 0.25) == pytest.approx(1.0)
    gap = full[(full < 0.05) | (full > 0.15)]
    assert window_coverage(gap, 0.25) == pytest.approx(0.8, abs=0.02)
    assert window_coverage(full[full < 0.1], 0.25) == pytest.approx(0.7, abs=0.02)


def test_cut_minima_are_flagged_and_kept():
    """Data that end 0.1 cycle after a minimum: it is timed, and only it is flagged."""
    full, cut = _times(np.arange(-0.4, 3.4, 0.005)), _times(np.arange(-0.4, 3.1, 0.005))
    assert full["window_complete"].all()
    assert list(cut["E"]) == [e for e in full["E"] if e <= 3.0]
    assert list(cut["window_complete"]) == [True] * (len(cut["E"]) - 1) + [False]
    assert cut["coverage"][-1] == pytest.approx(0.7, abs=0.02)
    assert np.array_equal(cut["T"][:-1], full["T"][: len(cut["T"]) - 1])


def test_flag_reaches_the_text_and_the_file(tmp_path):
    """Picture text and header of the ToM file name the incomplete window."""
    assert combined_flags(True, True, False) == "incomplete window"
    assert combined_flags(True, True) == ""
    assert {"coverage", "window_complete"} <= set(empty_timings())
    path = tmp_path / "t.dat"
    vm = _times(np.arange(-0.4, 3.1, 0.005))
    write_timing_ascii(
        path, vm, lightcurve="x", period=P, t0_jd=0.0, method="m", window=0.25, events="all",
        extra_comments=[],
    )
    text = path.read_text()
    assert "# incomplete_windows: 1" in text
    assert "# incomplete window E=+3.0" in text
    assert sum(not line.startswith("#") for line in text.splitlines()) == len(vm["T"])
