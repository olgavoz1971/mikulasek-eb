"""Both eclipses have one shape until a separate secondary shape is accepted."""

from __future__ import annotations

import numpy as np
import pytest

from mikulasek_eb import pipeline
from mikulasek_eb.config import Config, DataSetup, FitPolicy, ModelSpec
from mikulasek_eb.model import EBModel, phase
from mikulasek_eb.pipeline import run_staged_fit
from mikulasek_eb.validity import components

P, M0 = 1.3, 58000.4
SAME = dict(A1=0.45, D1=0.03, G1=2.5, C1=0.0, A2=0.25)
OTHER = dict(SAME, D2=0.05, G2=1.2, C2=0.0)
NAMES = {"D2", "G2", "C2"}


def _fit(truth, outliers=False, profile=1, **policy):
    """Staged fit of a noisy curve with the given eclipses."""
    t = 58000.0 + np.arange(0.0, 13.0, 0.004)
    y = EBModel(1, ())(phase(t, M0, P), truth) + np.random.default_rng(5).normal(0, 0.002, len(t))
    if outliers:
        y[np.abs((phase(t, M0, P) % 1) - 0.25) < 0.001] += 0.05
    policy = dict(dict(allow_two_component=False), **policy)
    cfg = Config(ModelSpec(profile, (), False), DataSetup(1, None), FitPolicy(**policy))
    r = run_staged_fit(t, y, np.full(len(t), 0.002), P, M0 + 2400000.5, cfg.to_fit_config())
    return r, len(t)


@pytest.mark.parametrize("profile", (1, 2, 3, 4))
def test_a_refused_separate_shape_leaves_one_shape(profile):
    """The stored template has no secondary shape, so both eclipses are the same."""
    r, _ = _fit(SAME, profile=profile)
    assert not NAMES & set(r.adopted.p) and not NAMES & set(r.adopted.names)
    one, two = components(r.model, r.adopted.p)
    assert (one["D"], one["G"], one["C"]) == (two["D"], two["G"], two["C"])


def test_the_shape_follows_the_data_and_not_the_rough_start():
    """The common width and Gamma are the true ones."""
    p = _fit(SAME)[0].adopted.p
    assert p["D1"] == pytest.approx(0.03, rel=0.03) and p["G1"] == pytest.approx(2.5, rel=0.1)


def test_one_shape_stays_after_the_clip_and_the_weighted_refit():
    """Steps 5 and the weighted refit add no secondary shape."""
    r, n = _fit(SAME, outliers=True, eclipse_weight=3.0)
    assert len(r.t_mjd) < n
    assert not NAMES & set(r.adopted.p) and not NAMES & set(r.single_component.p)


def test_different_eclipses_still_get_their_own_shapes():
    """A real difference is found and fitted."""
    p = _fit(OTHER)[0].adopted
    assert {"D2", "G2"} <= set(p.names)
    assert p.p["D2"] == pytest.approx(0.05, rel=0.05) and p.p["G2"] == pytest.approx(1.2, rel=0.1)


def test_the_separate_shape_starts_from_the_fitted_primary(monkeypatch):
    """The start of step 4 is the common shape found before, not the rough guess."""
    starts = []
    original = pipeline.fit_global

    def record(t, y, s, model, p0, free, *args, **kwargs):
        """Keep the starting template of every fit that frees D2."""
        if "D2" in free:
            starts.append(dict(p0))
        return original(t, y, s, model, p0, free, *args, **kwargs)

    monkeypatch.setattr(pipeline, "fit_global", record)
    _fit(SAME)
    assert len(starts) == 1
    assert starts[0]["D2"] == starts[0]["D1"] == pytest.approx(0.03, rel=0.03)
    assert starts[0]["G2"] == starts[0]["G1"]


def test_an_older_template_with_equal_shapes_is_the_same_curve():
    """A stored template may have D2 = D1 written out; the curve is identical."""
    th = np.linspace(-0.5, 0.5, 501)
    old = dict(SAME, D2=SAME["D1"], G2=SAME["G1"], C2=SAME["C1"])
    assert np.array_equal(EBModel(1, ())(th, SAME), EBModel(1, ())(th, old))
