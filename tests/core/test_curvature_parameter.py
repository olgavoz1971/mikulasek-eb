"""The staged fit frees the curvature C only for the profile that has it."""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

import mikulasek_eb as eb
from mikulasek_eb import pipeline
from mikulasek_eb.model import EBModel, phase

P = 0.9
M0 = 58000.3


def _run(monkeypatch, profile, change=None, c1=0.0, **policy):
    """Staged fit of a synthetic curve; also returns the free parameters of every fit."""
    truth = dict(A1=0.4, A2=0.2, D1=0.05, G1=1.5, C1=c1, D2=0.05, G2=1.5, C2=c1, H2=0.02)
    t = np.arange(58000.0, 58012.0, 0.005)
    y = EBModel(profile, (2,))(phase(t, M0, P), truth)
    y = y + np.random.default_rng(4).normal(0.0, 0.002, len(t))
    original = pipeline.fit_global
    freed = []

    def recorded(*args, **kwargs):
        result = original(*args, **kwargs)
        freed.append(list(args[5]))
        return result if change is None else change(result)

    monkeypatch.setattr(pipeline, "fit_global", recorded)
    cfg = eb.Config(
        eb.ModelSpec(profile, (2,), False),
        eb.DataSetup(1, None),
        eb.FitPolicy(allow_two_component=False, **policy),
    )
    out = eb.fit(t, y, np.full(len(t), 0.002), P, M0 + 2400000.5, cfg)
    return out, freed


@pytest.mark.parametrize("profile", [2, 3, 4])
def test_profiles_without_curvature_never_free_it(monkeypatch, profile):
    """No stage fits C, so it is not counted as a parameter."""
    out, freed = _run(monkeypatch, profile)
    assert freed and not any(n in names for names in freed for n in ("C1", "C2"))
    r = out.pipeline.adopted
    assert set(r.names) <= {"A1", "A2", "D1", "G1", "D2", "G2", "H2", "M0", "P0"}
    assert len(out.t_mjd) - r.dof == len(r.names) + 2  # plus the straight baseline
    assert not r.rank_deficient


def test_profile_1_still_finds_a_real_curvature(monkeypatch):
    """A curvature in the data is kept."""
    out, freed = _run(monkeypatch, 1, c1=0.1)
    assert any("C1" in names for names in freed)
    assert "C1" in out.pipeline.adopted.names


def test_profile_1_drops_a_curvature_without_an_error(monkeypatch):
    """An error of C1 that could not be calculated is no support for C."""

    def no_error(result):
        if "C1" not in result.err:
            return result
        return dataclasses.replace(result, err=dict(result.err, C1=float("nan")))

    out, _ = _run(monkeypatch, 1, change=no_error, c1=0.1)
    assert "C1" not in out.pipeline.adopted.names
