"""Tests of the informal light-curve description (flavour text, see ``describe.py``)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import mikulasek_eb_tess as tess
from mikulasek_eb.helpers import absolute_jd_to_mjd
from mikulasek_eb.model import EBModel, phase
from mikulasek_eb_tess.io import load_tess_votable

ROOT = Path(__file__).resolve().parent.parent.parent
P = 0.9
M0 = 58000.2
TRUE = dict(A1=0.40, A2=0.20, D1=0.03, G1=2.0, C1=0.0, H2=0.02, S1=0.006)


def _synthetic(period_true=P, n_days=60.0, noise=0.002, seed=1):
    """Detached synthetic star at 10-min cadence, with an O'Connell term."""
    rng = np.random.default_rng(seed)
    t = np.arange(58000.0, 58000.0 + n_days, 10.0 / 1440.0)
    t = t + rng.uniform(-3.0, 3.0, len(t)) / 1440.0
    model = EBModel(1, (2,), True)
    y = model(phase(t, M0, period_true), TRUE) + rng.normal(0, noise, len(t))
    return t, y, np.full(len(t), noise)


def _load(name):
    p = load_tess_votable(ROOT / "data" / f"{name}.vot")
    return p, absolute_jd_to_mjd(p["t"])


def test_synthetic_mentions_oconnell_and_does_not_crash():
    """The synthetic star has a real O'Connell term and no secondary issue."""
    t, y, s = _synthetic()
    f = tess.extract_features(t, y, s, P, 2458000.7)
    text = tess.describe_lightcurve(f)
    assert isinstance(text, str) and text
    assert "O'Connell" in text


def test_ek_com_reads_as_contact_like_with_a_flat_baseline():
    """EK Com has equal depths, no flat stretch at the window, but D1 says the rest is flat."""
    p, t = _load("EK_Com_sector_49")
    f = tess.extract_features(t, p["mag"], p["sig"], p["period"], p["epoch_jd"])
    text = tess.describe_lightcurve(f)
    assert "contact" in text.lower()
    assert "close to flat" in text


def test_v477_lyr_does_not_claim_a_flat_baseline():
    """V477 Lyr's eclipses are narrow (separated by coverage) but the rest keeps varying.

    Regression test for a real mistake: "separated_eclipses" only measures window
    coverage, not flatness, and must not be read as "flat between the eclipses."
    """
    p, t = _load("v477_Lyr_sector_26")
    f = tess.extract_features(t, p["mag"], p["sig"], p["period"], p["epoch_jd"])
    v = f.variation
    assert v["separated_eclipses"] is True
    assert v["ooe_amplitude_over_depth"] > 0.5
    text = tess.describe_lightcurve(f)
    assert "close to flat" not in text
    assert "continuous" in text


def test_missing_features_are_left_out_not_guessed():
    """A record with no secondary measured still returns a sensible, non-crashing text."""
    t, y, s = _synthetic()
    f = tess.extract_features(t, y, s, P, 2458000.7)
    import dataclasses

    stripped = dataclasses.replace(
        f,
        geometry=dict(f.geometry, A2=None, depth_ratio=None, secondary_offset=None),
    )
    text = tess.describe_lightcurve(stripped)
    assert "secondary" in text.lower()
    assert "non-eclipsing" in text or "too shallow" in text
