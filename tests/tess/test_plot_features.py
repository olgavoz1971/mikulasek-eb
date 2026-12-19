"""Smoke tests of the features figure (selection layer and TESS wrapper)."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

import mikulasek_eb_tess as tess  # noqa: E402
from mikulasek_eb.helpers import absolute_jd_to_mjd  # noqa: E402
from mikulasek_eb.selection.plotting import plot_features as core_plot_features  # noqa: E402
from mikulasek_eb_tess.io import load_tess_votable  # noqa: E402
from mikulasek_eb_tess.plotting import plot_features  # noqa: E402

DATA = Path(__file__).resolve().parents[2] / "data" / "EK_Com_sector_49.vot"


@pytest.fixture(scope="module")
def ek_com():
    lc = load_tess_votable(DATA)
    t = absolute_jd_to_mjd(np.asarray(lc["t"], float))
    mag, sig = np.asarray(lc["mag"], float), np.asarray(lc["sig"], float)
    f = tess.extract_features(t, mag, sig, lc["period"], lc["epoch_jd"])
    return f, t, mag


@pytest.mark.parametrize("style", ["paper", "slides"])
def test_plot_features_draws(tmp_path, ek_com, style):
    """Both styles write a file; nothing is missing on EK Com."""
    f, t, mag = ek_com
    fig, missing = plot_features(f, t, mag, title="EK Com", save_path=tmp_path / "f.png", style=style)
    plt.close(fig)
    assert (tmp_path / "f.png").is_file()
    assert missing == []


def test_plot_features_lists_unmeasured_features(tmp_path, ek_com):
    """A feature set to None is not drawn and is listed with its note."""
    f, t, mag = ek_com
    shape = dict(f.shape, bottom_ratio=None)
    broken = replace(f, shape=shape, notes=list(f.notes) + ["bottom_ratio: test note"])
    fig, missing = core_plot_features(broken, t, mag, save_path=tmp_path / "g.png")
    plt.close(fig)
    assert missing == ["bottom_ratio: test note"]
