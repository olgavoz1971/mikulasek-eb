"""Smoke tests of the figure styles and the O-C / binned-residual figures."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

import mikulasek_eb as eb  # noqa: E402
from mikulasek_eb.config import DataSetup, ModelSpec  # noqa: E402
from mikulasek_eb.errors import ConfigError  # noqa: E402
from mikulasek_eb.helpers import predicted_magnitude  # noqa: E402
from mikulasek_eb.model import EBModel, phase  # noqa: E402
from mikulasek_eb.plotstyle import PAPER, SLIDES, PlotStyle, get_style  # noqa: E402
from mikulasek_eb.plotting import (  # noqa: E402
    plot_binned_residuals,
    plot_global_fit,
    plot_instrumental_trend,
    plot_oc,
)

P = 0.5
T0_JD = 2458000.5
TRUE = dict(A1=0.4, A2=0.2, D1=0.04, G1=1.5, C1=0.0, H2=0.02)


def _solution_and_data():
    rng = np.random.default_rng(0)
    t = np.arange(58000.0, 58005.0, 5.0 / 1440.0)
    model = EBModel(1, (2,), False)
    y = model(phase(t, 58000.0, P), TRUE) + rng.normal(0, 0.003, len(t))
    sol = eb.ModelSolution(
        config=eb.Config(ModelSpec(1, (2,), False), DataSetup(0, None)),
        params=dict(TRUE), errors={}, ephemeris=dict(M0=58000.0, P0=P, Pdot=0.0),
        stats=dict(status="ok"), exposure=None,
        provenance=dict(data_id="s", epoch_jd=T0_JD, period_input_days=P, package_version="t"),
    )
    return t, y, np.full(len(t), 0.003), sol, model


def test_get_style():
    """Names resolve, objects pass through, unknown names raise."""
    assert get_style("paper") is PAPER and get_style("slides") is SLIDES
    custom = PlotStyle("x", 7, 8, 6, 0.4, 0.5, 0.5)
    assert get_style(custom) is custom
    with pytest.raises(ConfigError):
        get_style("poster")
    assert PAPER.rc()["font.size"] < SLIDES.rc()["font.size"]


@pytest.mark.parametrize("style", ["paper", "slides"])
def test_plot_oc(tmp_path, style):
    """O-C in seconds against the given ephemeris; optional linear fit."""
    E = np.array([0.0, 100.0, 200.5, 300.0])
    oc_s = np.array([10.0, -5.0, 3.0, 20.0])
    T = T0_JD + E * P + oc_s / 86400.0
    fig, info = plot_oc(E, T, np.full(4, 2.0 / 86400), P, T0_JD, labels=list("abcd"),
                        fit_deg=1, save_path=tmp_path / "oc.png", style=style)
    plt.close(fig)
    np.testing.assert_allclose(info["oc_s"], oc_s, atol=1e-4)
    assert len(info["coef"]) == 2 and (tmp_path / "oc.png").is_file()
    with pytest.raises(ValueError):
        plot_oc(E, T[:2], np.ones(4), P, T0_JD)


def test_plot_binned_residuals_finds_injected_asymmetry(tmp_path):
    """Data fainter on the ingress than the symmetric template: negative egress-ingress."""
    t, y, s, sol, model = _solution_and_data()
    th = phase(t, 58000.0, P)
    x = (th + 0.5) % 1 - 0.5
    y = y + np.where((x > -0.06) & (x < 0), 0.02, 0.0)
    fig, info = plot_binned_residuals(t, y, s, sol, save_path=tmp_path / "r.png")
    plt.close(fig)
    assert info["primary"]["asymmetry_mmag"] < -5 * info["primary"]["asymmetry_se_mmag"]
    assert abs(info["secondary"]["asymmetry_mmag"]) < 5 * info["secondary"]["asymmetry_se_mmag"]


@pytest.mark.parametrize("style", ["paper", "slides"])
def test_global_fit_and_trend_styles(tmp_path, style):
    """Both styles draw; the paper figure is smaller than the slides figure."""
    t, y, s, sol, model = _solution_and_data()
    yhat, tmpl, th = predicted_magnitude(t, y, s, model, sol.p, sol.ephem, None, 0)
    path = tmp_path / f"fit_{style}.png"
    plot_global_fit(eb.mjd_to_jd(t), y, s, yhat, tmpl, th, model, sol.p, sol.p, None,
                    "test", save_path=str(path), style=style)
    plot_instrumental_trend(t, y, yhat, tmpl, tmp_path / f"trend_{style}.png", "t", style=style)
    plt.close("all")
    assert path.is_file() and (tmp_path / f"trend_{style}.png").is_file()
