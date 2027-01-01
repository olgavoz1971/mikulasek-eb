"""Tests of the fit verdict: a numerical needle must be flagged and must not be timed."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import mikulasek_eb as eb
from mikulasek_eb import validity
from mikulasek_eb.errors import UnreliableSolution
from mikulasek_eb.helpers import absolute_jd_to_mjd
from mikulasek_eb_tess.io import load_tess_votable
from mikulasek_eb.model import EBModel, phase

GENERATED = Path("/home/voz/projects/UPJS/EB_synthetic_lc")
RUNAWAY_1800 = (
    "results/n01/detached/detached_none_nooconnell_SP_L000_SP_L000_1800_c1800.vot",
    "results/n01/detached/detached_none_nooconnell_SP_L180_SP_L180_1800_c1800.vot",
)
SPOT_FREE_120 = (
    "results/n01/detached/detached_none_nooconnell_SP_none_SP_none_120_c120.vot"
)

NORMAL = dict(A1=0.5, A2=0.4, D1=0.02, G1=1.0, C1=0.0, D2=0.02, G2=1.0, C2=0.0)


def test_normal_template_has_no_limit_reason():
    """A typical detached eclipse pair passes the limits."""
    model = EBModel(harmonics=())
    assert validity.limit_reasons(model, NORMAL, 0.5, None) == []


@pytest.mark.parametrize(
    "change",
    [
        dict(G1=2.4e-6, A1=38000.0),
        dict(G1=0.05),
        dict(G1=100.0),
        dict(D1=0.25, G1=2.2),
        dict(A1=5.0),
        dict(A1=-0.2),
    ],
)
def test_runaway_and_unphysical_templates_are_bound_active(change):
    """A needle, a too-wide eclipse and an impossible depth each give a reason."""
    model = EBModel(harmonics=())
    p = {**NORMAL, **change}
    assert validity.limit_reasons(model, p, 0.5, None)


def test_core_scope_checks_the_narrower_component():
    """The core rule judges the component with the smaller width."""
    from mikulasek_eb.pipeline import _rel_err_names

    label, names = _rel_err_names({"D1": 0.32, "D1b": 0.016}, "core")
    assert label == "narrower component"
    assert names == ("A1b", "D1b", "G1b")
    assert _rel_err_names({"D1": 0.016, "D1b": 0.13}, "all")[1] == (
        "A1",
        "D1",
        "G1",
        "A1b",
        "D1b",
        "G1b",
    )


def test_two_component_negative_amplitude_is_allowed():
    """The second component may be negative; only its size is limited."""
    model = EBModel(harmonics=())
    p = {**NORMAL, "A1b": -0.1, "D1b": 0.03, "G1b": 1.5}
    assert validity.limit_reasons(model, p, 0.5, None) == []


def test_fwhm_matches_the_closed_form():
    """The numerical FWHM of profile 1 agrees with 2 D arccosh(1 - ln(1 - 2^(-1/G)))."""
    model = EBModel(harmonics=())
    comp = validity.components(model, NORMAL)[0]
    exact = 2 * NORMAL["D1"] * np.arccosh(1 - np.log(1 - 2 ** (-1 / NORMAL["G1"])))
    assert validity.component_fwhm(model, comp) == pytest.approx(exact, rel=2e-3)


@pytest.mark.parametrize("settings", [dict(nsub=21), dict(exposure_grid=8000)])
def test_spike_narrower_than_the_sub_step_is_not_converged(settings):
    """A spike narrower than a step of the exposure average is refused."""
    model = EBModel(harmonics=(), exposure_days=0.0167, period_days=0.87, **settings)
    needle = {**NORMAL, "A1": -20.0, "D1": 5e-6, "G1": 1.0}
    spike = {**NORMAL, "A1": 40.0, "D1": 0.055, "G1": 1e-5}
    assert validity._exposure_reason(model, needle, 0.012) is not None
    if "nsub" in settings:
        assert validity._exposure_reason(model, spike, 0.012) is not None
    assert validity._exposure_reason(model, NORMAL, 0.012) is None
    # Whatever the average gives, the shape limits refuse both.
    for p in (needle, spike):
        assert validity.limit_reasons(model, p, 0.5, 0.0167 / 0.87)


def _synthetic(seed=3):
    """Two-eclipse light curve from the model, 20 cycles at 10 minute cadence."""
    rng = np.random.default_rng(seed)
    period = 0.87
    t = 58000.0 + np.arange(0.0, 20 * period, 600.0 / 86400.0)
    model = EBModel(harmonics=())
    mag = 10.0 + model(phase(t, 58000.0, period), NORMAL)
    sig = np.full(len(t), 0.006)
    return t, mag + rng.normal(0.0, 0.006, len(t)), sig, period


def test_clean_synthetic_fit_is_ok_and_can_be_timed():
    """A well-sampled clean curve is ok, and ``time`` runs."""
    t, mag, sig, period = _synthetic()
    cfg = eb.Config(
        eb.ModelSpec(profile=1, harmonics=(), ocon=False),
        eb.DataSetup(baseline_order=1, gap_split_days=None),
        eb.FitPolicy(allow_two_component=False),
        eb.TimingRecipe(window=0.12),
    )
    out = eb.fit(t, mag, sig, period, 58000.0 + 2400000.5, cfg)
    assert out.solution.stats["status"] == "ok"
    trial = out.solution.stats["two_component_trial"]
    assert trial["tried"] is False and trial["reason"] == "not allowed"
    result = eb.time(out.t_mjd, out.mag, out.sig, out.solution)
    assert len(result.timings["primary"]["T"]) > 0


def test_time_refuses_a_flagged_solution():
    """``time`` raises for any status but ok, and for a missing status."""
    t, mag, sig, period = _synthetic()
    cfg = eb.Config(
        eb.ModelSpec(profile=1, harmonics=(), ocon=False),
        eb.DataSetup(baseline_order=1, gap_split_days=None),
        eb.FitPolicy(allow_two_component=False),
        eb.TimingRecipe(window=0.12),
    )
    out = eb.fit(t, mag, sig, period, 58000.0 + 2400000.5, cfg)
    solution = out.solution
    for status in ("bound-active", "unresolved"):
        solution.stats["status"] = status
        solution.stats["status_reasons"] = ["test"]
        with pytest.raises(UnreliableSolution):
            eb.time(out.t_mjd, out.mag, out.sig, solution)
    del solution.stats["status"]
    with pytest.raises(UnreliableSolution):
        eb.time(out.t_mjd, out.mag, out.sig, solution)


def _fit_generated(relative: str, max_evaluations: int | None = 2000, harmonics=(2,)):
    """Fit one generated curve with profile 1 and the given harmonics."""
    import dataclasses

    from mikulasek_eb_tess import extract_features, propose_candidates

    path = GENERATED / relative
    if not path.is_file():
        pytest.skip(f"{path} not available")
    payload = load_tess_votable(path)
    t = absolute_jd_to_mjd(payload["t"])
    features = extract_features(
        t, payload["mag"], payload["sig"], payload["period"], payload["epoch_jd"]
    )
    own = propose_candidates(features)[0].config.data
    cfg = eb.Config(
        eb.ModelSpec(profile=1, harmonics=harmonics, ocon=True),
        dataclasses.replace(own, baseline_order=1),
        eb.FitPolicy(allow_two_component=True, max_evaluations=max_evaluations),
        eb.TimingRecipe(window=0.12),
    )
    return eb.fit(
        t,
        payload["mag"],
        payload["sig"],
        payload["period"],
        payload["epoch_jd"],
        cfg,
        data_id=path.stem,
    )


@pytest.mark.slow
@pytest.mark.parametrize("relative", RUNAWAY_1800)
def test_runaway_1800_curves_are_not_ok(relative):
    """A spot wave without its cosine (harmonic 1) turns the primary into a needle.

    The model has the harmonics 2 and 3 only. The needle is refused and cannot be timed.
    """
    out = _fit_generated(relative, max_evaluations=None, harmonics=(2, 3))
    assert out.solution.stats["status"] == "bound-active", out.solution.stats
    assert out.solution.p["G1"] < 0.01
    with pytest.raises(UnreliableSolution):
        eb.time(out.t_mjd, out.mag, out.sig, out.solution)


@pytest.mark.slow
@pytest.mark.parametrize("relative", RUNAWAY_1800)
def test_the_same_curves_are_fitted_to_the_noise_with_harmonic_1(relative):
    """With the missing cosine the same curves are good fits."""
    out = _fit_generated(relative, harmonics=(1, 2))
    assert out.solution.stats["status"] == "ok"
    assert out.solution.stats["rms_over_noise"] < 1.1


@pytest.mark.slow
def test_a_poor_fit_of_an_incomplete_model_is_ok_with_a_warning():
    """Harmonic 2 only: sound numbers, twice the noise, and the warning says so."""
    stats = _fit_generated(RUNAWAY_1800[0], harmonics=(2,)).solution.stats
    assert stats["status"] == "ok" and stats["rms_over_noise"] > 1.5
    assert any("leaves structure" in w for w in stats["status_warnings"])


def test_a_stopped_fit_is_not_ok_and_gets_the_trust_region_retry(monkeypatch):
    """The limit marks the solution and does not take away its second chance."""
    import dataclasses

    from mikulasek_eb import pipeline
    from mikulasek_eb.selection.candidates import Candidate
    from mikulasek_eb.selection.search import select_model
    from mikulasek_eb_tess import RULES, extract_features

    original = pipeline.fit_global

    def stopped(*args, **kwargs):
        """Every Levenberg-Marquardt fit ends at the limit; the bounded ones do not."""
        result = original(*args, **kwargs)
        if kwargs.get("bounds"):
            return result
        return dataclasses.replace(result, success=False, stop_note="the fit was stopped after 9")

    monkeypatch.setattr(pipeline, "fit_global", stopped)
    t, mag, sig, period = _synthetic()
    epoch = 58000.0 + 2400000.5
    features = extract_features(t, mag, sig, period, epoch)

    def select(retry):
        """One candidate, with or without the retry."""
        cfg = eb.Config(
            eb.ModelSpec(profile=1, harmonics=(), ocon=False),
            eb.DataSetup(baseline_order=1, gap_split_days=None),
            eb.FitPolicy(allow_two_component=False, retry_bound_active=retry),
        )
        return select_model(
            t, mag, sig, period, epoch, features=features,
            candidates=[Candidate("x", cfg, ())], rules=RULES,
        )

    rescued = select(True)
    assert rescued.table[0].status == "ok"
    assert rescued.best.config.policy.bounded_solver
    refused = select(False)
    assert refused.best is None
    assert refused.table[0].status.startswith("unresolved: the fit was stopped after 9")
    with pytest.raises(UnreliableSolution):
        eb.time(t, mag, sig, refused.fits["x"].solution)


@pytest.mark.slow
def test_spot_free_120_stays_ok():
    """The spot-free 120 s curve is ok and is still timed."""
    out = _fit_generated(SPOT_FREE_120)
    assert out.solution.stats["status"] == "ok", out.solution.stats
    result = eb.time(out.t_mjd, out.mag, out.sig, out.solution)
    assert len(result.timings["primary"]["T"]) > 0
