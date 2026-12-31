"""Tests of candidate rules and the evidence stage."""

from __future__ import annotations

import dataclasses
import json
from pathlib import Path

import numpy as np
import pytest

import mikulasek_eb as eb
from mikulasek_eb.tuning import initial_guess
import mikulasek_eb_tess as tess
from mikulasek_eb.config import Config, DataSetup, ModelSpec
from mikulasek_eb.helpers import absolute_jd_to_mjd
from mikulasek_eb_tess.io import load_tess_votable
from mikulasek_eb.model import EBModel, phase

ROOT = Path(__file__).resolve().parent.parent.parent


def _load(name):
    p = load_tess_votable(ROOT / "data" / f"{name}.vot")
    return p, absolute_jd_to_mjd(p["t"])


def _features(name):
    p, t = _load(name)
    return (
        p,
        t,
        tess.extract_features(t, p["mag"], p["sig"], p["period"], p["epoch_jd"]),
    )


def test_contact_stars_get_contact_harmonic_sets_and_detached_get_measured_ones():
    """EK Com: (1,2,3) and (2,3); AR Aur: the significant harmonics only."""
    _, _, f = _features("EK_Com_sector_49")
    sets = {c.config.model.harmonics for c in tess.propose_candidates(f)}
    assert sets == {(1, 2, 3), (2, 3)}
    _, _, f = _features("AR_Aur_sector_19")
    cands = tess.propose_candidates(f)
    assert len({c.config.model.harmonics for c in cands}) == 1
    assert all("separated eclipses" in c.reasons[0] for c in cands)


def test_candidates_are_valid_configs_with_reasons_and_baseline_choices():
    """Each candidate validates, has reasons, and the baseline orders are offered."""
    _, _, f = _features("lc_discovery_TIC_455790537_TESS_SPOC_sector_16")
    cands = tess.propose_candidates(f)
    assert {c.config.data.baseline_order for c in cands} == {0, 1}
    assert all(c.reasons for c in cands)
    assert all(
        c.config.data.exposure_days is not None for c in cands
    )  # 0.16 of the FWHM
    assert len({c.name for c in cands}) == len(cands)


def test_review_flags_odd_even_difference_as_possible_double_period():
    """Two unequal eclipse depths in alternate cycles ask for a human."""
    rng = np.random.default_rng(8)
    P = 0.5
    t = np.arange(58000.0, 58060.0, 10.0 / 1440.0)
    t = t + rng.uniform(-3.0, 3.0, len(t)) / 1440.0
    model = EBModel(1, (2,), False)
    base = dict(A1=0.3, A2=0.28, D1=0.04, G1=1.5, C1=0.0, H2=0.05)
    y = model(phase(t, 58000.1, P), base)
    cycle = np.floor((t - 58000.1) / P + 0.25).astype(int)
    y = y + np.where(cycle % 2 == 1, 0.04, 0.0) * np.exp(
        -0.5 * (((t - 58000.1) / P + 0.5) % 1 - 0.5) ** 2 / 0.03**2
    )
    y = y + rng.normal(0, 0.002, len(t))
    f = tess.extract_features(
        t,
        y,
        np.full(len(t), 0.002),
        P,
        2458000.6,
        dataclasses.replace(tess.FEATURES, n_bins=120),
    )
    ask, _ = tess.review_features(f)
    assert any("2P" in a for a in ask)


def test_xy_boo_profile_1_runs_away_and_profile_4_is_valid():
    """XY Boo, a contact star: no profile 1 solution is believable, profile 4 gives one.

    Until 2026-12-30 profile 1 with harmonics (2, 3), as in Eq. 18 of the paper, was chosen
    here, but the solver had only stopped early; the minimum has an eclipse of 2.1 mag.
    """
    p, t = _load("lc_discovery_TIC_347405567_TESS_SPOC_sector_50")
    data = (t, p["mag"], p["sig"], p["period"], p["epoch_jd"])
    features = tess.extract_features(*data)
    r = tess.select_model(*data, features=features)
    assert r.best is None and r.ask_human
    assert all(x.status.startswith("bound-active") for x in r.table)

    base = tess.propose_candidates(features)[0].config
    config = dataclasses.replace(
        base,
        model=dataclasses.replace(base.model, profile=4, harmonics=(2, 3)),
        data=dataclasses.replace(base.data, baseline_order=1),
    )
    r = tess.select_model(
        *data, features=features, candidates=[tess.Candidate("profile4", config, ("test",))]
    )
    assert r.table[0].status == "ok"
    assert r.output.solution.stats["rms_mag"] < 0.0033
    assert r.n_eff_measured and r.n_eff < len(t)
    json.dumps(r.to_dict())
    assert r.output.solution.config == r.best.config


def test_failed_candidates_are_recorded_and_block_a_confident_answer():
    """An unsupported candidate (profile 5) shows in the table and in the reasons."""
    p, t = _load("EK_Com_sector_49")
    f = tess.extract_features(t, p["mag"], p["sig"], p["period"], p["epoch_jd"])
    good = tess.propose_candidates(f)[:1]
    bad = tess.Candidate(
        "profile5",
        Config(ModelSpec(5, (2,), False), DataSetup(0, None)),
        ("test",),
    )
    r = tess.select_model(
        t,
        p["mag"],
        p["sig"],
        p["period"],
        p["epoch_jd"],
        features=f,
        candidates=good + [bad],
    )
    row = next(x for x in r.table if x.name == "profile5")
    assert row.status.startswith("ConfigError")
    assert r.ask_human and any("profile5" in x for x in r.reasons)


def test_v477_lyr_with_a_shallow_secondary_now_fits():
    """The staged pipeline starts from the local-continuum depth, so V477 Lyr is fitted."""
    p, t = _load("v477_Lyr_sector_26")
    g = initial_guess(t, p["mag"], p["period"])
    assert g["A2"] == pytest.approx(0.07, abs=0.03)


def test_two_component_twins_are_offered_only_when_asked():
    """``two_component_candidates`` adds a forced ``_2c`` twin of every candidate."""

    _, _, f = _features("EK_Com_sector_49")
    plain = tess.propose_candidates(f)
    assert not any(c.name.endswith("_2c") for c in plain)
    both = tess.propose_candidates(
        f, dataclasses.replace(tess.RULES, two_component_candidates=True)
    )
    assert len(both) == 2 * len(plain)
    twins = [c for c in both if c.name.endswith("_2c")]
    assert all(c.config.policy.force_two_component for c in twins)
    assert not any(c.config.policy.force_two_component for c in plain)
    assert len({c.name for c in both}) == len(both)


def test_tiered_search_runs_three_steps_reports_each_and_obeys_the_stop_rule():
    """Baseline, profile, harmonics: one report per step, the gains explain the stop."""
    p, t, f = _features("EK_Com_sector_49")
    seen = []
    result = tess.tiered_search(
        t,
        p["mag"],
        p["sig"],
        p["period"],
        p["epoch_jd"],
        features=f,
        profiles=(1, 2),
        start_profile=1,
        data_id="EK_Com_s49",
        on_step=lambda label, res, seconds: seen.append((label, res.best.name)),
    )
    labels = [step.label for step in result.steps]
    assert labels[:2] == ["1 baseline", "2 profile"]
    assert [label for label, _ in seen] == labels
    assert len(result.gains) == len(result.steps)
    assert result.final is result.steps[-1].result
    assert result.best.name == result.final.best.name
    assert result.final.output is not None
    assert result.best.config.policy.allow_two_component is True
    if result.stopped_early:
        assert labels == ["1 baseline", "2 profile"]
        assert all(g < tess.DELTA_BIC_DECISIVE for g in result.gains)
    else:
        assert labels == ["1 baseline", "2 profile", "3 harmonics"]


def test_start_profiles_follow_the_contact_flag_and_the_allowed_profiles():
    """Contact: 3, 4, 1. Otherwise: 1, 3. Only profiles that the search may use."""
    from types import SimpleNamespace

    from mikulasek_eb.selection import start_profiles

    contact = SimpleNamespace(variation=dict(contact_candidate=True))
    other = SimpleNamespace(variation=dict(contact_candidate=False))
    assert start_profiles(contact, (1, 2, 3, 4))[0] == (3, 4, 1)
    assert start_profiles(other, (1, 2, 3, 4))[0] == (1, 3)
    assert start_profiles(contact, (1, 2))[0] == (1,)
    assert start_profiles(other, (2, 4))[0] == (2,)


def _search(name, contact=None, **options):
    """Tiered search, if wanted with the contact flag set by hand."""
    p, t, f = _features(name)
    if contact is not None:
        f = dataclasses.replace(f, variation=dict(f.variation, contact_candidate=contact))
    return tess.tiered_search(
        t, p["mag"], p["sig"], p["period"], p["epoch_jd"], features=f, **options
    )


XY_BOO = "lc_discovery_TIC_347405567_TESS_SPOC_sector_50"


def test_automatic_start_rescues_xy_boo():
    """Contact star: start profile 3 fails, 4 works, and the result says so."""
    r = _search(XY_BOO, profiles=(1, 2, 3, 4))
    assert r.start_profile == 4
    assert [f["profile"] for f in r.failed_starts] == [3]
    assert "contact candidate" in r.start_reason and "3 gave no ok" in r.start_reason
    assert r.final.output.solution.stats["status"] == "ok"


def test_failed_starts_are_named_and_a_given_start_has_no_second_try():
    """With a wrong flag both starts are in the error; with a number only that one."""
    with pytest.raises(eb.NoValidSolution, match=r"(?s)p1_.*bound-active.*p3_.*bound-active"):
        _search(XY_BOO, contact=False, profiles=(1, 2, 3, 4))
    with pytest.raises(eb.NoValidSolution) as given:
        _search(XY_BOO, profiles=(1, 2, 3, 4), start_profile=3)
    assert "p3_" in str(given.value) and "p4_" not in str(given.value)


def test_make_candidate_names_the_profile_harmonics_and_baseline():
    """The name carries profile, harmonics, baseline order and the curvature flag."""
    _, _, f = _features("EK_Com_sector_49")
    base = tess.propose_candidates(f)[0]
    cand = tess.make_candidate(base, 2, (1, 2, 3), 1)
    assert cand.name == "p2_h123_b1"
    assert cand.config.policy.retry_bound_active is False
    assert cand.config.policy.allow_two_component is False
    assert cand.config.policy.force_two_component is False
    assert tess.make_candidate(base, 1, (2, 3), 0, keep_curvature=True).name == (
        "p1_h23_b0_C"
    )
