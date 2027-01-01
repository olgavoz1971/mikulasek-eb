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


def test_xy_boo_has_reasonable_eclipses_with_profiles_1_and_4():
    """XY Boo, a contact star: both profiles give believable eclipses, profile 1 fits better.

    Until 0.3.0 the secondary kept its rough starting shape, and profile 1 ended with
    eclipses of 2.1 mag that the cosines cancelled.
    """
    p, t = _load("lc_discovery_TIC_347405567_TESS_SPOC_sector_50")
    data = (t, p["mag"], p["sig"], p["period"], p["epoch_jd"])
    features = tess.extract_features(*data)
    r = tess.select_model(*data, features=features)
    assert all(x.status == "ok" for x in r.table)
    for fit in r.fits.values():
        assert fit.solution.spec.profile == 1
        assert 0.05 < fit.solution.p["A1"] < 0.15 and 0.05 < fit.solution.p["A2"] < 0.15
    assert r.output.solution.stats["rms_mag"] < 0.00315
    assert r.n_eff_measured and r.n_eff < len(t)
    json.dumps(r.to_dict())
    assert r.output.solution.config == r.best.config

    base = tess.propose_candidates(features)[0].config
    config = dataclasses.replace(base, model=dataclasses.replace(base.model, profile=4))
    four = tess.select_model(
        *data, features=features, candidates=[tess.Candidate("profile4", config, ("test",))]
    )
    assert four.table[0].status == "ok"
    assert four.output.solution.stats["rms_mag"] < 0.0034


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


T19B = Path("/home/voz/projects/UPJS/EB_synthetic_lc/results/t19b/contact")


def _search_generated(name, **options):
    """Tiered search of a very short-period contact curve, treated as not in contact."""
    path = T19B / f"contact_overcontact_nooconnell_G5_T19b_{name}.vot"
    if not path.is_file():
        pytest.skip(f"{path} not available")
    p = load_tess_votable(path)
    data = (absolute_jd_to_mjd(p["t"]), p["mag"], p["sig"], p["period"], p["epoch_jd"])
    f = tess.extract_features(*data)
    f = dataclasses.replace(f, variation=dict(f.variation, contact_candidate=False))
    return tess.tiered_search(*data, features=f, **options)


def test_automatic_start_rescues_a_curve_whose_first_start_fails():
    """Start profile 1 fails, 3 works, and the result says so."""
    r = _search_generated("S3_E1800_r1_c1800", profiles=(1, 2, 3, 4))
    assert r.start_profile == 3
    assert [f["profile"] for f in r.failed_starts] == [1]
    assert "1 gave no ok" in r.start_reason
    assert r.final.output.solution.stats["status"] == "ok"


def test_failed_starts_are_named_and_a_given_start_has_no_second_try():
    """If both starts fail, both are in the error; with a number only that one."""
    with pytest.raises(eb.NoValidSolution, match=r"(?s)p1_.*bound-active.*p3_.*bound-active"):
        _search_generated("S1_E1800_r1_c1800", profiles=(1, 2, 3, 4))
    with pytest.raises(eb.NoValidSolution) as given:
        _search_generated("S3_E1800_r1_c1800", profiles=(1, 2, 3, 4), start_profile=1)
    assert "p1_" in str(given.value) and "p3_" not in str(given.value)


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
