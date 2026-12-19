"""Tests of the fixes from the LINEAR 23795703 review (Dec 2026).

* sigma(M0) of ``fit_global`` does not depend on the time origin, and the fit reaches
  the chi-square minimum with M0 an absolute MJD;
* ``time_cycles`` numbers cycles from T0, as ``time`` does;
* a borrowed fit with a frozen shape is not refused for shape limits it did not fit;
* ``borrow.shift_per_interval`` returns one time per interval with a calibrated error.
"""

from __future__ import annotations

import numpy as np
import pytest

import mikulasek_eb as eb
from mikulasek_eb.borrow import shift_per_interval
from mikulasek_eb.config import DataSetup, ModelSpec
from mikulasek_eb.errors import ConfigError
from mikulasek_eb.fitting import fit_global
from mikulasek_eb.helpers import absolute_jd_to_mjd, mjd_to_jd
from mikulasek_eb.model import EBModel, phase

TRUE = dict(A1=0.40, A2=0.20, D1=0.03, G1=1.5, C1=0.0, H2=0.02)
P = 0.9
T0_JD = 2458000.6
NOISE = 0.01


def _lightcurve(seed=1, start=58000.0, span=20.0, cadence_min=10.0, m0_shift=0.002,
                params=TRUE, exposure=None, nsub=1):
    """Synthetic light curve in MJD with the primary near T0 + m0_shift."""
    rng = np.random.default_rng(seed)
    t = np.arange(start, start + span, cadence_min / 1440.0)
    model = EBModel(1, (2,), False, exposure_days=exposure, nsub=nsub,
                    period_days=P if exposure else None)
    m0 = float(absolute_jd_to_mjd(T0_JD)) + m0_shift
    y = model(phase(t, m0, P), params) + rng.normal(0.0, NOISE, len(t))
    return t, y, np.full(len(t), NOISE), m0


def _reference(params=TRUE, m0=None, status="ok"):
    """Hand-built solution with the T0/P numbering of this module."""
    config = eb.Config(
        ModelSpec(profile=1, harmonics=(2,), ocon=False),
        DataSetup(baseline_order=0, gap_split_days=None),
    )
    m0 = float(absolute_jd_to_mjd(T0_JD)) if m0 is None else m0
    return eb.ModelSolution(
        config=config, params=dict(params), errors={},
        ephemeris=dict(M0=m0, P0=P, Pdot=0.0), stats=dict(status=status), exposure=None,
        provenance=dict(data_id="synthetic", epoch_jd=T0_JD, period_input_days=P,
                        package_version="test"),
    )


def test_m0_error_does_not_depend_on_time_origin():
    """Same data in absolute MJD and in days from 0: same M0, same sigma(M0)."""
    t, y, s, m0 = _lightcurve()
    model = EBModel(1, (2,), False)
    free = ["A1", "A2"]
    r_abs = fit_global(t, y, s, model, TRUE, free, dict(M0=m0 + 0.001, P0=P), ("M0",))
    off = 58000.0
    r_rel = fit_global(t - off, y, s, model, TRUE, free, dict(M0=m0 + 0.001 - off, P0=P), ("M0",))
    assert r_abs.ephem["M0"] == pytest.approx(r_rel.ephem["M0"] + off, abs=0.01 * r_rel.err["M0"])
    assert r_abs.err["M0"] == pytest.approx(r_rel.err["M0"], rel=0.01)
    # the error is the curvature of chi2: delta chi2 = 1 at one sigma (rescale off)
    r = fit_global(t, y, s, model, TRUE, free, dict(M0=m0, P0=P), ("M0",), rescale=False)
    chi = []
    for d in (-1.0, 0.0, 1.0):
        rr = fit_global(t, y, s, model, r.p, free, dict(M0=r.ephem["M0"] + d * r.err["M0"], P0=P), ())
        chi.append(rr.chi2)
    assert chi[0] - chi[1] == pytest.approx(1.0, abs=0.15)
    assert chi[2] - chi[1] == pytest.approx(1.0, abs=0.15)


def test_m0_reaches_the_minimum_from_a_start_seconds_away():
    """Start M0 ~100 s off: the fit converges to the same chi2 as from the truth."""
    t, y, s, m0 = _lightcurve(seed=2)
    model = EBModel(1, (2,), False)
    a = fit_global(t, y, s, model, TRUE, ["A1", "A2"], dict(M0=m0, P0=P), ("M0",))
    b = fit_global(t, y, s, model, TRUE, ["A1", "A2"], dict(M0=m0 + 100 / 86400, P0=P), ("M0",))
    assert b.chi2 == pytest.approx(a.chi2, abs=1e-3)
    assert b.ephem["M0"] == pytest.approx(a.ephem["M0"], abs=0.01 * a.err["M0"])


def test_time_cycles_numbers_cycles_from_t0():
    """cycles['E'] counts from T0 like ``time``; E_m0 keeps the M0 numbering."""
    t, y, s, m0 = _lightcurve(seed=3, span=4.0)
    far = m0 + 3000 * P  # solution M0 far from T0
    sol = _reference(m0=far)
    out = eb.time_cycles(t, y, s, sol)
    E = out.cycles["E"]
    assert len(E) > 0
    expect = np.round((out.cycles["T_primary"] - T0_JD) / P)
    np.testing.assert_array_equal(E, expect)
    np.testing.assert_array_equal(out.cycles["E_m0"], E - 3000)
    for item in out.rejected:
        assert item["E"] - item["E_m0"] == 3000


def test_borrowed_frozen_shape_is_not_refused_for_its_width():
    """A reference narrower than half the exposure: ok with a warning when only the
    amplitudes and M0 are fitted, not ok when the widths are fitted too."""
    # FWHM ~0.010 cycle < half the exposure (0.0116); shallow enough that the
    # smeared depth keeps A1 inside the depth limit (twice the data range)
    narrow = dict(TRUE, A1=0.2, A2=0.1, D1=0.004, H2=0.05)
    expo = 30.0 / 1440.0
    t, y, s, m0 = _lightcurve(seed=4, cadence_min=30.0, params=narrow, exposure=expo, nsub=41)
    ref = _reference(params=narrow)
    setup = DataSetup(baseline_order=0, gap_split_days=None, exposure_days=expo, exposure_nsub=41)
    frozen = eb.fit_borrowed(t, y, s, ref, setup, eb.ParameterPlan(("amplitudes", "zero_phase")))
    st = frozen.solution.stats
    assert st["status"] == "ok", st["status_reasons"]
    assert any("shape frozen" in w and "exposure" in w for w in st["status_warnings"])
    free = eb.fit_borrowed(t, y, s, ref, setup,
                           eb.ParameterPlan(("amplitudes", "widths", "zero_phase")))
    assert free.solution.stats["status"] != "ok"


def test_shift_per_interval_one_time_per_interval():
    """Two intervals with injected shifts: recovered within errors, error calibrated."""
    t1, y1, s1, m0 = _lightcurve(seed=5, start=58000.0, span=10.0, m0_shift=0.0010)
    t2, y2, s2, _ = _lightcurve(seed=6, start=58400.0, span=10.0, m0_shift=-0.0005)
    t, y, s = np.r_[t1, t2], np.r_[y1, y2], np.r_[s1, s2]
    ref = _reference()
    setup = DataSetup(baseline_order=0, gap_split_days=0.5)
    out = shift_per_interval(
        t, y, s, ref, setup,
        intervals={"a": (58000.0, 58010.0), "b": (58400.0, 58410.0)},
    )
    assert [o.label for o in out] == ["a", "b"]
    for o, truth in zip(out, (0.0010, -0.0005)):
        assert o.status == "ok"
        assert o.oc_days == pytest.approx(truth, abs=5 * o.sigma_days)
        assert o.T_jd == pytest.approx(T0_JD + o.E * P + o.oc_days, abs=1e-9)
        assert o.n_chunks >= 5
        # white noise: empirical and formal errors agree within a factor 2
        assert 0.5 < o.sigma_emp_days / o.sigma_days < 2.0
        assert o.row()["oc_s"] == pytest.approx(o.oc_days * 86400.0)


def test_shift_per_interval_refuses_bad_input():
    """No zero_phase in the plan, or a reference that is not ok, raises."""
    t, y, s, _ = _lightcurve(seed=7, span=3.0)
    setup = DataSetup(baseline_order=0, gap_split_days=None)
    with pytest.raises(ConfigError):
        shift_per_interval(t, y, s, _reference(), setup, plan=eb.ParameterPlan(("amplitudes",)))
    with pytest.raises(ConfigError):
        shift_per_interval(t, y, s, _reference(status="bound-active"), setup)


def test_mjd_helpers_round_trip():
    """Sanity: the JD/MJD helpers used above are inverse."""
    assert float(mjd_to_jd(absolute_jd_to_mjd(T0_JD))) == pytest.approx(T0_JD, abs=1e-9)
