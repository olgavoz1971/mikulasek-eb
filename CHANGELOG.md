# Changelog

## 0.4.1 (2027-01-02)

### Added

- **Warning for a template from other data.** `time` and `time_cycles` keep the exposure of the template. They now
  warn if the timed data have another cadence than the data of the template: use `fit_borrowed` first. Synthetic
  example: a 120 s template on 1800 s data gave times with a scatter of 27 s, with `fit_borrowed` 5 s. No time is
  changed or removed.
- `ModelSolution.provenance["cadence_days"]`: cadence of the fitted data, None if it is irregular. For older solutions
  the stored exposure is compared with the cadence instead.

## 0.4.0 (2027-01-02)

### Changed results

- **The model is always averaged over the exposure when the exposure time is known.** Until 0.3.1
  `propose_candidates` did this only if the exposure was longer than 0.1 of the eclipse width. Sharp
  minima need it also below that limit: for a synthetic star with two nearly equal components (600 s) the rms
  error of the times falls from 4.5 to 2.3 s (primary) and from 6.0 to 3.8 s (secondary). Automatic fits
  change where the average was off, mainly 600 s, 120 s and 20 s data. Stored solutions keep their own setting.
- If the exposure time is unknown, the model is not averaged, as before, but the reasons of the
  candidate and a warning now say so.

### Removed

- `RuleSettings.exposure_over_fwhm_min`, also from the TESS rules. Code that builds its own `RuleSettings`
  must drop it. The measured feature `exposure_over_fwhm` stays. `exposure_days=None` in your own configuration
  still switches the average off.

## 0.3.1 (2027-01-01)

### Fixed

- **The secondary kept its rough starting shape.** `run_staged_fit` should fit one common shape for both
  eclipses until a separate secondary shape is accepted (step 4). Since 2026-10-30 it wrote the starting
  D2, G2 and C2 into the template and fitted only D1, G1 and C1. The secondary then had the width of the
  rough guess and Gamma = 1, and it stayed so if step 4 was refused. Now D2, G2 and C2 are absent until
  step 4 is accepted, and step 4 starts from the fitted common shape.
  **Repeat every stored fit without a separate secondary shape** (no `D2` in `errors`). Older solutions still load
  and give the same curve as before.
  Examples: XY Boo, profile 1, no longer ends with eclipses of 2.1 mag; the search now chooses profile 1 (3.04 mmag)
  instead of profile 4 (3.21). Contact curves with P = 0.12 d at 1800 s: 14 of 15 have a valid model, before 9.
- A solution may therefore have no `D2`, `G2`, `C2`: both eclipses then have the shape `D1`, `G1`, `C1`. Code that
  reads `p["D2"]` must use `p.get("D2", p["D1"])`.

## 0.3.0 (2027-01-01)

### Changed results

- **`time_cycles` rejects incomplete cycles.** A cycle with less than 95 percent of its phases
  observed is rejected as `incomplete_cycle`. Cut cycles passed before, and their times could be
  wrong by about 30 s with a quoted error of 4 s (synthetic detached star, P = 2.8 d, 120 s).
  Times of the accepted cycles are unchanged. New argument `min_coverage` (0.95; 0 gives the old
  behaviour) and new column `cycles["coverage"]`.
- **The solver no longer stops far from the minimum.** `fit_global` counts the times from one
  period before the starting M0, and stops when a step lowers chi2, divided by the reduced
  chi2, by less than 0.1 (`DCHI2_STOP`, decision of 2026-12-19). With M0 as an absolute MJD,
  the stop test was too loose. The returned M0 is still in MJD. Results can change, most for
  poorly determined fits: EK Com rms 6.2 to 5.86 mmag. A contact star can lose a profile 1
  solution that was only an early stop: XY Boo, whose real minimum is a run-away.
- **New acceptance rule of the second profile component.** The best solution is accepted if at
  least 3 of 6 fits, restarted from it with a changed shape, return to it
  (`extensions.confirm_two_component`, `FitPolicy.two_comp_min_returning_restarts`). Before, two
  of the 4 first starts had to agree, and good solutions were refused. A second component
  outside the limits of the `bound-active` status is refused and the single profile is kept;
  before, the whole fit became `bound-active`. The other checks are unchanged. A stored
  configuration without the new key keeps the older rule of the starts and its hash.
- **The exposure average is made in flux.** `EBModel` averaged magnitudes over `nsub` samples per
  exposure; a detector adds flux. Now the flux is integrated once on a phase grid
  (`exposure.suggest_grid`), which is also much faster. Fits with `exposure_days` change, mainly
  depth, D and Gamma, and should be repeated. Stored solutions with `nsub` load and are evaluated
  the older way, with a warning; `exposure_nsub` or `EBModel(nsub=...)` still selects it. A solution
  now stores `exposure = {"days", "average": "flux", "grid"}`. The default of `EBModel(nsub=...)`
  is None, and `exposure.suggest_nsub` is removed.
- **Outliers are flagged, not removed.** `time` removed minima with an error above 5 times the
  median or more than 4 sigma from a linear ephemeris, without any record. Now they are kept and
  have `outlier` True; a warning and the header of the ToM file name them. A real change of the
  period can look like an outlier. `TimingRecipe.clip_outliers` is False by default; True removes
  them and lists them in `rejected`. Stored recipes keep their own setting, and the hash of a new
  default configuration changes. `tom.clean_timings` is replaced by `tom.find_outliers`.
- **Limit of evaluations.** New `FitPolicy.max_evaluations`, default 2000; before, the limit was
  that of scipy, 100 n (n + 1) for n parameters. A fit that reaches it returns its best
  parameters with `success` False and a `stop_note`; before, it raised `FitDidNotConverge`.
  If the adopted fit of a light curve is such a fit, its status is not `ok`, with the reason.
  `None` gives the old limit. `select_model` repeats such a candidate with the trust-region
  solver when `retry_bound_active` is true. A stored configuration without this key is read as
  `None` and keeps its hash; the hash of a new default configuration changes.
- **Profiles 2 to 4 no longer fit the curvature C.** They have no C, but the staged fit freed
  C1 (and C2) for them, and rounding decided whether these dummy parameters stayed. Each one
  added ln(n_eff) to the BIC, together up to 20 for a 120 s TESS sector, which could change a
  close choice between models. Affected: the BIC, the number of parameters and the choice of
  fits with profiles 2 to 4. A fit of profile 1 whose error of C1 cannot be calculated now also
  drops C.

### Added

- **Incomplete eclipse windows are flagged.** `time` and `virtual_minima` return `coverage` (observed
  fraction of the window) and `window_complete` (at least 95 percent). `time` logs a warning that
  names the minima, the ToM file lists them in its header, and the eclipse pictures show the
  flag. Nothing is rejected and no time changes.
- **`tiered_search` chooses the start profile.** `start_profile` is now optional. Without it, the
  search starts with profile 3 for a contact candidate and with profile 1 otherwise. If step 1
  has no `ok` candidate it tries the next one (contact: 4, then 1; otherwise 3).
  `TieredResult.start_profile`, `start_reason` and `failed_starts` record it. A given number works
  as before, without a second try.

### Faster

- `select_model` and `tiered_search` do each identical global fit once (module `reuse`). About
  a third of the global fits of a tiered search repeated an earlier one. The results are the same.
- The baselines are removed with an orthonormal basis that is calculated once per fit, not with a
  new least-squares solution at every step. Residuals agree to rounding; fits
  that stop at a slightly different point changed times of minima by up to 0.12 s in the tests.
- `EBModel` keeps the terms (profiles, cosines) that did not change since the last call. A
  solver changes one parameter at a time, so searches are about twice as fast. The results are
  identical. One model object must not be shared between threads.
- New `fit_counts` in `SelectionResult` and `TieredResult`: global fits called, reused, and
  stopped at the limit.

### Changed

- `todo.md`, the development log, is no longer tracked in git; it stays a local file
  (listed in `.gitignore`). Released changes are recorded here.

### Fixed

- **volightcurve 0.2.0.** `mikulasek_eb_tess.io` read the flux calibration with
  `volc.photdms[...]`, which no longer exists. It now uses `VOLightCurve.calibration_of`.
  A flux column without a calibration raises `PhotCalError`; a column with several
  calibrations raises `ValueError`, and nothing is chosen silently. The `tess` extra
  asks for `volightcurve>=0.2.0`. `working_scripts/fix_qlp_zero_point_unit.py` was
  repaired the same way. New test: `tests/tess/test_io_calibration.py`.
- **Install.** `volightcurve` is not on PyPI, so `pip install ".[plot,tess]"` failed in a new
  environment. README, `AGENTS.md` and the TESS skill now run
  `pip install -r requirements.txt` first. `requirements.txt` no longer asks for the `[read]`
  extra, which volightcurve 0.2.0 does not have.

## 0.2.0 (2026-12-19)

Found while reviewing the per-sector O-C timing of LINEAR 23795703 (TESS FFI, 200, 600 and
1800 s cadences). Pull request #1.

### Changed results: recompute affected numbers

- **σ(M0) from `fit_global` was up to ~60 times too large** when M0 is an absolute MJD. The
  solver's finite-difference step is relative to |M0|, about 80 s on a TESS sector. The covariance
  now uses a central-difference M0 column with a step of 1e-5 cycle (`M0_COV_STEP_CYCLES`). The
  fitted solution is unchanged; only the errors change. Errors of fits with M0 free that were made
  with 0.1.0 should be recomputed: per-sector shifts, `fit_borrowed`, `time_cycles`.
- **`time_cycles`: `cycles["E"]` and the rejected events now count cycles from T0**, as `time`
  does. The old numbering, from the solution's M0, is kept as `E_m0`. Scripts that relied on the
  old `E` should use `E_m0`.

### Fixed

- Borrowed fits with a frozen shape: `fit_borrowed` with neither `shape` nor `widths` free calls
  `assess_fit(frozen_shape=True)`. Shape limits and the core point count are then warnings, not
  reasons. The depth bound, the core-miss test and the exposure-integral test still decide the
  status.

### Added

- `borrow.shift_per_interval`: one whole-template shift per interval (for example a TESS sector),
  with a formal error and an empirical error from about 1-day chunks.
- `plotstyle`: `PlotStyle`, `PAPER`, `SLIDES`, `get_style`. A `style=` argument
  (`"paper"` / `"slides"`) on `plot_global_fit` and `plot_instrumental_trend`. The default is now
  `"paper"`; `"slides"` reproduces the earlier 20 pt look.
- `plotting.plot_oc`: an O-C diagram with optional sector labels and a fitted ephemeris.
- `plotting.plot_binned_residuals`: binned residuals around both eclipses, with the
  egress - ingress asymmetry.
- `selection.plotting.plot_features`, moved from mikulasek_experiment. It draws the measured
  features and lists the missing ones instead of failing. The TESS wrapper is
  `mikulasek_eb_tess.plotting.plot_features`.

### Docs

- `docs/solver_convergence.md`: the LM stop test is loose when M0 is an absolute MJD. A statistical
  stop is decided but not implemented: `dchi2_stop = 0.1`; at the evaluation budget the fit gets a
  status that is not ok; a budget hit never discards a whole sector.
- `docs/timing_windows.md` and skill section 6: one timing window per star, in phase units, and the
  cadence floor. The descriptor window fails on harmonic-dominated minima. A proposed, not
  implemented, check of the timing information that a window keeps.
- Skill sections:
  - plot styles and the new figure functions;
  - one time per interval;
  - TESS sectors with different cadences.
- `references/api.md`, `AGENTS.md`, `todo.md` updated.

### Tests

- 15 new tests: `tests/core/test_review_fixes.py`, `tests/core/test_plot_styles.py` and
  `tests/tess/test_plot_features.py`. Full suite: 213 passed.

## 0.1.0

First version. No changelog was kept before 0.2.0; see the git history.
