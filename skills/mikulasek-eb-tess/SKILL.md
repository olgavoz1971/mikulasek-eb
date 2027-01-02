---
name: mikulasek-eb-tess
description: Fit and select models for TESS eclipsing-binary light curves with the `mikulasek_eb_tess` adapter of the `mikulasek_eb` package. It reads a TESS VOTable through volightcurve, uses the SAP flux, applies the TESS exposure rule and the calibrated settings, cleans outliers, and runs the automatic selection and the O-C window scan. Use this whenever the user has a TESS light curve of an EB (SPOC, QLP or full-frame, 20 s to 30 min cadence). Read the skill `mikulasek-eb` first for the method itself. Do not use the calibrated settings for other surveys.
---

# TESS adapter of mikulasek_eb

The method (model, fit, timing, tuning rules) is in the skill `mikulasek-eb`. This skill covers only what is specific to TESS. The adapter is the package `mikulasek_eb_tess`. The core `mikulasek_eb` never imports it.

Worked examples that read the files shipped in `data/` are `examples/clean_folded.py`, `examples/clean_ek_com.py` and `examples/scan_windows.py`. The two cleaning scripts draw the flagged points and do not modify the file.

## 0. Install and scope

- The adapter needs `volightcurve` 0.2.0 or later, which is not on PyPI. From the clone run `pip install -r requirements.txt`, then `pip install ".[plot,tess]"`. Without `volightcurve` the adapter does not import; the core still does.
- Calibrated for TESS cadences of 2, 10 and 30 minutes, with TESS noise and systematics. These numbers are our own heuristics, set on the test stars (`docs/feature_spec.md`). They are not validated beyond that.
- For any other survey do not use this adapter's settings. Use `mikulasek_eb.selection` with settings that the user calibrates, as described in `mikulasek-eb`, section 7b.

## 1. Use the SAP flux

A SPOC file usually carries two fluxes. **SAP** (simple aperture photometry) is the one to fit. **PDCSAP** is the mission's own detrended product, and that detrending can change the eclipse shape. This is easy to miss, because both columns are real fluxes of the same star.

`load_tess_votable(path)` loads a file that has exactly one flux column, which is what the files in `data/` are. A file with both `sap_flux` and `pdcsap_flux` is refused. Name the SAP column:

```python
load_tess_votable(path, flux="sap_flux", flux_err="sap_flux_err")
```

The names must be columns that `volightcurve` reports as flux and flux error. The function does not choose SAP on its own.

## 2. Reading the data

`load_tess_votable` reads a light-curve VOTable with `volightcurve` and returns plain arrays and metadata (time as absolute JD, magnitudes, errors, the catalogue period and epoch).
- Time system, flux columns and photometric calibration are decided by `volightcurve`. Read its skill before changing anything about them. Do not re-implement the reading.
- Convert times for the engine with `mikulasek_eb.absolute_jd_to_mjd`.
- If the file lacks what the reader needs, the reader raises. Report it. Do not patch the data.

**Period and epoch are not guaranteed by the VOTable itself.** The VOTable standard does not require a `period` or `epoch` TABLE PARAM, and every call into this package needs both. A file fetched straight from an archive (rather than one of the test files under `data/`, which already carry them) can easily have neither. Resolve them in this order, and always tell the researcher which source you used:
1. **The researcher's own values**, if given in the request. Use them and say so ("period and epoch from the researcher").
2. **The VOTable's own PARAMs**, if the researcher gave none. `load_tess_votable` reads these for you; an empty or zero epoch means "not given".
3. **If both are still missing, ask the researcher — do not guess, and do not estimate a period from the data yourself unless they ask for that.** Explicitly suggest looking the star up in the AAVSO VSX index (`https://vsx.aavso.org`) as one way to find a period and epoch, the same way the `lc_discovery` skill does it for folding ("Period and epoch, for folding": look up the star with `scripts/vsx_resolve.py` if that package is available, or query `https://vsx.aavso.org/index.php?view=api.object&ident=<name>` yourself; the record's `period_days` and `epoch_jd` are what you need). If VSX has no period either, say so and wait for the researcher.
4. **Mind the time system of the epoch.** VSX documents its epoch as HJD; the light curve's own `epoch_jd`/`T0` must be in the same convention the package expects (absolute JD, matching the light curve's own TIMESYS once converted with `mikulasek_eb.absolute_jd_to_mjd`). Note the assumption explicitly when you convert, as `lc_discovery`'s skill does.
5. When you report the fit or the timings, state the period and epoch you used and where each came from, every time — not only on the first run.

## 3. The exposure rule

`tess_exposure_days(t)` returns the effective exposure from the median cadence: 0.8 of the cadence at every cadence except 20 s, where it is the full cadence. The 20 percent loss is the onboard cosmic-ray mitigation, a mission property for SPOC, QLP and full-frame light curves alike. An irregular cadence raises `ValueError`.
The searches always average the model over this exposure. If the cadence is irregular, give `exposure_days` yourself: otherwise the model is not averaged, and the reasons and a warning say so. Without the average a long cadence biases D wide, and sharp minima give wrong times also when exposure/FWHM is small. The `exptime` column of the file is not used, because VOTable has no standard for it.

## 4. Calibrated settings

`mikulasek_eb_tess.FEATURES` and `mikulasek_eb_tess.RULES` are in `src/mikulasek_eb_tess/rules.py`.
- Change one value with `dataclasses.replace(FEATURES, gap_days=0.3)`. Say in the report which value you changed and why.
- Do not edit `rules.py` to make one star work.

## 5. Selection functions

The wrappers fill in the TESS values when the settings argument is None:
- `extract_features`, `review_features`, `propose_candidates`, `select_model`.
- `extract_features(t_mjd, mag, sig, period_days, epoch_jd)` is the preliminary analysis. It fits nothing and returns `Features`. Run it first on every light curve and read `features.notes` and `review_features(features)`. What each group holds, and what a `None` means, is in section 7b of the `mikulasek-eb` skill.
- `tiered_search(..., features=, profiles=(1, 2, 3, 4))`: baseline, then profile, then harmonics. A decisive BIC difference is `DELTA_BIC_DECISIVE` = 10. Profile 1 as the start also tries profile 1 with the curvature kept free.
- The start profile is chosen from the features, and another one is tried if it gives no `ok` candidate. Report `result.start_profile`, `result.start_reason` and `result.failed_starts`. If the search still raises `NoValidSolution`, every start profile failed. The rules are in section 7b of the `mikulasek-eb` skill. The `RULES` numbers are not changed for this.
- Candidates that fail are recorded and block a confident answer. They are not replaced by a default model.

## 6. Cleaning, and the window for the timings

`flag_folded_outliers(t, mag, period_days)` compares each point with the median of its phase bin. The scatter of the bin is 1.4826 times the median absolute deviation. The defaults are 400 bins and 5 sigma, with at least 5 points in a bin. A bin with fewer points, or with no scatter, raises. The catalogue epoch is not used: the phase zero is the first time, and any zero gives the same bins. Load the file with `load_tess_votable` only. Do not import a private helper, and do not write a cleaned copy into `data/`. The original file stays as it is. Draw the fold and the time series with the flagged points marked, and write the figure under `examples/out/`, with `mikulasek_eb_tess.plotting.plot_folded_outliers(t_jd, mag, phase, flag, save_path, title=None) -> Path` (needs the `plot` extra). It takes exactly the three arrays `flag_folded_outliers` returns (plus `t_jd`/`mag`) and does not touch the light curve file. `examples/clean_folded.py` does this for `data/v477_Lyr_sector_26.vot` at the default 400 bins. `examples/clean_ek_com.py` does it for `data/EK_Com_sector_49.vot`: 400 bins raises there because phase bin 11 has 4 points, so that example uses 200 bins and 5 sigma (15 of 2651 points). With 100 bins the same file flags none. Use the stated number. Do not try a list of bin counts and keep the one that flags a convenient number.

A cut on the raw magnitude is a poor way to reject points that sit inside an eclipse: the eclipse is the faint part of the curve, so the cut takes the eclipse with the outliers. Prefer the residual from the folded bin, and look at the flagged points before accepting them. On a short or gapped light curve, pass a smaller `n_bins`.

**What happens to the flagged points.** Flagging only marks points; it does nothing by itself. **By default, remove the flagged points from the arrays before every step that follows** (`extract_features`, the fit, the timing), not only from the figure. State how many were removed and why, every time, even when the number is zero. Do not compute the flags, draw the picture, write a CSV of what would be removed, and then quietly keep fitting the unfiltered light curve: a cleaning step with no effect on the data is not cleaning, whatever figure it produced.

`read_sap_background(path)` reads the SPOC `sap_bkg` column and raises if it is absent. The files in `data/` do not have it. `flag_sap_background(t_jd, t_background, background, ratio=...)` flags points whose background is more than `ratio` times the median background of those points. There is no default ratio. The V1383 Tau light curves were cleaned at 10. A cut in units of the background scatter was tried and rejected: the quiet background is so stable that any multiple of its scatter removes ordinary points. The rule does not look at the magnitude, so a point on an eclipse wall stays unless the background itself is high.

**When a rule would remove a large share of the light curve, stop and ask instead of applying it either way.** As a rough guide, more than a few percent removed by one rule is no longer an obvious cleanup: report the count and the fraction, show the figure, and ask the researcher whether to apply it, rather than defaulting to either extreme (quietly keeping everything because you did not act on the flag, or quietly dropping it all because the default above is to remove flagged points). This applies to the background rule especially, since its ratio has no calibrated default and a bad choice of `ratio` can flag a large, arbitrary fraction of an otherwise ordinary light curve.

The default window comes from the profile descriptors, not from a scan (`mikulasek-eb` skill, section 6, "Default: the window from the profile descriptors"). `window_scan` is the optional, slower diagnostic described there ("Advanced: the `window_scan` diagnostic") that reports the O-C scatter at several half-widths; it is not how the half-width is chosen by default, and running it needs the researcher's agreement first. `window` is a half-width: the points fitted are those with `|phase - E| < window`. The function lives in `mikulasek_eb.tuning`, because it has no TESS number in it, and the adapter re-exports it. `wall_band` is re-exported with it. `examples/scan_windows.py` fits one candidate of `data/EK_Com_sector_49.vot` and runs the scan.

## 7. Order of work on a TESS light curve

1. Period and epoch (section 2 above), then the SAP flux, through `load_tess_votable` (section 1).
2. **Cleaning**: run `flag_folded_outliers`, and `flag_sap_background` when the file has `sap_bkg` — this is a default step, not a conditional one. Draw the folded light curve with the flagged points marked (section 6) and write down what was removed, every time, even when nothing is flagged. **Then actually remove the flagged points from the arrays** used in every step after this one, unless a rule's removal fraction is large enough to ask the researcher first (section 6). A figure of flagged points that the rest of the script never acts on is not this step done, only half of it. Do not skip the step because the staged fit has its own later outlier clip (Section 3.4/Stage D of `mikulasek-eb`'s workflow): that clip is a different, in-fit mechanism with no picture of its own, and it does not stand in for this step.
3. Features with `extract_features`, then `tiered_search` (the default path for a generic fit request; `mikulasek-eb` skill, section 2) rather than a hand-picked `select_model` candidate, unless the researcher names the profile/harmonics themselves.
4. Report the chosen name, its status, rms, the gains of the steps and whether the search stopped early. Time the minima only from a fit whose status is `ok`, using the default descriptor-based window (`mikulasek-eb` skill, section 6); reach for `window_scan` only as the optional, slower diagnostic described there, with the researcher's agreement.

The fits the tests run on the files in `data/` are examples: `fit_ek_com.py`, `fit_aa_and.py`, `fit_xy_boo.py`, `fit_v477_lyr.py`, `fit_av_del.py`, `fit_ar_aur.py`. Each writes `fit.png` and `trend.png` under `examples/out/`. `time_ek_com.py` times EK Com and writes the fit, the trend, the O-C, the folded half-width and one figure per timed eclipse. `fit_v477_lyr.py`, `fit_av_del.py` and `fit_ar_aur.py` also write the Table 1 comparison figure.

## 7b. Several sectors with different cadences

For one O–C point per sector (20 s to 30 min cadences mixed), follow `mikulasek-eb`, section 6, "One time per interval". Clean and run the features and the tiered search on every sector. Take the template from the best-sampled sector whose status is `ok`. Then call `mikulasek_eb.borrow.shift_per_interval` per sector, each with its own `DataSetup(exposure_days=tess_exposure_days(t)[0], ...)`. A 1800 s sector often has fewer than 2 points per FWHM: its own tiered search may end without an `ok` candidate, and per-eclipse timing is then not possible. The borrowed shift still is. Draw the features of every sector with `mikulasek_eb_tess.plotting.plot_features(..., style="paper")`.

## 8. TESS specifics of the core rules

- Baselines: one polynomial per orbit, split at gaps longer than about 0.5 d (`FEATURES.gap_days`). Order 0 or 1 for an already detrended light curve.
- A 10 to 30 minute cadence on a narrow eclipse gives few points per FWHM. Use the folded curve for the template and read `mikulasek-eb`, section 5.
- The 20 s cadence has no cosmic-ray mitigation, so the exposure is the whole cadence.

## 9. Do not

- use `FEATURES` or `RULES` for a non-TESS light curve;
- fit PDCSAP when SAP is in the file, without saying why;
- lower a threshold in `rules.py` to rescue one star;
- time or report a fit whose status is not `ok`;
- replace a failed candidate by a default model;
- read the VOTable with anything but `load_tess_votable` and `volightcurve`;
- write a cleaned light curve into `data/`, or modify the original file;
- import a private name (a function whose name starts with `_`) to build that file.
