# Solver convergence and the M0 parameter (2026-12-19)

Status: design note with the researcher's decisions (section 4b). Not implemented beyond the covariance fix (section 2).
Found while reviewing the per-sector timing of LINEAR 23795703, TESS FFI sectors 14, 21, 41, 48 and 75.
Those sectors have 200, 600 and 1800 s cadences.

## 1. What the Levenberg-Marquardt solver does with M0

`fit_global` passes the parameter vector to `scipy.optimize.least_squares(method="lm")`, which is
MINPACK. Two parts of MINPACK depend on the absolute size of each parameter value:

- **Finite-difference step.** The step is about sqrt(eps) * |x| = 1.5e-8 * |x|.
- **Stop test (xtol).** The fit stops when the scaled step ||D dx|| is below xtol * ||D x||. Here D
  holds the column norms of the Jacobian, so the threshold grows with the size of the whole scaled
  vector.

M0 is an absolute MJD, about 6e4 d, while A, D, Gamma and H are of order 0.01 to 10.

| What the solver sees as M0 | Step of M0 | Stop test | Observed |
|---|---|---|---|
| absolute MJD, ~6e4 (current) | ~9e-4 d = 80 s | loose: M0 dominates ‖D x‖ | sigma(M0) up to 60x too large (fixed, section 2). The fit can stop early: EK Com rms 6.2 mmag here against 5.86 converged; S48 of LINEAR 23795703 M0 1.9 s (0.4 sigma) from the chi2 minimum |
| BTJD, ~3e3 | ~4 s | still loose, about 18x less | not tried; only a partial cure |
| offset from the start, ~1e-4 | ~1e-12 d, below the float resolution of the times (7e-12 d at MJD 6e4) | strict | the derivative is noise; S48 stopped 6 s from the minimum (delta chi2 = 2.4) |
| u = 1 + (M0 - M0_start) / S, u ~ 1 | sqrt(eps) * S, chosen (1e-5 cycle with S ~ 670 P) | strict | converges properly, but three regression tests fail (section 3) |
| t - integer MJD of the sector, M0 ~ 0.2-0.7 d (review workaround) | ~1 ms | moderate | correct minimum and sigma; works partly by luck |

Subtracting a larger constant from the times (BTJD instead of MJD) reduces the problem but does not
remove it. What matters is the size of M0 in units of its own relevant scale: the period, or sigma(M0).
The size in days is not the point.

## 2. What is fixed (covariance only)

After the solve, `fit_global` recomputes the M0 column of the Jacobian by a central difference with a
step of `M0_COV_STEP_CYCLES` = 1e-5 cycle, and builds the covariance from it. The solution itself is
unchanged. For S75, sigma(M0) is 3.34 s in every time origin, which agrees with the chi2 profile
(delta chi2 = 1). Before the fix it was 196 s in MJD.

## 3. Why a fully converging solver is not simply better

With u = 1 + (M0 - M0_start)/S the stop test becomes honest. Then:

- EK Com converges further (rms 6.2 to 5.86 mmag). The regression test pins 6.2 ± 0.31.
- The XY Boo h123 candidates and two synthetic 1800 s runaway curves
  (`results/n01/detached/..._1800_c1800.vot`) exceed the evaluation limit and raise
  `FitDidNotConverge`. Before, the loose test stopped them early and they were judged by the status
  rules. Some of these fits never converge in the strict sense: they drift along a degenerate valley.

The extra precision is not needed. On real data the statistical errors (for a sector, sigma(M0) of
a few seconds) and the systematics (template, method: 10 to 40 s on LINEAR 23795703) are far larger
than what the last iterations change. What is needed is an algorithm that is **stable, robust and
fast**. It should stop when further iterations cannot change any conclusion, not run for hours to
gain 1e-9.

## 4. Proposal: stop on a statistical criterion (to be decided)

Judge convergence on the scale of the result's own uncertainty, in the same spirit as the
delta BIC rule in the selection:

1. **Well-scaled variables.** Hand M0 to the solver as u = 1 + (M0 - M0_start)/S. Choose S so that
   the step is a fixed fraction of a cycle. Optionally scale every parameter by its expected
   uncertainty, so that a unit step means the same thing for all of them.
2. **Statistical stop.** Stop when the last iteration lowered chi2, after rescaling by rchi2, by less
   than `dchi2_stop`, for example 0.01 to 0.1. Every parameter has then moved by much less than 0.1
   sigma. In scipy this means `ftol = dchi2_stop / chi2` (relative decrease of the cost), set per fit
   from the starting chi2. `xtol` is then no longer the binding test.
3. **Bounded effort with an honest record.** Keep an evaluation budget, about the current default or
   a fixed wall time. A fit that reaches it while chi2 is still falling by more than `dchi2_stop` per
   iteration has not converged. Report it (a `FitDidNotConverge`, or a status that is not `ok`), never
   as a finished fit. A fit that reaches the budget while chi2 no longer changes is drifting in a flat
   valley. It is degenerate, and the existing status rules (`bound-active`, rank-deficient warning)
   should catch it.
4. **Regression values.** After the change, rerun the paper stars and the synthetic set. Update the
   pinned values (EK Com rms) where the fit improved and the status is `ok`. Check that every runaway
   curve still ends as not `ok`.

## 4b. Decisions (researcher, 2026-12-19). To implement later, not now

- `dchi2_stop = 0.1`. A fit stops when one iteration lowers chi2, after rescaling by rchi2, by less
  than 0.1.
- **Budget reached → a status that is not `ok`, not an exception.** A fit that reaches the evaluation
  budget returns its best solution so far, with a status that is not `ok`. Its reason says that the
  budget was reached, and gives the last chi2 decrease and the number of evaluations. It does not
  raise `FitDidNotConverge`. Such a fit is not timed and its parameters are not quoted, as with any
  status that is not `ok`.
- **A budget hit must not throw away a whole sector.** It disqualifies only that one fit:
  - in `select_model` / `tiered_search` it is one failed candidate. The comparison goes on with the
    others, and the report lists it with its reason;
  - if every candidate of a sector hits the budget, or ends not `ok` for any reason, the sector is
    still kept. Fall back to a fit with fewer free parameters: a borrowed template from another sector
    of the same star (`fit_borrowed` / `shift_per_interval` with only the amplitudes and M0 free).
    That fit has few parameters and converges quickly. Report which sector's template was used, and why;
  - in `shift_per_interval`, a chunk that hits the budget is left out of the empirical error and
    counted; it does not invalidate the interval;
  - in per-eclipse timing, an event that hits the budget is a rejected event with its reason, as
    `fit_failed` is now.
- After implementing: rerun the regression stars and the synthetic set. Update the pinned values where
  the fit improved and is `ok`, and check that every runaway curve still ends not `ok`.

Until this is implemented the solver keeps its current, loose behaviour. Until then the solver keeps its current, loose behaviour.
That behaviour is fast and stable but can stop up to about half a sigma from the minimum (S48: 1.9 s
against sigma = 4.5 s).

## 5. Practical advice until then

- For a timing that matters, fit on relative times, t minus an integer day near the data middle, as
  `review_claude/s2_one_per_sector.py` does for LINEAR 23795703. Alternatively, compare the result
  with a chi2 scan of M0.
- Differences of a few tenths of sigma between runs of the same data come from this stop test, not
  from the data.
