# Timing windows: one window per star, the cadence floor, and harmonic-dominated minima (2026-12-19)

Status: rules for the skill (section 6) plus a proposed, **not implemented** descriptor (section 4).
Found while timing LINEAR 23795703: TESS FFI sectors 14 and 21 (1800 s), 41 and 48 (600 s),
and 75 (200 s); P = 0.1141 d, so one cycle is about 9860 s. The minima are dominated by H2, an
ellipsoidal-like term of about 0.11 mag. Scripts and figures are in
`Shugarov/Tarasenkov/Alert/Mikulasek/review_claude/` (`s9_s75_half025.py`, `s10_window_descriptor.py`,
`s10b_info_window.py`).

## 1. One window per star, in phase units

Use one half-width in phase for each kind of minimum (primary, secondary) and every sector and
cadence of one star. Then the O-C points of all sectors are measured the same way, and a template
mismatch biases all of them alike instead of differently per sector. Choose the window once per
star, by a stated rule, and report it. Do not re-tune it per sector.

The choice balances three things:

- **Shape changes** (spots, a varying O'Connell term) favour a narrow window, so that less
  variable continuum enters.
- **A displaced secondary** favours a wider one. A narrow window centred on phase 0.5 can cut one
  wall. LINEAR 23795703 has a secondary displaced by +0.010 ± 0.006 cycle (S75) and up to +0.026
  (S14).
- **Low cadence** favours a wider one, up to the cadence floor (section 2).

## 2. The cadence floor

The number of points in one window is about 2 h P / cadence, with h the half-width in cycles. A
template shift with a linear baseline needs at least 4 points with 2 on each side, which is the
package floor; reliable work needs about 8.

| Cadence | Points per cycle | h = 0.104 | h = 0.25 |
|---|---|---|---|
| 200 s | 49 | ~10 | ~24 |
| 600 s | 16 | ~3 (below the floor) | ~8 |
| 1800 s | 5.5 | ~1 | ~3 |

Consequences:

- Below the floor, no window allows per-eclipse timing. Use one shift per sector instead
  (`borrow.shift_per_interval`). The first agent's run of LINEAR S41 at h = 0.098 rejected 176
  events.
- The window does not have to be chosen to rescue the low-cadence sectors. If they get only the
  sector shift, the per-eclipse window is set by the sectors that are timed per eclipse.

## 3. When the descriptor window fails: harmonic-dominated minima

The default window is `descriptors.window_half_widths` = 0.75 × W05. W05 is the width at 5 % depth
of the **eclipse function alone**: no harmonics, no O'Connell term. It was tested on two synthetic
detached stars only. When the low harmonics carry a large part of each minimum, the split of the
minimum between eclipse function and harmonics is poorly determined, and W05 describes that split,
not the minimum. In LINEAR 23795703:

| Template | Kind | W05 (eclipse function) | Eclipse depth / full minimum depth | Descriptor half-window |
|---|---|---|---|---|
| S41 | primary | 0.130 | 0.23 | 0.098 |
| S48 | secondary | 0.128 | 0.34 | 0.096 |
| S75 | secondary | 0.139 | 0.41 | 0.104 |
| S75 | primary | 0.358 | 0.66 | 0.268 (above the 0.25 cap) |

The observed minima are both about 0.41 cycle wide at 5 % depth (features of the folded data). In
S41 the fit even made the primary eclipse function shallower than the secondary.

**Measured effect on S75, at 200 s:** the secondary was timed at h = 0.104 and at h = 0.25.

| h | Events | Median sigma | O-C rms | std(z) |
|---|---|---|---|---|
| 0.104 | 184 | 132 s | 194 s | 1.55 (errors underestimated) |
| 0.25 | 187 | 87 s | 124 s | 1.19 |

The primary at h = 0.25 has median sigma 63 s, rms 79 s and std(z) 1.09.

## 4. Proposed descriptor: timing information kept by the window (not implemented)

**Definition.** For a template shift, the Fisher information from points spread uniformly in phase
is proportional to I(h) = ∫ r(φ)² dφ over the window |φ| < h. Here r is the derivative dF/dφ of
the **full** template (eclipses, harmonics and O'Connell; no exposure integration) after
projecting out a constant and a linear term over the window, as the per-eclipse fit does with its
baseline. I(h) can only grow with h. The ratio I(h) / I(0.25) is the fraction of the timing
information that a half-window h keeps. With the noise fixed, sigma ∝ 1/√(fraction).

**Check on real data.** The fraction predicted that h = 0.104 keeps 0.456 of the S75 secondary's
information. The predicted sigma ratio 0.104/0.25 is then 1/√0.456 = 1.48; the measured ratio of
median sigmas is 132/87 = 1.52.

**What the curves look like** (`review_claude/out/figures/window_information.png`; templates of
LINEAR and of the paper stars):

| Star | Kind | Descriptor half-window | Information kept | h at 90 % | h at 95 % |
|---|---|---|---|---|---|
| AR Aur (detached) | primary | 0.040 | 0.79 | 0.052 | 0.066 |
| AR Aur | secondary | 0.040 | 0.78 | 0.053 | 0.067 |
| AV Del | primary | 0.105 | 0.76 | 0.139 | 0.170 |
| AV Del | secondary | 0.104 | 0.62 | 0.196 | 0.223 |
| V477 Lyr (reflection) | primary | 0.053 | 0.74 | 0.073 | 0.089 |
| V477 Lyr | secondary | 0.062 | 0.72 | 0.187 | 0.227 |
| EK Com | primary | 0.185 | 0.70 | 0.227 | 0.238 |
| EK Com | secondary | 0.176 | 0.64 | 0.229 | 0.240 |
| LINEAR S41 | primary | 0.098 | 0.13 | 0.241 | 0.246 |
| LINEAR S41 | secondary | 0.107 | 0.39 | 0.238 | 0.244 |
| LINEAR S48 | secondary | 0.096 | 0.27 | 0.238 | 0.245 |
| LINEAR S75 | secondary | 0.104 | 0.46 | 0.232 | 0.242 |

For detached stars the curve flattens: the timing signal is in the eclipse walls, and the descriptor
window keeps 0.6–0.8 of it. The rest, from the continuum that fixes the baseline, is the price paid
for robustness against shape changes. For LINEAR the curve rises up to 0.25: the whole half-cycle
carries timing signal, and the descriptor window keeps only 0.13–0.46.

The information alone must not set the window. It always prefers the widest window, because it
assumes a perfect template, and it ignores robustness. Proposed use:

1. `window_half_widths` also returns the information fraction kept by each window, computed from the
   full template. The computation is cheap: one template on a grid, with no data.
2. If the fraction is below a threshold, proposed 0.5, the minimum is harmonic-dominated. The
   descriptor window then describes a model split, not the minimum. Warn, and recommend h at 90 %
   of the information, capped at 0.25. For LINEAR this gives 0.25 for both minima.
3. Above the threshold, keep the descriptor window. Detached stars are unchanged.
4. One window per star: the largest recommended half-width over the templates of the star, per kind.
   Check it against the cadence floor (section 2) for every sector that is to be timed per eclipse.

Open points:

- The threshold 0.5 rests on one real star against four paper stars; AV Del and EK Com secondaries
  sit at 0.62–0.64. Check it on synthetic stars with a known ellipsoidal amplitude.
- The S75 primary descriptor window (0.268) exceeds the 0.25 cap. That is a sign of the same thing:
  a minimum that fills the half-cycle.

## 5. LINEAR 23795703: decision

Half-width 0.25 for both minima. Per-eclipse timing is done only for S75 (200 s); the other sectors
get one shift per sector. Result at h = 0.25:

| Kind | Events | Weighted mean O-C | O-C rms |
|---|---|---|---|
| primary | 186 | 70 ± 6 s | 79 s |
| secondary | 187 | 101 ± 9 s | 124 s |

The secondary minus primary offset is 31 ± 11 s. With all events (`oc_diagnostics`), sigma_extra is
71 s and the primary-secondary correlation is -0.02.

For comparison, the sector shift is 97 s and `time_cycles` gives 95 s. The weighted mean of both
kinds of minima is 81 ± 5 s.
