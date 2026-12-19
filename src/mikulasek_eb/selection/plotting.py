"""Folded light curve with the measured features drawn on it (requires matplotlib).

Moved from ``mikulasek_experiment/examples/features_figure.py`` (the paper figure of
Section 3.2) so that it can be called without that repository. Every number drawn
comes from the ``Features`` record. The record has no folded curve: the bin medians
drawn as dots are rebinned here for display only, with the bins of the features.

A feature that was not measured is not drawn and is listed, with its note, in a box
on the figure. Nothing is replaced by a default.
"""

from __future__ import annotations

import logging
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from ..plotstyle import PlotStyle, get_style
from .candidates import RuleSettings
from .features import Features

logger = logging.getLogger(__name__)

PHASE_MIN, PHASE_MAX = -0.25, 0.75
COLOUR_POINTS = "0.75"
COLOUR_BINS = "black"
COLOUR_LEVEL = "tab:blue"
COLOUR_CONTINUUM = "tab:green"
COLOUR_DEPTH = "tab:red"
COLOUR_WIDTH = "tab:purple"
COLOUR_WINDOW = "tab:orange"
COLOUR_HARMONICS = "tab:green"
COLOUR_MAXIMA = "magenta"
COLOUR_MAXIMA_TEXT = "darkmagenta"


def _display_phase(phase) -> np.ndarray:
    """Wrap a phase into ``[PHASE_MIN, PHASE_MIN + 1)``."""
    return (np.asarray(phase, float) - PHASE_MIN) % 1.0 + PHASE_MIN


def _rebinned_fold(t_mjd, mag, features: Features):
    """Median fold in the bins of the features (display only).

    Returns:
        tuple: Phase of every point, bin centres, bin medians (NaN when empty).
    """
    n_bins = int(features.sampling["n_bins"])
    min_points = int(features.settings["min_points_per_bin"])
    period = float(features.provenance["period_days"])
    phase = ((np.asarray(t_mjd, float) - features.geometry["m0_mjd"]) / period) % 1.0
    index = np.minimum((phase * n_bins).astype(int), n_bins - 1)
    medians = np.full(n_bins, np.nan)
    for k in range(n_bins):
        values = mag[index == k]
        if values.size >= min_points:
            medians[k] = np.median(values)
    return phase, (np.arange(n_bins) + 0.5) / n_bins, medians


def _window_halves(features: Features):
    """Half-widths of the two eclipse windows and the secondary centre, or None.

    These are the windows of ``extract_features``: ``window_margin`` times the contact
    half-width when contacts were found, otherwise times half the 5 percent width.
    """
    var, g, st = features.variation, features.geometry, features.settings
    offset = g.get("secondary_offset")
    if var.get("edge_width1") is None or var.get("edge_width2") is None or offset is None:
        return None
    half1 = st["window_margin"] * var["edge_width1"] / 2.0
    half2 = st["window_margin"] * var["edge_width2"] / 2.0
    contacts = var.get("contacts")
    if contacts is not None:
        for name in ("primary", "secondary"):
            c = contacts.get(name) or {}
            if c.get("flag") != "fallback_5pct" and c.get("half") is not None:
                if name == "primary":
                    half1 = st["window_margin"] * c["half"]
                else:
                    half2 = st["window_margin"] * c["half"]
    return half1, half2, 0.5 + offset["value"]


def plot_features(
    features: Features,
    t_mjd,
    mag,
    *,
    rules: RuleSettings | None = None,
    title: str | None = None,
    save_path: str | Path | None = None,
    style: str | PlotStyle = "paper",
):
    """Draw the folded light curve with the measured features on it.

    Drawn when measured: the reference level, the local continua, the depths A1 and A2,
    the widths W90, W50, W10 of the primary, the eclipse windows and the part outside
    them used for the harmonics, and the two maxima compared for the O'Connell effect.

    Args:
        features (Features): From ``extract_features`` of the same light curve.
        t_mjd (ndarray): Times (MJD) used for the features.
        mag (ndarray): Magnitudes used for the features.
        rules (RuleSettings | None): With rules, the O'Connell line says whether the
            term would be on (``rules.ocon_sigma``). Without, only the significance is
            given. For TESS, ``mikulasek_eb_tess.plotting.plot_features`` passes the
            calibrated rules.
        title (str | None): Figure title.
        save_path (str | Path | None): PNG or PDF to write.
        style (str | PlotStyle): ``"paper"`` (default), ``"slides"`` or a ``PlotStyle``.
            The paper version adds a box with the main numbers.

    Returns:
        tuple: ``(fig, missing)``; ``missing`` lists the features not drawn, each as
        ``"<name>: <note>"``.
    """
    st = get_style(style)
    mag = np.asarray(mag, float)
    g, sh, var, sett = features.geometry, features.shape, features.variation, features.settings
    notes = {n.split(":", 1)[0]: n for n in features.notes}
    missing = []

    def need(value, name):
        if value is None:
            missing.append(notes.get(name, f"{name}: not measured"))
        return value

    ms, lw = st.marker_scale, st.line_scale
    level = g["level_mag"]
    a1, a2 = need(g.get("A1"), "A1"), need(g.get("A2"), "A2")
    bottom1 = level + g["A1_global"] if g.get("A1_global") is not None else None
    bottom2 = level + g["A2_global"] if g.get("A2_global") is not None else None
    cont1 = bottom1 - a1 if (bottom1 is not None and a1 is not None) else None
    cont2 = bottom2 - a2 if (bottom2 is not None and a2 is not None) else None
    fwhm = need(g.get("fwhm1"), "fwhm1")
    bottom_ratio = need(sh.get("bottom_ratio"), "bottom_ratio")
    wing_ratio = need(sh.get("wing_ratio"), "wing_ratio")
    windows = _window_halves(features)
    if windows is None:
        for name in ("edge_width1", "edge_width2"):
            need(var.get(name), name)
        offset = g.get("secondary_offset")
        centre2 = 0.5 + (offset["value"] if offset else 0.0)
    else:
        centre2 = windows[2]

    phase, centres, medians = _rebinned_fold(t_mjd, mag, features)
    with plt.rc_context(st.rc()):
        fig, ax = plt.subplots(figsize=st.figsize(20, 12))
        ax.scatter(
            _display_phase(phase), mag, s=6 * ms**2, color=COLOUR_POINTS, alpha=0.5,
            rasterized=True, label="points",
        )
        ax.plot(
            _display_phase(centres), medians, ".", color=COLOUR_BINS, ms=8 * ms,
            label="bin medians (display only)",
        )
        if windows is not None:
            half1, half2, _ = windows
            spans = sorted(
                (c + s - h, c + s + h)
                for c, h in ((0.0, half1), (centre2, half2))
                for s in (-1, 0, 1)
            )
            for lo, hi in spans:
                ax.axvspan(lo, hi, color=COLOUR_WINDOW, alpha=0.15, lw=0)
            ax.axvspan(0, 0, color=COLOUR_WINDOW, alpha=0.15, lw=0, label="eclipse windows")
            edge = PHASE_MIN
            for lo, hi in spans:
                if hi <= PHASE_MIN or lo >= PHASE_MAX:
                    continue
                if lo > edge:
                    ax.axvspan(edge, lo, color=COLOUR_HARMONICS, alpha=0.10, lw=0)
                edge = max(edge, hi)
            if edge < PHASE_MAX:
                ax.axvspan(edge, PHASE_MAX, color=COLOUR_HARMONICS, alpha=0.10, lw=0)
            ax.axvspan(0, 0, color=COLOUR_HARMONICS, alpha=0.10, lw=0, label="used for harmonics")

        ax.axhline(level, color=COLOUR_LEVEL, lw=3 * lw, label="reference level")
        first = True
        for centre, cont in ((0.0, cont1), (centre2, cont2)):
            if cont is None:
                continue
            for sign in (-1.0, 1.0):
                ax.hlines(
                    cont, centre + sign * sett["local_inner"], centre + sign * sett["local_outer"],
                    color=COLOUR_CONTINUUM, lw=6 * lw,
                    label="local continuum" if first else None,
                )
                first = False

        diff = var.get("maxima_difference")
        signif = var.get("maxima_significance")
        if diff is not None and signif is not None:
            half_d = 0.5 * diff["value"]
            hw = sett["reference_halfwidth"]
            for k, (phase0, y) in enumerate(((0.25, level + half_d), (-0.25, level - half_d))):
                ax.hlines(
                    y, phase0 - hw, phase0 + hw, color=COLOUR_MAXIMA, lw=6 * lw, zorder=5,
                    label="maxima compared (O'Connell)" if k == 0 else None,
                )
            text = f"maxima differ by {1e3 * abs(diff['value']):.1f} mmag ({signif:.1f} sigma)"
            if rules is not None:
                text += f": O'Connell term {'on' if signif > rules.ocon_sigma else 'off'}"
            ax.text(
                0.5, 0.98, text, transform=ax.transAxes, color=COLOUR_MAXIMA_TEXT,
                ha="center", va="top",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=2.0),
            )
        else:
            need(diff, "maxima_difference")

        for centre, top, low, name in ((0.0, cont1, bottom1, "A1"), (centre2, cont2, bottom2, "A2")):
            if top is None or low is None:
                continue
            ax.annotate(
                "", xy=(centre - 0.015, low), xytext=(centre - 0.015, top),
                arrowprops=dict(arrowstyle="<->", color=COLOUR_DEPTH, lw=3.5 * lw),
            )
            ax.text(
                centre - 0.02, 0.5 * (top + low), f"{name} = {abs(low - top):.3f} mag",
                color=COLOUR_DEPTH, ha="right", va="center",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1.5),
            )

        if fwhm is not None and a1 is not None and cont1 is not None:
            first = True
            for q, ratio in ((0.9, bottom_ratio), (0.5, 1.0), (0.1, wing_ratio)):
                if ratio is None:
                    continue
                width = ratio * fwhm
                y = cont1 + q * a1
                ax.hlines(
                    y, -width / 2, width / 2, color=COLOUR_WIDTH, lw=5 * lw,
                    label="widths W90, W50, W10" if first else None,
                )
                ax.text(
                    width / 2 + 0.005, y, f"W{int(q * 100)} = {width:.3f}", color=COLOUR_WIDTH,
                    va="center", bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1.5),
                )
                first = False

        ax.set_xlim(PHASE_MIN, PHASE_MAX)
        ref = a1 if a1 is not None else float(np.nanmax(medians) - np.nanmin(medians))
        tops = [v for v in (cont1, cont2) if v is not None] + [float(np.nanmin(medians))]
        lows = [v for v in (bottom1, bottom2) if v is not None] + [float(np.nanmax(medians))]
        ax.set_ylim(max(lows) + 0.15 * ref, min(tops) - 0.12 * ref)
        ax.set_xlabel("Phase")
        ax.set_ylabel("Magnitude")
        if st.name == "paper":
            sampling = features.sampling

            def fmt(v, f):
                return "n/a" if v is None else format(v, f)

            box = (
                f"A2/A1 = {fmt(g.get('depth_ratio'), '.2f')}\n"
                f"FWHM = {fmt(fwhm, '.3f')} cycles\n"
                f"bottom ratio = {fmt(bottom_ratio, '.2f')}, wing ratio = {fmt(wing_ratio, '.2f')}\n"
                f"eclipse coverage = {fmt(var.get('eclipse_coverage'), '.2f')}\n"
                f"windows: {var['window_source']['primary']} / {var['window_source']['secondary']}\n"
                f"contact-like: {var.get('contact_candidate')}\n"
                f"{sampling['n_points']} points, cadence {sampling['cadence_s']:.0f} s"
            )
            ax.text(
                0.99, 0.03, box, transform=ax.transAxes, ha="right", va="bottom",
                bbox=dict(boxstyle="round", facecolor="white", edgecolor="0.7"),
            )
        if missing:
            ax.text(
                0.01, 0.03, "not measured, not drawn:\n" + "\n".join(missing),
                transform=ax.transAxes, ha="left", va="bottom", fontsize=0.8 * st.font,
                color="0.25", wrap=True,
                bbox=dict(boxstyle="round", facecolor="lightyellow", edgecolor="0.7"),
            )
        if title:
            ax.set_title(title)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=4, frameon=False)
        fig.tight_layout()
        if save_path is not None:
            Path(save_path).parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(save_path, dpi=st.dpi)
            logger.info("wrote %s", save_path)
    return fig, missing
