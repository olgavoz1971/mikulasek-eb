"""Figure of the folded-outlier cleaning rule (requires matplotlib).

Wraps the drawing pattern of ``examples/clean_folded.py`` and
``examples/clean_ek_com.py`` as a public function, so an agent or a
researcher does not have to rebuild it by hand to show which points
``flag_folded_outliers`` removed.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

# Colour of a flagged point, matching examples/clean_folded.py.
FLAGGED_COLOUR = "#D55E00"


def plot_folded_outliers(
    t_jd: np.ndarray,
    mag: np.ndarray,
    phase: np.ndarray,
    flag: np.ndarray,
    save_path: str | Path,
    title: str | None = None,
) -> Path:
    """Draw the folded light curve and the time series with flagged points marked.

    One figure, two panels: the fold (phase from the first time, as
    ``flag_folded_outliers`` uses it) and the time series, both with the
    flagged points in a different colour. The original light curve is never
    touched by this function; it only draws the arrays it is given.

    Args:
        t_jd (ndarray): Absolute JD, as returned by ``load_tess_votable``.
        mag (ndarray): Magnitudes.
        phase (ndarray): Phase from the first time (cycles, 0 to 1), the
            second array returned by ``flag_folded_outliers``.
        flag (ndarray): Boolean, True for a flagged point, the first array
            returned by ``flag_folded_outliers``.
        save_path (str | Path): PNG file to write; parent directories are
            created if needed.
        title (str | None): Figure title. None uses a short default that
            states how many points were flagged, of how many.

    Returns:
        Path: The PNG file written.

    Raises:
        ImportError: If matplotlib is not installed (extra ``plot``).
    """
    import matplotlib.pyplot as plt

    t_jd, mag, phase, flag = (
        np.asarray(a) for a in (t_jd, mag, phase, flag)
    )
    flag = flag.astype(bool)
    save_path = Path(save_path)
    save_path.parent.mkdir(parents=True, exist_ok=True)

    if title is None:
        title = f"{int(flag.sum())} of {len(flag)} points flagged"

    kept = ~flag
    fig, axes = plt.subplots(2, 1, figsize=(10, 7))
    axes[0].plot(phase[kept], mag[kept], ".", ms=2, color="0.45", label="kept")
    axes[0].plot(
        phase[flag], mag[flag], ".", ms=4, color=FLAGGED_COLOUR, label="flagged"
    )
    axes[0].set_xlabel("Phase from the first time (cycles)")
    axes[0].set_xlim(0.0, 1.0)
    axes[1].plot(t_jd[kept], mag[kept], ".", ms=2, color="0.45", label="kept")
    axes[1].plot(
        t_jd[flag], mag[flag], ".", ms=4, color=FLAGGED_COLOUR, label="flagged"
    )
    axes[1].set_xlabel("Time (JD)")
    for ax in axes:
        ax.invert_yaxis()
        ax.set_ylabel("Magnitude")
        ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5))
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(save_path, dpi=120, bbox_inches="tight")
    plt.close(fig)
    return save_path


def plot_features(features, t_mjd, mag, *, title=None, save_path=None, style="paper"):
    """Folded light curve with the features drawn, with the calibrated TESS rules.

    Same as ``mikulasek_eb.selection.plotting.plot_features`` with ``rules=RULES``, so
    the O'Connell line says whether the term would be switched on.

    Args:
        features (Features): From ``mikulasek_eb_tess.extract_features``.
        t_mjd (ndarray): Times (MJD) used for the features.
        mag (ndarray): Magnitudes used for the features.
        title (str | None): Figure title.
        save_path (str | Path | None): File to write.
        style (str | PlotStyle): ``"paper"`` (default) or ``"slides"``.

    Returns:
        tuple: ``(fig, missing)`` as the core function returns them.
    """
    from mikulasek_eb.selection.plotting import plot_features as _plot

    from .rules import RULES

    return _plot(
        features, t_mjd, mag, rules=RULES, title=title, save_path=save_path, style=style
    )
