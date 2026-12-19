"""Figure styles shared by the plotting functions: one for papers, one for slides.

Every public plotting function that takes ``style`` accepts ``"paper"`` (the default),
``"slides"`` or a ``PlotStyle``. ``paper`` is sized for a journal column or page
(9 pt text); ``slides`` has large text and thick lines for a projected slide and
reproduces the 20 pt look that ``plot_global_fit`` had before styles existed.
"""

from __future__ import annotations

from dataclasses import dataclass

from .errors import ConfigError


@dataclass(frozen=True)
class PlotStyle:
    """Sizes of one figure version.

    Attributes:
        name (str): Label, for example ``paper`` or ``slides``.
        font (float): Axis labels, tick labels and annotations (points).
        title_font (float): Titles (points).
        legend_font (float): Legends (points).
        size_scale (float): Multiplier of each function's base figure size.
        marker_scale (float): Multiplier of each function's base marker size.
        line_scale (float): Multiplier of each function's base line width.
        dpi (int): Resolution of saved raster files.
    """

    name: str
    font: float
    title_font: float
    legend_font: float
    size_scale: float
    marker_scale: float
    line_scale: float
    dpi: int = 200

    def rc(self) -> dict:
        """Matplotlib rc parameters for ``plt.rc_context``.

        Returns:
            dict: Font sizes and the save resolution.
        """
        return {
            "font.size": self.font,
            "axes.labelsize": self.font,
            "axes.titlesize": self.title_font,
            "figure.titlesize": self.title_font,
            "legend.fontsize": self.legend_font,
            "xtick.labelsize": self.font,
            "ytick.labelsize": self.font,
            "savefig.dpi": self.dpi,
        }

    def figsize(self, width: float, height: float) -> tuple[float, float]:
        """Figure size scaled for this style.

        Args:
            width (float): Base width (inches).
            height (float): Base height (inches).

        Returns:
            tuple: Scaled (width, height).
        """
        return (width * self.size_scale, height * self.size_scale)


PAPER = PlotStyle(
    name="paper",
    font=9.0,
    title_font=10.0,
    legend_font=8.0,
    size_scale=0.5,
    marker_scale=0.6,
    line_scale=0.7,
    dpi=300,
)
SLIDES = PlotStyle(
    name="slides",
    font=20.0,
    title_font=22.0,
    legend_font=18.0,
    size_scale=1.0,
    marker_scale=1.0,
    line_scale=1.0,
    dpi=150,
)
STYLES = {"paper": PAPER, "slides": SLIDES}


def get_style(style: str | PlotStyle) -> PlotStyle:
    """Resolve a style name or object.

    Args:
        style (str | PlotStyle): ``"paper"``, ``"slides"`` or a ``PlotStyle``.

    Returns:
        PlotStyle: The style.

    Raises:
        ConfigError: If the name is unknown.
    """
    if isinstance(style, PlotStyle):
        return style
    try:
        return STYLES[style]
    except KeyError:
        raise ConfigError(f"Unknown plot style {style!r}; use {sorted(STYLES)} or a PlotStyle.")
