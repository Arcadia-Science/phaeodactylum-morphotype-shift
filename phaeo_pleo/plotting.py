"""Shared figure helpers in the Arcadia style."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.figure import Figure

from phaeo_pleo import pubfig as pf


def setup_style() -> None:
    """Load Arcadia colors, fonts, and pub-figure print styles."""
    pf.setup(screen_dpi=72)


def save_figure(
    fig: Figure,
    path: Path,
    png_background: str = "white",
) -> list[Path]:
    """Save transparent SVG and PDF plus a 300 DPI PNG on a readable background."""
    out = pf.save(
        fig,
        path.with_suffix(""),
        background="transparent",
        png_background=png_background,
        formats=("svg", "pdf", "png"),
        png_dpi=300,
    )
    plt.close(fig)
    return out


def save_untemplated(path: Path) -> None:
    """Backwards-compatible wrapper saving the current figure via ``save_figure``."""
    save_figure(plt.gcf(), path)
