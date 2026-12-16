"""Shared figure helpers in the Arcadia style."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.figure import Figure

from phaeo_pleo import pubfig as pf


def setup_style(font_dirpath: str | None = None) -> None:
    """Load Arcadia colors, fonts, and pub-figure print styles."""
    pf.setup(screen_dpi=72, font_dirpath=font_dirpath)


def save_figure(
    fig: Figure,
    path: Path,
    png_background: str = "white",
) -> list[Path]:
    """Save transparent SVG and PDF plus a 300 DPI PNG on a readable background."""
    stem = path.with_suffix("") if path.suffix.lower() in {".png", ".svg", ".pdf"} else path
    out = pf.save(
        fig,
        stem,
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
