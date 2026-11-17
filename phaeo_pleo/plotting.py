"""Shared figure helpers in the Arcadia style."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import arcadia_pycolor as apc
import matplotlib.pyplot as plt


def setup_style() -> None:
    """Load Arcadia colors, fonts, and print styles."""
    apc.mpl.setup()
    if getattr(apc.mpl, "_is_arcadia_font_set_available", lambda: False)():
        plt.rcParams["mathtext.fontset"] = "custom"
        plt.rcParams["mathtext.rm"] = "Atkinson Hyperlegible Next"
        plt.rcParams["mathtext.it"] = "Atkinson Hyperlegible Next:italic"
        plt.rcParams["mathtext.bf"] = "Atkinson Hyperlegible Next:bold"
        plt.rcParams["mathtext.sf"] = "Atkinson Hyperlegible Next"
        plt.rcParams["mathtext.tt"] = "Atkinson Hyperlegible Mono"


def save_untemplated(path: Path) -> None:
    """Save 300 DPI PNG and editable SVG with the Arcadia print settings."""
    path.parent.mkdir(parents=True, exist_ok=True)
    svg = path.with_suffix(".svg")
    plt.savefig(path, **apc.mpl.SAVEFIG_KWARGS_PRINT)
    plt.savefig(svg, **apc.mpl.SAVEFIG_KWARGS_PRINT)
    fixer = getattr(apc.mpl, "_fix_svg_fonts_for_illustrator", None)
    if fixer is not None:
        fixer(str(svg))
    plt.close()
    _flatten(path)


def _flatten(png: Path) -> None:
    from PIL import Image

    image = Image.open(png).convert("RGBA")
    flat = Image.new("RGB", image.size, (255, 255, 255))
    flat.paste(image, mask=image.split()[-1])
    flat.save(png, dpi=(300, 300))
