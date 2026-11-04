"""Shared figure helpers in the Arcadia style."""

import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import arcadia_pycolor as apc
import matplotlib.pyplot as plt


def setup_style() -> None:
    fonts = Path("/tmp/arcadia-fonts")
    apc.mpl.setup(font_dirpath=str(fonts) if fonts.exists() else None)


def save_untemplated(path: Path, aliases: tuple[Path, ...] = ()) -> None:
    """Save PNG and SVG with the Arcadia print settings, and optionally copy to alias names."""
    path.parent.mkdir(parents=True, exist_ok=True)
    svg = path.with_suffix(".svg")
    plt.savefig(path, **apc.mpl.SAVEFIG_KWARGS_PRINT)
    plt.savefig(svg, **apc.mpl.SAVEFIG_KWARGS_PRINT)
    fixer = getattr(apc.mpl, "_fix_svg_fonts_for_illustrator", None)
    if fixer is not None:
        fixer(str(svg))
    plt.close()
    _flatten(path)
    for alias in aliases:
        alias.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, alias)
        shutil.copy2(svg, alias.with_suffix(".svg"))


def _flatten(png: Path) -> None:
    from PIL import Image

    image = Image.open(png).convert("RGBA")
    flat = Image.new("RGB", image.size, (255, 255, 255))
    flat.paste(image, mask=image.split()[-1])
    flat.save(png, dpi=(300, 300))
