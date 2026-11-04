"""Shared figure helpers in the Arcadia style."""

import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import arcadia_pycolor as apc
import matplotlib.pyplot as plt


FONTS_DIR = Path(__file__).resolve().parent / "fonts"


def setup_style() -> None:
    """Load Arcadia colors, Atkinson Hyperlegible Next/Mono fonts, and print styles."""
    import matplotlib.font_manager as font_manager

    font_dirs = [FONTS_DIR, Path.home() / "Library" / "Fonts", Path("/tmp/arcadia-fonts")]
    chosen_dir = next((d for d in font_dirs if d.is_dir() and any(d.glob("Atkinson*.ttf"))), None)
    apc.mpl.setup(font_dirpath=str(chosen_dir) if chosen_dir is not None else None)
    if chosen_dir is not None:
        for ttf in sorted(chosen_dir.glob("Atkinson*.ttf")):
            font_manager.fontManager.addfont(str(ttf))
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Atkinson Hyperlegible Next"]
    plt.rcParams["font.monospace"] = ["Atkinson Hyperlegible Mono"]
    plt.rcParams["mathtext.fontset"] = "custom"
    plt.rcParams["mathtext.rm"] = "Atkinson Hyperlegible Next"
    plt.rcParams["mathtext.it"] = "Atkinson Hyperlegible Next:italic"
    plt.rcParams["mathtext.bf"] = "Atkinson Hyperlegible Next:bold"
    plt.rcParams["mathtext.sf"] = "Atkinson Hyperlegible Next"
    plt.rcParams["mathtext.tt"] = "Atkinson Hyperlegible Mono"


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
