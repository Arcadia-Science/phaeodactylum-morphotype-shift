"""Supplemental figure: Day-8 Cy5 plate scans with quantification ROIs overlaid.

Shows the 8 quantified replicate plates used for colony Cy5: F/2 (3 plates),
F/2 + peptone + yeast extract (2 plates), and Marine Broth (3 plates). All 8
panels share a single identical brightness and contrast stretch (vmin, vmax).

Reads the raw Cy5 TIFFs from data/raw/ (or the directory passed on the command
line / via PHAEO_TIFF_DIR).
"""

from __future__ import annotations
import argparse
import os
from pathlib import Path

import arcadia_pycolor as apc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile
from matplotlib.patches import Circle

from phaeo_pleo import pubfig as pf
from phaeo_pleo.config import DATA, FIGURES, RAW, RESULTS, resolve_raw_path
from phaeo_pleo.plotting import save_figure, setup_style

SPOT_CSV = DATA / "spot_assay_cy5_quantification.csv"
RESULTS_SPOT_CSV = RESULTS / "spot_assay_cy5_quantification.csv"
OUT_PNG = FIGURES / "supp1_spot_rois.png"

ROI_RADIUS_PX = 48
VMIN_AU = 100.0
VMAX_AU = 35000.0

LAYOUT = [
    (
        "F/2",
        "F/2",
        [
            ("f2429p1cy5.tif", 1),
            ("f2429p2cy5.tif", 2),
            ("f2429pcy5.tif", 3),
        ],
    ),
    (
        "F/2 + peptone + YE",
        "F/2 + peptone + yeast extract",
        [
            ("fpy429p1cy5.tif", 1),
            ("fpy429p2cy5.tif", 2),
        ],
    ),
    (
        "Marine Broth",
        "Marine Broth",
        [
            ("mb429p1cy5.tif", 1),
            ("mb429p2cy5.tif", 2),
            ("mb429p3cy5.tif", 3),
        ],
    ),
]


def _load_cy5(path: Path) -> np.ndarray:
    image = tifffile.imread(path)
    if image.ndim == 3:
        image = image[..., 0]
    return image.astype(np.float32)


def _centers_from_csv(df: pd.DataFrame, medium: str, plate: int) -> np.ndarray:
    sub = df[(df.medium == medium) & (df.plate == plate)]
    sub = sub.sort_values(["strain", "dilution_step"])
    return sub[["roi_center_y", "roi_center_x"]].to_numpy(dtype=float)


def plot(tiff_dir: Path, spot_csv: Path = SPOT_CSV) -> None:
    if not spot_csv.exists():
        raise FileNotFoundError(
            f"Missing spot-assay table {spot_csv}. "
            "Run scripts/02_quantify_spot_assays.py or omit --from-results."
        )
    setup_style()
    df = pd.read_csv(spot_csv)

    fig_w_px = pf.ARTBOARD_PX["full_wide"]
    fig_h_px = 980
    fig = plt.figure(figsize=(fig_w_px * pf.PX, fig_h_px * pf.PX))

    left_x = 0.08
    right_x = 0.98
    total_w = right_x - left_x
    col_gap = 0.032
    col_w = (total_w - 2 * col_gap) / 3.0

    row_h = 0.250
    row_ys = [0.680, 0.365, 0.050]
    row_letters = ("A", "B", "C")

    for r, (short_label, medium, plates) in enumerate(LAYOUT):
        n_cols = len(plates)
        row_span = n_cols * col_w + (n_cols - 1) * col_gap
        start_x = left_x + (total_w - row_span) / 2.0
        y0 = row_ys[r]
        for c, (tiff_name, plate) in enumerate(plates):
            x0 = start_x + c * (col_w + col_gap)
            ax = fig.add_axes([x0, y0, col_w, row_h])
            tif_path = resolve_raw_path(tiff_name, tiff_dir)
            if not tif_path.exists():
                raise FileNotFoundError(
                    f"Missing Cy5 plate scan {tiff_name} in {tiff_dir}. "
                    "Download the BioImage Archive spot_assay_plates_azure600 files into "
                    "data/raw/ or pass the folder path to "
                    "scripts/plotting/plot_supp1_spot_rois.py."
                )
            image = _load_cy5(tif_path)
            ax.imshow(
                image,
                cmap="gray",
                vmin=VMIN_AU,
                vmax=VMAX_AU,
                origin="upper",
            )
            centers = _centers_from_csv(df, medium, plate)
            for y, x in centers:
                ax.add_patch(
                    Circle(
                        (x, y),
                        ROI_RADIUS_PX,
                        fill=False,
                        edgecolor=str(apc.canary),
                        linewidth=0.75,
                    )
                )
            ax.text(
                0.5,
                1.03,
                f"{short_label}, plate {plate}",
                transform=ax.transAxes,
                ha="center",
                va="bottom",
                fontsize=15,
                fontweight="medium",
                color=str(apc.black),
            )
            if c == 0:
                pf.panel_letter(ax, row_letters[r], dx=-52, dy=4)
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(False)

    fig.text(
        0.5,
        0.012,
        f"48-pixel radius ROIs; shared display range {int(VMIN_AU):,}–{int(VMAX_AU):,} AU",
        ha="center",
        va="bottom",
        **pf.ANNOTATION,
    )
    save_figure(fig, OUT_PNG, png_background="white")
    print(f"wrote {OUT_PNG}, {OUT_PNG.with_suffix('.svg')}, and {OUT_PNG.with_suffix('.pdf')}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "tiff_dir",
        nargs="?",
        default=Path(os.environ.get("PHAEO_TIFF_DIR", RAW)),
        type=Path,
        help="Folder containing the eight Azure 600 Cy5 TIFFs (default: data/raw/)",
    )
    parser.add_argument(
        "--from-results",
        action="store_true",
        help="Read recomputed spot-assay table from results/ instead of data/",
    )
    args = parser.parse_args()
    plot(args.tiff_dir, RESULTS_SPOT_CSV if args.from_results else SPOT_CSV)


if __name__ == "__main__":
    main()
