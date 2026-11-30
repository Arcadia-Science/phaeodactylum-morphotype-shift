"""Figure 1: P. tricornutum spot assays across three media and colony chlorophyll intensity.

Panel A shows frozen pre-cropped 1000 x 850 px display thumbnails from
data/fig1_plate_photos.npz across the six-step tenfold serial dilution (1:1 to 1:100k)
for UTEX 646, CCMP 2560, CCAP 1055/1, and axenic CCAP 1055/18 on F/2, F/2 + 0.5%
proteose peptone + 0.1% yeast extract, and Marine Broth (1.5% agar). The full raw
RGB plate TIFFs (SPOT_ASSAY_RGB_TIFS) in BioImage Archive study S-BIAD4366 are
archived for visual reference only and are not quantified or re-cropped here.

Panel B is the background-subtracted mean Cy5 inside each 48-pixel spot ROI
(mean ± SEM; n = 3 plates for F/2 and Marine Broth, n = 2 for the supplemented
medium because the third file is a second scan of the first plate), quantified from
the paired 16-bit Cy5 TIFFs by scripts/02_quantify_spot_assays.py and read from
data/spot_assay_cy5_quantification.csv by default (or results/ when passed
--from-results).
"""

from __future__ import annotations
import argparse
from pathlib import Path

import arcadia_pycolor as apc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from phaeo_pleo.config import DATA, FIGURES, RESULTS
from phaeo_pleo.plotting import save_untemplated, setup_style

STRAINS = ["UTEX 646", "CCMP 2560", "CCAP 1055/1", "CCAP 1055/18"]
DILUTIONS = ["1:1", "1:10", "1:100", "1:1k", "1:10k", "1:100k"]

STRAIN_COLORS = {
    "UTEX 646": "#5088c5",
    "CCMP 2560": "#f28360",
    "CCAP 1055/1": "#3b9886",
    "CCAP 1055/18": "#f7b846",
}
STRAIN_MARKERS = {
    "UTEX 646": "o",
    "CCMP 2560": "s",
    "CCAP 1055/1": "^",
    "CCAP 1055/18": "v",
}

PLATES_NPZ = DATA / "fig1_plate_photos.npz"
SPOT_CSV = DATA / "spot_assay_cy5_quantification.csv"
RESULTS_SPOT_CSV = RESULTS / "spot_assay_cy5_quantification.csv"
OUT_PNG = FIGURES / "fig1_spot_assays.png"


def _ensure_plate_photos() -> dict[str, np.ndarray]:
    if not PLATES_NPZ.exists():
        raise FileNotFoundError(
            f"Missing committed plate photo cache: {PLATES_NPZ}. "
            "Ensure data/fig1_plate_photos.npz is present in the repository."
        )
    return dict(np.load(PLATES_NPZ))


def plot(spot_csv: Path = SPOT_CSV) -> None:
    if not spot_csv.exists():
        raise FileNotFoundError(
            f"Missing spot-assay table {spot_csv}. "
            "Run scripts/02_quantify_spot_assays.py or omit --from-results."
        )
    setup_style()
    photos = _ensure_plate_photos()
    df = pd.read_csv(spot_csv)

    fig_w = 11.2
    fig_h = 7.05
    fig = plt.figure(figsize=(fig_w, fig_h))

    left_margin = 0.145
    right_margin = 0.982
    total_w = right_margin - left_margin
    col_gap = 0.040
    col_w = (total_w - 2 * col_gap) / 3.0

    # --- Row A: 3 plate photographs (1000 x 850) ---
    photo_h = (col_w * fig_w * (850.0 / 1000.0)) / fig_h
    y_photo = 0.90 - photo_h

    plate_configs = [
        ("f2", "F/2\n(1.5% agar)"),
        ("fpy", "F/2 + 0.5% proteose peptone\n+ 0.1% yeast extract (1.5% agar)"),
        ("mb", "Marine Broth\n(1.5% agar)"),
    ]
    for c_idx, (key, title) in enumerate(plate_configs):
        x0 = left_margin + c_idx * (col_w + col_gap)
        ax = fig.add_axes([x0, y_photo, col_w, photo_h])
        ax.imshow(photos[key], aspect="auto")
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_edgecolor("0.30")
            spine.set_linewidth(1.1)
        ax.set_title(title, fontsize=11, fontweight="bold", pad=6)
        if c_idx == 0:
            ax.text(
                -0.38,
                1.06,
                "A",
                transform=ax.transAxes,
                fontsize=14,
                fontweight="bold",
                va="bottom",
                ha="left",
            )
            # Strain labels aligned with the 4 rows of spots on the plate photo
            row_fracs = [0.82, 0.60, 0.37, 0.15]
            for st, yf in zip(STRAINS, row_fracs, strict=True):
                ax.text(
                    -0.05,
                    yf,
                    st,
                    transform=ax.transAxes,
                    ha="right",
                    va="center",
                    fontsize=10.5,
                    fontweight="bold",
                    color=STRAIN_COLORS[st],
                )

    # --- Row B: mean colony Cy5 across the dilution series ---
    y_mid = 0.115
    h_mid = 0.355
    media_list = ["F/2", "F/2 + peptone + yeast extract", "Marine Broth"]
    mid_axes = []
    for c_idx, med in enumerate(media_list):
        x0 = left_margin + c_idx * (col_w + col_gap)
        ax = fig.add_axes([x0, y_mid, col_w, h_mid], sharey=mid_axes[0] if mid_axes else None)
        if c_idx > 0:
            plt.setp(ax.get_yticklabels(), visible=False)
        mid_axes.append(ax)

        sub = df[df.medium == med]
        xs = np.arange(len(DILUTIONS))
        for st in STRAINS:
            st_sub = sub[sub.strain == st]
            piv = (
                st_sub.pivot(index="plate", columns="dilution", values="cy5_mean_bgsub_au")[
                    DILUTIONS
                ]
                / 1000.0
            )
            means = piv.mean(axis=0).to_numpy()
            sems = piv.sem(axis=0).to_numpy()
            ax.errorbar(
                xs,
                means,
                yerr=sems,
                fmt="-" + STRAIN_MARKERS[st],
                color=STRAIN_COLORS[st],
                markersize=5.5,
                lw=1.6,
                capsize=2.5,
                label=st,
            )
        ax.set_xticks(xs)
        ax.set_xticklabels(DILUTIONS, rotation=35, ha="right", fontsize=9.5)
        ax.set_xlim(-0.35, 5.35)
        ax.set_ylim(-1.0, 26.0)
        ax.set_yticks([0, 5, 10, 15, 20, 25])
        ax.set_title(
            "F/2" if c_idx == 0 else ("+ peptone/YE" if c_idx == 1 else "Marine Broth"),
            fontsize=11,
            fontweight="bold",
            pad=5,
        )
        if c_idx == 0:
            ax.set_ylabel(
                "Mean colony Cy5 intensity\n(\u00d710\u00b3 AU)",
                fontsize=10.5,
                labelpad=8,
            )
            ax.text(
                -0.38,
                1.05,
                "B",
                transform=ax.transAxes,
                fontsize=14,
                fontweight="bold",
                va="bottom",
                ha="left",
            )
        apc.mpl.style_plot(ax, monospaced_axes="y", categorical_axes="x")
        if c_idx > 0:
            plt.setp(ax.get_yticklabels(), visible=False)

    # Strain legend under the curves
    fig.legend(
        handles=[
            Line2D(
                [0],
                [0],
                marker=STRAIN_MARKERS[st],
                color=STRAIN_COLORS[st],
                lw=1.6,
                markersize=6,
                label=st,
            )
            for st in STRAINS
        ],
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.54, 0.004),
        ncol=4,
        fontsize=10,
    )

    save_untemplated(OUT_PNG)
    print(f"wrote {OUT_PNG} and {OUT_PNG.with_suffix('.svg')}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--from-results",
        action="store_true",
        help="Read recomputed spot-assay table from results/ instead of data/",
    )
    args = parser.parse_args()
    plot(RESULTS_SPOT_CSV if args.from_results else SPOT_CSV)


if __name__ == "__main__":
    main()
