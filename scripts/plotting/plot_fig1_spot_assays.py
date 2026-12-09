"""Figure 1: P. tricornutum spot assays across three media and colony chlorophyll intensity.

Panel A shows frozen pre-cropped 1000 x 850 px display thumbnails from
data/fig1_plate_photos.npz across the six-step tenfold serial dilution (1:1 to 1:100k)
for UTEX 646, CCMP 2560, CCAP 1055/1, and axenic CCAP 1055/18 on F/2, F/2 + 0.5%
proteose peptone + 0.1% yeast extract, and Marine Broth (1.5% agar). The full raw
RGB plate TIFFs (SPOT_ASSAY_RGB_TIFS) in BioImage Archive study S-BIAD4366 are
archived for visual reference only and are not quantified or re-cropped here.

Panel B is the background-subtracted mean Cy5 inside each 48-pixel spot ROI
(individual plate replicates overlaid behind mean ± SEM; n = 3 plates for F/2 and
Marine Broth, n = 2 for the supplemented medium because the third file is a second scan
of the first plate), quantified from the paired 16-bit Cy5 TIFFs by
scripts/02_quantify_spot_assays.py and read from data/spot_assay_cy5_quantification.csv
by default (or results/ when passed --from-results).
"""

from __future__ import annotations
import argparse
from pathlib import Path

import arcadia_pycolor as apc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from phaeo_pleo import pubfig as pf
from phaeo_pleo.config import DATA, FIGURES, RESULTS
from phaeo_pleo.plotting import save_figure, setup_style

STRAINS = ["UTEX 646", "CCMP 2560", "CCAP 1055/1", "CCAP 1055/18"]
DILUTIONS = ["1:1", "1:10", "1:100", "1:1k", "1:10k", "1:100k"]

STRAIN_COLORS = {
    "UTEX 646": str(apc.aegean),
    "CCMP 2560": str(apc.amber),
    "CCAP 1055/1": str(apc.seaweed),
    "CCAP 1055/18": str(apc.canary),
}
STRAIN_OUTLINES = {
    "UTEX 646": str(apc.aegean),
    "CCMP 2560": str(apc.umber),
    "CCAP 1055/1": str(apc.seaweed),
    "CCAP 1055/18": str(apc.umber),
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


def _strain_handle(strain: str) -> Line2D:
    return Line2D(
        [0],
        [0],
        marker=STRAIN_MARKERS[strain],
        color=STRAIN_OUTLINES[strain] if strain == "CCAP 1055/18" else STRAIN_COLORS[strain],
        markerfacecolor=STRAIN_COLORS[strain],
        markeredgecolor=STRAIN_OUTLINES[strain],
        markeredgewidth=0.9,
        lw=2.0,
        markersize=7.5,
        label=strain,
    )


def plot(spot_csv: Path = SPOT_CSV) -> None:
    if not spot_csv.exists():
        raise FileNotFoundError(
            f"Missing spot-assay table {spot_csv}. "
            "Run scripts/02_quantify_spot_assays.py or omit --from-results."
        )
    setup_style()
    photos = _ensure_plate_photos()
    df = pd.read_csv(spot_csv)

    fig_w_px = pf.ARTBOARD_PX["full_wide"]
    fig_h_px = 760
    fig = plt.figure(figsize=(fig_w_px * pf.PX, fig_h_px * pf.PX))

    left_margin = 0.215
    right_margin = 0.985
    total_w = right_margin - left_margin
    col_gap = 0.032
    col_w = (total_w - 2 * col_gap) / 3.0

    # --- Row A: 3 plate photographs (1000 x 850) ---
    photo_h = (col_w * fig_w_px * (850.0 / 1000.0)) / fig_h_px
    y_photo = 0.875 - photo_h

    plate_configs = [
        ("f2", "F/2\n(1.5% agar)"),
        ("fpy", "F/2 + 0.5% proteose peptone\n+ 0.1% yeast extract (1.5% agar)"),
        ("mb", "Marine Broth\n(1.5% agar)"),
    ]
    for c_idx, (key, facet_label) in enumerate(plate_configs):
        x0 = left_margin + c_idx * (col_w + col_gap)
        ax = fig.add_axes([x0, y_photo, col_w, photo_h])
        ax.imshow(photos[key], aspect="equal")
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_edgecolor(str(apc.charcoal))
            spine.set_linewidth(0.9)

        # Small-multiple column facet label (not a chart title)
        ax.text(
            0.5,
            1.04,
            facet_label,
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=15,
            fontweight="medium",
            color=str(apc.black),
        )

        if c_idx == 0:
            pf.panel_letter(ax, "A", dx=-195, dy=12)
            # Black strain labels + colored marker swatches aligned with the 4 spot rows
            row_fracs = [0.82, 0.60, 0.37, 0.15]
            for st, yf in zip(STRAINS, row_fracs, strict=True):
                ax.plot(
                    [-0.065],
                    [yf],
                    transform=ax.transAxes,
                    marker=STRAIN_MARKERS[st],
                    markersize=7.5,
                    markerfacecolor=STRAIN_COLORS[st],
                    markeredgecolor=STRAIN_OUTLINES[st],
                    markeredgewidth=0.9,
                    ls="none",
                    clip_on=False,
                )
                ax.text(
                    -0.125,
                    yf,
                    st,
                    transform=ax.transAxes,
                    ha="right",
                    va="center",
                    fontsize=15,
                    fontweight="regular",
                    color=str(apc.black),
                )

    # --- Row B: mean colony Cy5 across the dilution series ---
    y_mid = 0.195
    h_mid = 0.335
    media_list = ["F/2", "F/2 + peptone + yeast extract", "Marine Broth"]
    mid_axes = []
    for c_idx, med in enumerate(media_list):
        x0 = left_margin + c_idx * (col_w + col_gap)
        ax = fig.add_axes([x0, y_mid, col_w, h_mid], sharey=mid_axes[0] if mid_axes else None)
        mid_axes.append(ax)

        pf.ref_line(ax, 0.0, axis="y")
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
            col = STRAIN_COLORS[st]
            edge = STRAIN_OUTLINES[st]
            plate_line_col = str(apc.mustard) if st == "CCAP 1055/18" else col

            # Individual plate measurements behind the strain mean ± SEM trace
            for _plate_id, plate_row in piv.iterrows():
                plate_vals = plate_row.to_numpy()
                ax.plot(
                    xs,
                    plate_vals,
                    color=plate_line_col,
                    lw=0.95,
                    alpha=0.32,
                    zorder=1,
                )
                ax.plot(
                    xs,
                    plate_vals,
                    marker=STRAIN_MARKERS[st],
                    ls="none",
                    markersize=3.8,
                    markerfacecolor=col,
                    markeredgecolor=edge,
                    markeredgewidth=0.5,
                    alpha=0.50,
                    zorder=1.5,
                )

            # Darker partner outline under light yellow line so >3:1 contrast holds
            if st == "CCAP 1055/18":
                ax.plot(xs, means, color=edge, lw=3.1, zorder=2)
            ax.errorbar(
                xs,
                means,
                yerr=sems,
                fmt="-" + STRAIN_MARKERS[st],
                color=col,
                ecolor=edge,
                markerfacecolor=col,
                markeredgecolor=edge,
                markeredgewidth=0.9,
                markersize=6.5,
                lw=2.0,
                elinewidth=1.4,
                capsize=2.5,
                zorder=3,
                label=st,
            )

        ax.set_xticks(xs)
        ax.set_xticklabels(DILUTIONS, rotation=40, ha="right")
        ax.set_xlim(-0.35, 5.35)
        ax.set_ylim(-1.2, 26.0)
        ax.set_yticks([0, 5, 10, 15, 20, 25])
        if c_idx == 0:
            ax.set_ylabel("Mean colony Cy5 intensity\n(×10³ AU)", labelpad=8)
            pf.panel_letter(ax, "B", dx=-195, dy=10)

        apc.mpl.style_plot(ax, monospaced_axes="y", categorical_axes="x")
        if c_idx > 0:
            plt.setp(ax.get_yticklabels(), visible=False)

    # Shared x-axis title centered beneath Row B
    fig.text(
        left_margin + total_w / 2.0,
        0.088,
        "Spot dilution",
        ha="center",
        va="center",
        fontsize=15,
        fontweight="medium",
        color=str(apc.black),
    )

    # Frameless horizontal strain key at bottom
    leg = fig.legend(
        handles=[_strain_handle(st) for st in STRAINS],
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(left_margin + total_w / 2.0, 0.015),
        ncol=4,
        columnspacing=1.6,
        handletextpad=0.5,
    )
    apc.mpl.capitalize_legend_text(leg)

    save_figure(fig, OUT_PNG, png_background="white")
    print(f"wrote {OUT_PNG}, {OUT_PNG.with_suffix('.svg')}, and {OUT_PNG.with_suffix('.pdf')}")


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
