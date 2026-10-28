"""Figure 1: P. tricornutum spot assays across three media and colony chlorophyll intensity.

Panel A shows the representative true-color RGB plate photographs across the six-step
tenfold serial dilution (1:1 to 1:100k) for UTEX 646, CCMP 2560, CCAP 1055/1, and axenic
CCAP 1055/18 on F/2, F/2 + 0.5% proteose peptone + 0.1% yeast extract, and Marine Broth
(1.5% agar).

Panel B shows the Day-8 relative colony chlorophyll dilution curves (normalized within each
medium to that panel's brightest spot = 1.00, mean ± SD across n = 3 replicate plates).

Panel C shows the unnormalized mean colony chlorophyll autofluorescence (16-bit Cy5 intensity,
×10^3 AU, background-subtracted) across the triplicate plates (n = 3 plates per medium) from
the Azure 600 Cy5 scans, both across the 6 dilution steps (left three subplots) and summarized
for the undiluted 1:1 colonies across media with two-sided t-test p-values comparing F/2 against
F/2 + peptone + yeast extract (right subplot).
"""

from pathlib import Path
import shutil

import arcadia_pycolor as apc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from PIL import Image
from scipy.stats import ttest_ind

from phaeo_pleo.config import DATA, FIGURES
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

# Day-8 relative dilution curves and error bars decoded from phaeoFig.ai
DAY8_REL_MEANS = {
    "F/2": {
        "UTEX 646": [0.9729, 0.7979, 0.3094, 0.0594, 0.0260, 0.0115],
        "CCMP 2560": [0.9271, 0.5375, 0.2042, 0.0542, 0.0292, 0.0104],
        "CCAP 1055/1": [1.0000, 0.6396, 0.2323, 0.0510, 0.0208, 0.0229],
        "CCAP 1055/18": [0.8500, 0.5958, 0.4031, 0.0740, 0.0344, 0.0240],
    },
    "F/2 + peptone + yeast extract": {
        "UTEX 646": [0.5792, 0.1323, 0.0250, 0.0250, 0.0135, 0.0104],
        "CCMP 2560": [0.8917, 0.1875, 0.0458, 0.0198, 0.0135, 0.0104],
        "CCAP 1055/1": [1.0000, 0.4781, 0.0500, 0.0208, 0.0135, 0.0115],
        "CCAP 1055/18": [0.7448, 0.6615, 0.1177, 0.0281, 0.0135, 0.0135],
    },
}
DAY8_REL_SEMS = {
    "F/2": {
        "UTEX 646": [0.0521, 0.0531, 0.0344, 0.0, 0.0, 0.0],
        "CCMP 2560": [0.0, 0.0292, 0.0458, 0.0, 0.0, 0.0],
        "CCAP 1055/1": [0.0, 0.1167, 0.0, 0.0, 0.0, 0.0],
        "CCAP 1055/18": [0.2292, 0.1271, 0.0, 0.0, 0.0, 0.0],
    },
    "F/2 + peptone + yeast extract": {
        "UTEX 646": [0.0469, 0.0302, 0.0, 0.0, 0.0, 0.0],
        "CCMP 2560": [0.1885, 0.0448, 0.0, 0.0, 0.0, 0.0],
        "CCAP 1055/1": [0.0646, 0.0625, 0.0, 0.0, 0.0, 0.0],
        "CCAP 1055/18": [0.0417, 0.0, 0.0, 0.0, 0.0, 0.0],
    },
}

PLATES_NPZ = DATA / "fig1_plate_photos.npz"
SPOT_CSV = DATA / "spot_assay_cy5_quantification.csv"
OUT_PNG = FIGURES / "fig1_spotassay.png"


def _ensure_plate_photos() -> dict[str, np.ndarray]:
    if PLATES_NPZ.exists():
        return dict(np.load(PLATES_NPZ))
    im0 = np.array(Image.open("/tmp/phaeoFig_Im0.png"))
    im1 = np.array(Image.open("/tmp/phaeoFig_Im1.png"))
    im2 = np.array(Image.open("/tmp/phaeoFig_Im2.png"))
    np.savez_compressed(PLATES_NPZ, f2=im0, fpy=im1, mb=im2)
    return {"f2": im0, "fpy": im1, "mb": im2}


def plot() -> None:
    setup_style()
    photos = _ensure_plate_photos()
    df = pd.read_csv(SPOT_CSV)

    fig_w = 11.4
    fig_h = 10.6
    fig = plt.figure(figsize=(fig_w, fig_h))

    left_margin = 0.125
    right_margin = 0.980
    total_w = right_margin - left_margin
    col_gap = 0.038
    col_w = (total_w - 2 * col_gap) / 3.0

    # --- Row A: 3 Plate Photographs (1000 x 850 aspect ratio) ---
    photo_h = (col_w * fig_w * (850.0 / 1000.0)) / fig_h
    y_photo = 0.720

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

    # --- Row B: Unnormalized Mean Colony Cy5 Intensity across Dilutions (3 media columns) ---
    y_mid = 0.395
    h_mid = 0.245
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
        ax.tick_params(axis="y", labelsize=10)
        ax.set_title(
            "F/2" if c_idx == 0 else ("+ peptone/YE" if c_idx == 1 else "Marine Broth"),
            fontsize=11,
            fontweight="bold",
            pad=5,
        )
        apc.mpl.style_plot(ax, monospaced_axes="y", categorical_axes="x")
        if c_idx == 0:
            ax.set_ylabel(
                "Mean colony Cy5 intensity\n(\u00d710\u00b3 AU, unnormalized)",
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

    # --- Row C: Day-8 Relative Intensity (Cols 0 & 1) + Direct Media Comparison at 1:1 (Col 2) ---
    y_bot = 0.075
    h_bot = 0.245
    rel_axes = []
    for c_idx, med in enumerate(["F/2", "F/2 + peptone + yeast extract"]):
        x0 = left_margin + c_idx * (col_w + col_gap)
        ax = fig.add_axes([x0, y_bot, col_w, h_bot], sharey=rel_axes[0] if rel_axes else None)
        if c_idx > 0:
            plt.setp(ax.get_yticklabels(), visible=False)
        rel_axes.append(ax)

        xs = np.arange(len(DILUTIONS))
        for st in STRAINS:
            means = np.array(DAY8_REL_MEANS[med][st])
            sems = np.array(DAY8_REL_SEMS[med][st])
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
        ax.set_ylim(-0.04, 1.28)
        ax.set_yticks([0.0, 0.25, 0.50, 0.75, 1.00, 1.25])
        ax.tick_params(axis="y", labelsize=10)
        ax.set_title(
            "F/2 (normalized to panel max)"
            if c_idx == 0
            else "+ peptone/YE (normalized to panel max)",
            fontsize=10.5,
            fontweight="bold",
            pad=5,
        )
        apc.mpl.style_plot(ax, monospaced_axes="y", categorical_axes="x")
        if c_idx == 0:
            ax.set_ylabel(
                "Colony Cy5 relative intensity\n(normalized within medium)",
                fontsize=10.5,
                labelpad=8,
            )
            ax.text(
                -0.38,
                1.05,
                "C",
                transform=ax.transAxes,
                fontsize=14,
                fontweight="bold",
                va="bottom",
                ha="left",
            )

    # Col 2 of Row C: Direct grouped comparison of 1:1 undiluted colony mean Cy5 across F/2, + peptone/YE, and Marine Broth
    x_comp = left_margin + 2 * (col_w + col_gap) + 0.020
    ax_comp = fig.add_axes([x_comp, y_bot, col_w - 0.020, h_bot])
    sub1 = df[df.dilution == "1:1"]
    x_base = np.arange(len(STRAINS))
    bar_w = 0.25
    med_colors = {
        "F/2": str(apc.aegean),
        "F/2 + peptone + yeast extract": str(apc.amber),
        "Marine Broth": "0.55",
    }
    med_short = {
        "F/2": "F/2",
        "F/2 + peptone + yeast extract": "+ peptone/YE",
        "Marine Broth": "Marine Broth",
    }
    rng = np.random.default_rng(4)
    for m_idx, med in enumerate(media_list):
        offset = (m_idx - 1) * bar_w
        means = []
        sds = []
        for s_idx, st in enumerate(STRAINS):
            vals = (
                sub1[(sub1.medium == med) & (sub1.strain == st)]["cy5_mean_bgsub_au"].to_numpy()
                / 1000.0
            )
            means.append(vals.mean())
            sds.append(vals.std(ddof=1))
            jitter = rng.uniform(-0.04, 0.04, len(vals))
            ax_comp.scatter(
                np.full(len(vals), x_base[s_idx] + offset) + jitter,
                vals,
                s=18,
                color=med_colors[med],
                edgecolors="white",
                linewidths=0.4,
                zorder=4,
            )
        ax_comp.bar(
            x_base + offset,
            means,
            width=bar_w * 0.88,
            yerr=sds,
            capsize=2.2,
            color=med_colors[med],
            alpha=0.55,
            edgecolor=med_colors[med],
            lw=1.0,
            label=med_short[med],
            zorder=2,
        )

    # Annotate two-sided t-test p-values comparing F/2 vs + peptone/YE at 1:1 for each strain
    for s_idx, st in enumerate(STRAINS):
        v_f2 = (
            sub1[(sub1.medium == "F/2") & (sub1.strain == st)]["cy5_mean_bgsub_au"].to_numpy()
            / 1000.0
        )
        v_fpy = (
            sub1[
                (sub1.medium == "F/2 + peptone + yeast extract") & (sub1.strain == st)
            ]["cy5_mean_bgsub_au"].to_numpy()
            / 1000.0
        )
        _, pval = ttest_ind(v_f2, v_fpy)
        top = max(float(v_f2.max()), float(v_fpy.max())) + 1.5
        x1 = x_base[s_idx] - bar_w
        x2 = x_base[s_idx]
        ax_comp.plot([x1, x1, x2, x2], [top - 0.6, top, top, top - 0.6], color="black", lw=0.8)
        ax_comp.text(
            0.5 * (x1 + x2),
            top + 0.3,
            f"$p$ = {pval:.2f}",
            ha="center",
            va="bottom",
            fontsize=8,
        )

    ax_comp.set_xticks(x_base)
    ax_comp.set_xticklabels(
        ["UTEX\n646", "CCMP\n2560", "CCAP\n1055/1", "CCAP\n1055/18"],
        fontsize=8.5,
    )
    ax_comp.set_ylim(0, 32.5)
    ax_comp.tick_params(axis="y", labelsize=9.5)
    ax_comp.set_ylabel("1:1 colony Cy5 (\u00d710\u00b3 AU)", fontsize=9.5, labelpad=3)
    ax_comp.set_title("1:1 colonies across media", fontsize=10.5, fontweight="bold", pad=5)
    ax_comp.text(
        -0.25,
        1.05,
        "D",
        transform=ax_comp.transAxes,
        fontsize=14,
        fontweight="bold",
        va="bottom",
        ha="left",
    )
    apc.mpl.style_plot(ax_comp, monospaced_axes="y", categorical_axes="x")
    ax_comp.legend(
        frameon=False,
        loc="upper right",
        ncol=1,
        fontsize=7.8,
        handlelength=0.9,
        labelspacing=0.25,
    )

    # Shared strain legend at the bottom of the figure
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
    print("wrote", OUT_PNG)


if __name__ == "__main__":
    plot()
