"""Figure 2: representative micrographs (A) and chloroplast Cy5 brightness by morphotype (B).

Panel A shows paired brightfield (top row) and grayscale Cy5 chlorophyll autofluorescence
crops (bottom row) at a common spatial scale (18.4 x 18.4 um per crop, 5 um scale bar)
and identical Cy5 intensity window (400-13,500 counts). Each morphotype (oval-like,
fusiform-like, triradiate) is a single composite side-by-side image (F/2 on the left,
+ peptone/YE on the right, separated by a narrow white divider), so the morphotype
header is the native centered matplotlib title of that composite axis and all three
morphotype blocks span the full width of the figure evenly.

Panel B compares chloroplast Cy5 brightness across all 547 paired cells (408 on F/2
and 139 on the supplemented medium), split by morphotype and pooled across all
morphotypes. Because all fields in a medium come from one culture in one well
(biological N = 1), p-values on the plot are two-sided Mann-Whitney U tests
across the cells in each panel.
"""

from pathlib import Path
import shutil

import arcadia_pycolor as apc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from scipy.stats import gaussian_kde, levene, mannwhitneyu

from phaeo_pleo.config import DATA, FIGURES, MEDIA, PIXEL_SIZE_UM
from phaeo_pleo.labels import SHAPES
from phaeo_pleo.plotting import save_untemplated, setup_style

COLORS = {MEDIA[0]: apc.aegean, MEDIA[1]: apc.amber}
TABLE_DATA = DATA / "chlorophyll_chloroplast_by_shape.csv"
CROPS_NPZ = DATA / "fig2_representative_crops.npz"
OUT_PNG = FIGURES / "fig2_chlorophyll_by_shape.png"
LEGACY_PNG = FIGURES / "fig_chlorophyll_by_shape_chloroplast.png"

CY5_VMIN = 400.0
CY5_VMAX = 13500.0


def _format_p(p: float) -> str:
    if p < 0.001:
        return "$p$ < 0.001"
    return f"$p$ = {p:.3f}"


def plot(objects: pd.DataFrame) -> None:
    setup_style()
    fig_w = 11.2
    fig_h = 8.8
    fig = plt.figure(figsize=(fig_w, fig_h))

    reference = float(objects.loc[objects.medium == MEDIA[0], "cy5_mean"].median())
    crops = np.load(CROPS_NPZ)

    left_margin = 0.095
    right_margin = 0.985
    total_w = right_margin - left_margin

    # Panel A: 3 morphotype groups spanning the full width [left_margin, right_margin]
    top_gap = 0.042
    group_w = (total_w - 2 * top_gap) / 3.0
    intra_gap = 0.012
    tile_w = (group_w - intra_gap) / 2.0
    tile_in = tile_w * fig_w
    tile_h = tile_in / fig_h

    y_bf = 0.735
    y_cy5 = 0.515

    med_keys = [("F2", MEDIA[0], "F/2"), ("supp", MEDIA[1], "+ peptone/YE")]

    for s_idx, shape in enumerate(SHAPES):
        group_x0 = left_margin + s_idx * (group_w + top_gap)

        for m_idx, (m_short, med_full, short_med) in enumerate(med_keys):
            x0 = group_x0 + m_idx * (tile_w + intra_gap)
            key = f"{shape}__{m_short}"
            bf = crops[f"{key}_bf"]
            cy5 = crops[f"{key}_cy5"]
            cm = crops[f"{key}_cell_mask"]
            area_um2, _width_um, _length_um, cy5_mean = crops[f"{key}_meta"]
            rel_cy5 = float(cy5_mean) / reference
            contour_color = str(COLORS[med_full])

            # Row 0: Brightfield + Cellpose-SAM cell mask
            ax_bf = fig.add_axes([x0, y_bf, tile_w, tile_h])
            p1, p99 = np.percentile(bf, [1, 99.5])
            bf_disp = np.clip((bf - p1) / max(p99 - p1, 1e-5), 0.0, 1.0)
            ax_bf.imshow(bf_disp, cmap="gray", vmin=0.0, vmax=1.0, aspect="auto")
            ax_bf.contour(cm.astype(float), levels=[0.5], colors=[contour_color], linewidths=1.8)
            ax_bf.set_xticks([])
            ax_bf.set_yticks([])
            for spine in ax_bf.spines.values():
                spine.set_visible(True)
                spine.set_edgecolor(contour_color)
                spine.set_linewidth(1.6)

            ax_bf.set_title(
                f"{short_med} ({area_um2:.0f} \u03bcm\u00b2)",
                fontsize=10.5,
                fontweight="bold" if m_idx == 0 else "normal",
                pad=5,
            )
            if s_idx == 0 and m_idx == 0:
                ax_bf.set_ylabel("Brightfield", fontsize=11.5, fontweight="bold", labelpad=8)
                # 5 um scale bar on the first panel
                bar_px = 5.0 / PIXEL_SIZE_UM  # 46.15 px
                h, w = bf.shape
                bx0 = w - bar_px - 12
                by0 = h - 14
                ax_bf.add_patch(
                    Rectangle((bx0, by0), bar_px, 5.0, facecolor="white", edgecolor="black", lw=0.5)
                )
                ax_bf.text(
                    bx0 + bar_px / 2,
                    by0 - 4,
                    "5 \u03bcm",
                    color="white",
                    fontsize=9,
                    ha="center",
                    va="bottom",
                    fontweight="bold",
                    bbox=dict(
                        boxstyle="round,pad=0.14",
                        facecolor=(0, 0, 0, 0.55),
                        edgecolor="none",
                    ),
                )

            # Row 1: Grayscale Cy5 chlorophyll autofluorescence + cell body outline
            ax_cy5 = fig.add_axes([x0, y_cy5, tile_w, tile_h])
            ax_cy5.imshow(
                cy5 / reference,
                cmap="gray",
                vmin=CY5_VMIN / reference,
                vmax=CY5_VMAX / reference,
                aspect="auto",
            )
            ax_cy5.contour(
                cm.astype(float), levels=[0.5], colors=[contour_color], linewidths=1.8
            )
            ax_cy5.set_xticks([])
            ax_cy5.set_yticks([])
            for spine in ax_cy5.spines.values():
                spine.set_visible(True)
                spine.set_edgecolor(contour_color)
                spine.set_linewidth(1.6)
            ax_cy5.set_title(f"Cy5 = {rel_cy5:.2f}\u00d7", fontsize=10.5, pad=5)
            if s_idx == 0 and m_idx == 0:
                ax_cy5.set_ylabel("Cy5 chlorophyll", fontsize=11.5, fontweight="bold", labelpad=8)

        # Group header axis spanning the exact width [group_x0, group_x0 + group_w] of the two tiles
        ax_hdr = fig.add_axes([group_x0, y_bf + tile_h + 0.036, group_w, 0.030])
        ax_hdr.set_xlim(0.0, 1.0)
        ax_hdr.set_ylim(0.0, 1.0)
        ax_hdr.axis("off")
        ax_hdr.plot([0.0, 1.0], [0.08, 0.08], color="0.25", lw=1.3, clip_on=False)
        ax_hdr.text(
            0.5,
            0.28,
            shape,
            ha="center",
            va="bottom",
            fontsize=13,
            fontweight="bold",
        )
        if s_idx == 0:
            ax_hdr.text(
                -0.25,
                0.28,
                "A",
                ha="left",
                va="bottom",
                fontsize=14,
                fontweight="bold",
                clip_on=False,
            )

    # Panel B: 4 violin plots spanning the exact same full width [left_margin, right_margin]
    panels = [*SHAPES, "all morphotypes"]
    bot_gap = 0.034
    bot_w = (total_w - 3 * bot_gap) / 4.0
    y_bot = 0.095
    h_bot = 0.355

    axes = []
    for i in range(len(panels)):
        bx = left_margin + i * (bot_w + bot_gap)
        ax = fig.add_axes([bx, y_bot, bot_w, h_bot], sharey=axes[0] if axes else None)
        if i > 0:
            plt.setp(ax.get_yticklabels(), visible=False)
        axes.append(ax)

    rng = np.random.default_rng(2)
    objects = objects.copy()
    objects["relative"] = objects.cy5_mean / reference

    ymax = float(objects["relative"].max()) * 1.18
    for idx, (ax, shape) in enumerate(zip(axes, panels, strict=True)):
        block = objects if shape == "all morphotypes" else objects[objects["shape"] == shape]
        groups = []
        for x, medium in enumerate(MEDIA):
            values = block.loc[block.medium == medium, "relative"].to_numpy()
            groups.append(values)
            if len(values) < 2:
                continue
            color = str(COLORS[medium])
            kde = gaussian_kde(values)
            ys = np.linspace(values.min(), values.max(), 200)
            scale = 0.32 / max(float(kde(ys).max()), 1e-9)
            widths = kde(ys) * scale
            ax.fill_betweenx(
                ys, x - widths, x + widths, color=color, alpha=0.22, lw=1, edgecolor=color
            )
            jitter = rng.uniform(-1, 1, len(values)) * kde(values) * scale * 0.85
            ax.scatter(x + jitter, values, s=11, color=color, alpha=0.72, linewidths=0, zorder=3)
            q1, median, q3 = np.percentile(values, [25, 50, 75])
            ax.vlines(x, q1, q3, color=str(apc.charcoal), lw=2.5, zorder=4)
            ax.scatter([x], [median], s=26, color="white", edgecolors=str(apc.charcoal), zorder=5)
        ax.axhline(1.0, color="0.78", ls="--", lw=0.8, zorder=0)
        u_stat = mannwhitneyu(groups[0], groups[1])
        lev = levene(groups[0], groups[1])
        print(
            f"{shape:16s}: F/2 n={len(groups[0]):2d} (med {np.median(groups[0]):.2f}), "
            f"supp n={len(groups[1]):2d} (med {np.median(groups[1]):.2f}), "
            f"U={u_stat.statistic:.0f}, p={u_stat.pvalue:.3g}, Levene p={lev.pvalue:.3g}"
        )
        top = float(np.max(np.concatenate(groups)))
        bar_y = top + 0.06
        ax.plot([0, 0, 1, 1], [bar_y - 0.03, bar_y, bar_y, bar_y - 0.03], color="black", lw=0.9)
        ax.text(
            0.5,
            bar_y + 0.015,
            _format_p(u_stat.pvalue),
            ha="center",
            va="bottom",
            fontsize=10.5,
        )
        counts = [len(groups[0]), len(groups[1])]
        ax.set_title(shape, fontsize=12.5, fontweight="bold", pad=8)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(
            [f"F/2\nn = {counts[0]}", f"+ peptone/YE\nn = {counts[1]}"],
            fontsize=10,
        )
        ax.tick_params(axis="y", labelsize=10)
        ax.set_xlim(-0.65, 1.65)
        ax.set_ylim(0.35, max(ymax, bar_y + 0.18))
        apc.mpl.style_plot(ax, monospaced_axes="y", categorical_axes="x")
        if idx == 0:
            ax.text(
                -0.34,
                1.05,
                "B",
                transform=ax.transAxes,
                fontsize=14,
                fontweight="bold",
                va="bottom",
                ha="left",
            )

    axes[0].set_ylabel(
        "Chloroplast Cy5 intensity\n(relative to the F/2 median)", fontsize=11.5, labelpad=8
    )

    axes[1].legend(
        handles=[
            Line2D(
                [0],
                [0],
                marker="o",
                color="none",
                markerfacecolor=str(COLORS[m]),
                markersize=7,
                label=m,
            )
            for m in MEDIA
        ],
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(1.08, -0.18),
        ncol=2,
        fontsize=10.5,
    )
    save_untemplated(OUT_PNG)
    save_untemplated_copy(OUT_PNG, LEGACY_PNG)
    print("wrote", OUT_PNG, "and", LEGACY_PNG)


def save_untemplated_copy(src_png: Path, dst_png: Path) -> None:
    shutil.copy2(src_png, dst_png)
    if src_png.with_suffix(".svg").exists():
        shutil.copy2(src_png.with_suffix(".svg"), dst_png.with_suffix(".svg"))


def main() -> None:
    if not TABLE_DATA.exists():
        fallback = DATA.parent / "results" / "chlorophyll_chloroplast_by_shape.csv"
        TABLE_DATA.parent.mkdir(parents=True, exist_ok=True)
        TABLE_DATA.write_text(fallback.read_text())
    objects = pd.read_csv(TABLE_DATA)
    plot(objects)


if __name__ == "__main__":
    main()
