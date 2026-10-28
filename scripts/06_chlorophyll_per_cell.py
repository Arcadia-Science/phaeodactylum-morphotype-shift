"""Figure 2: representative micrographs (A) and chloroplast Cy5 brightness by morphotype (B).

Panel A shows paired brightfield and Cy5 chlorophyll autofluorescence crops at a
common spatial scale (18.4 x 18.4 um per crop, 5 um scale bar) and identical Cy5
intensity window (400-13,500 counts) for one cell near the group median of both
cell area and chloroplast brightness in each morphotype and medium. Solid blue/amber
contours mark the Cellpose-SAM brightfield cell boundary and dashed contours mark
the Otsu-thresholded Cy5 chloroplast mask.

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
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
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


def _draw_micrograph_row(fig, outer_slot, crops, reference_cy5: float) -> None:
    sub_gs = GridSpecFromSubplotSpec(
        2, 7, subplot_spec=outer_slot, width_ratios=[1, 1, 1, 1, 1, 1, 0.14], wspace=0.08, hspace=0.22
    )
    med_keys = [("F2", MEDIA[0], "F/2"), ("supp", MEDIA[1], "F/2 + peptone +\nyeast extract")]

    im_cy5 = None
    for s_idx, shape in enumerate(SHAPES):
        for m_idx, (m_short, med_full, med_label) in enumerate(med_keys):
            col = 2 * s_idx + m_idx
            key = f"{shape}__{m_short}"
            bf = crops[f"{key}_bf"]
            cy5 = crops[f"{key}_cy5"]
            cm = crops[f"{key}_cell_mask"]
            ch = crops[f"{key}_chloro_mask"]
            area_um2, width_um, length_um, cy5_mean = crops[f"{key}_meta"]
            rel_cy5 = float(cy5_mean) / reference_cy5
            contour_color = str(COLORS[med_full])

            # Row 0: Brightfield + Cellpose-SAM contour
            ax_bf = fig.add_subplot(sub_gs[0, col])
            p1, p99 = np.percentile(bf, [1, 99.5])
            bf_disp = np.clip((bf - p1) / max(p99 - p1, 1e-5), 0.0, 1.0)
            ax_bf.imshow(bf_disp, cmap="gray", vmin=0.0, vmax=1.0)
            ax_bf.contour(cm.astype(float), levels=[0.5], colors=[contour_color], linewidths=1.35)
            ax_bf.set_xticks([])
            ax_bf.set_yticks([])
            for spine in ax_bf.spines.values():
                spine.set_edgecolor(contour_color)
                spine.set_linewidth(1.1)

            short_med = "F/2" if m_short == "F2" else "+ peptone/YE"
            ax_bf.set_title(
                f"{short_med}\n{area_um2:.0f} \u03bcm\u00b2 ({width_um:.1f}\u00d7{length_um:.1f} \u03bcm)",
                fontsize=7.5,
                pad=3,
            )
            if m_idx == 0:
                ax_bf.text(
                    1.04,
                    1.28,
                    shape,
                    transform=ax_bf.transAxes,
                    ha="center",
                    va="bottom",
                    fontsize=9.5,
                    fontweight="bold",
                )
            if col == 0:
                ax_bf.set_ylabel("Brightfield +\ncell mask", fontsize=8, labelpad=4)
                ax_bf.text(
                    -0.38,
                    1.28,
                    "A",
                    transform=ax_bf.transAxes,
                    fontsize=12,
                    fontweight="bold",
                    va="bottom",
                )
                # 5 um scale bar on the first panel
                bar_px = 5.0 / PIXEL_SIZE_UM  # 46.15 px
                h, w = bf.shape
                x0 = w - bar_px - 12
                y0 = h - 14
                ax_bf.add_patch(Rectangle((x0, y0), bar_px, 4.5, facecolor="white", edgecolor="black", lw=0.4))
                ax_bf.text(
                    x0 + bar_px / 2,
                    y0 - 4,
                    "5 \u03bcm",
                    color="white",
                    fontsize=7,
                    ha="center",
                    va="bottom",
                    fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.12", facecolor=(0, 0, 0, 0.45), edgecolor="none"),
                )

            # Row 1: Cy5 chlorophyll autofluorescence (fixed intensity scale across all 6 panels)
            ax_cy5 = fig.add_subplot(sub_gs[1, col])
            im_cy5 = ax_cy5.imshow(cy5 / reference_cy5, cmap="magma", vmin=CY5_VMIN / reference_cy5, vmax=CY5_VMAX / reference_cy5)
            ax_cy5.contour(cm.astype(float), levels=[0.5], colors=["white"], linewidths=0.75, linestyles=":")
            ax_cy5.contour(ch.astype(float), levels=[0.5], colors=["#5ce1e6"], linewidths=1.15)
            ax_cy5.set_xticks([])
            ax_cy5.set_yticks([])
            for spine in ax_cy5.spines.values():
                spine.set_edgecolor(contour_color)
                spine.set_linewidth(1.1)
            ax_cy5.set_title(f"Chloroplast Cy5 = {rel_cy5:.2f}\u00d7", fontsize=7.5, pad=2.5)
            if col == 0:
                ax_cy5.set_ylabel("Cy5 chlorophyll\n(fixed LUT)", fontsize=8, labelpad=4)

    # Colorbar on the right of Row 1
    cax = fig.add_subplot(sub_gs[1, 6])
    cb = fig.colorbar(im_cy5, cax=cax)
    cb.set_label("Pixel Cy5\n(rel. to F/2 med.)", fontsize=7.5)
    cb.ax.tick_params(labelsize=7)


def plot(objects: pd.DataFrame) -> None:
    setup_style()
    width, height = apc.mpl.get_figure_dimensions("full_wide")
    fig = plt.figure(figsize=(width * 1.18, height * 2.15), layout="constrained")
    fig.get_layout_engine().set(rect=(0.01, 0.02, 0.99, 0.98))
    outer = GridSpec(2, 1, figure=fig, height_ratios=[1.05, 1.15], hspace=0.14)

    reference = float(objects.loc[objects.medium == MEDIA[0], "cy5_mean"].median())
    crops = np.load(CROPS_NPZ)
    _draw_micrograph_row(fig, outer[0], crops, reference)

    panels = [*SHAPES, "all morphotypes"]
    bot_gs = GridSpecFromSubplotSpec(1, len(panels), subplot_spec=outer[1], wspace=0.10)
    axes = []
    for i in range(len(panels)):
        ax = fig.add_subplot(bot_gs[0, i], sharey=axes[0] if axes else None)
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
            ax.scatter(x + jitter, values, s=10, color=color, alpha=0.72, linewidths=0, zorder=3)
            q1, median, q3 = np.percentile(values, [25, 50, 75])
            ax.vlines(x, q1, q3, color=str(apc.charcoal), lw=2.4, zorder=4)
            ax.scatter([x], [median], s=24, color="white", edgecolors=str(apc.charcoal), zorder=5)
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
        ax.plot([0, 0, 1, 1], [bar_y - 0.03, bar_y, bar_y, bar_y - 0.03], color="black", lw=0.8)
        ax.text(
            0.5,
            bar_y + 0.015,
            _format_p(u_stat.pvalue),
            ha="center",
            va="bottom",
            fontsize=8.5,
        )
        counts = [len(groups[0]), len(groups[1])]
        ax.set_title(shape)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(
            [f"F/2\nn = {counts[0]}", f"F/2 + peptone\n+ yeast extract\nn = {counts[1]}"]
        )
        ax.set_xlim(-0.65, 1.65)
        ax.set_ylim(0.35, max(ymax, bar_y + 0.16))
        apc.mpl.style_plot(ax, monospaced_axes="y", categorical_axes="x")
        if idx == 0:
            ax.text(
                -0.25,
                1.06,
                "B",
                transform=ax.transAxes,
                fontsize=12,
                fontweight="bold",
                va="bottom",
            )

    axes[0].set_ylabel("Chloroplast Cy5 intensity\n(relative to the F/2 median)")
    fig.legend(
        handles=[
            Line2D(
                [0],
                [0],
                marker="o",
                color="none",
                markerfacecolor=str(COLORS[m]),
                markersize=6,
                label=m,
            )
            for m in MEDIA
        ],
        frameon=False,
        loc="outside lower center",
        ncol=2,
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
