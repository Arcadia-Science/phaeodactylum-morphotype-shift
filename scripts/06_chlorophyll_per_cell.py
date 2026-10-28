"""Figure 2: chloroplast brightness by cell shape, plus all shapes pooled.

The chloroplast mask is the threshold on the Cy5 plane (CLAHE clip 0.03,
white top-hat with a 15-pixel disk, Otsu threshold, objects and holes under 20
pixels removed, equivalent diameter 2-15 um). The cell shape comes from the
brightfield (Mono) plane of the same two-channel ND2 file, segmented with
Cellpose-SAM (comprehensive_cellpose_analysis_v3 on Modal), filtered by the
same width/area/thickness cuts as Figure 3, and assigned to triradiate when
n_arms == 3 or to the nearer k-means centroid (oval-like or fusiform-like) on
the seven standardized shape descriptors.

Each chloroplast is paired with the brightfield cell that contains most of its
pixels, requiring at least half of the chloroplast to lie inside that cell
(547 of 684 segmented cells paired: 408 on F/2 and 139 on the supplemented
medium). Brightness is the area-weighted mean of the raw Cy5 pixels inside the
chloroplast mask(s) of each cell, normalized to the median of all paired F/2
cells. Because all fields in a medium come from one culture in one well
(biological N = 1), p-values on the plot are two-sided Mann-Whitney U tests
across the cells in each panel.
"""

from pathlib import Path

import arcadia_pycolor as apc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde, levene, mannwhitneyu

from phaeo_pleo.config import DATA, FIGURES, MEDIA
from phaeo_pleo.labels import SHAPES
from phaeo_pleo.plotting import save_untemplated, setup_style

COLORS = {MEDIA[0]: apc.aegean, MEDIA[1]: apc.amber}
TABLE_DATA = DATA / "chlorophyll_chloroplast_by_shape.csv"
OUT_PNG = FIGURES / "fig2_chlorophyll_by_shape.png"
LEGACY_PNG = FIGURES / "fig_chlorophyll_by_shape_chloroplast.png"


def _format_p(p: float) -> str:
    if p < 0.001:
        return "$p$ < 0.001"
    return f"$p$ = {p:.3f}"


def plot(objects: pd.DataFrame) -> None:
    setup_style()
    width, height = apc.mpl.get_figure_dimensions("full_wide")
    panels = [*SHAPES, "all morphotypes"]
    fig, axes = plt.subplots(
        1,
        len(panels),
        figsize=(width * 1.18, height * 1.15),
        sharey=True,
        layout="constrained",
    )
    fig.get_layout_engine().set(rect=(0.02, 0.02, 0.98, 0.98))
    rng = np.random.default_rng(2)
    reference = objects.loc[objects.medium == MEDIA[0], "cy5_mean"].median()
    objects = objects.copy()
    objects["relative"] = objects.cy5_mean / reference

    ymax = float(objects["relative"].max()) * 1.18
    for ax, shape in zip(axes, panels, strict=True):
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
    import shutil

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
