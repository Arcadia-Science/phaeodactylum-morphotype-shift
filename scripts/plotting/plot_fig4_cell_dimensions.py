"""Figure 4: within each shape, compare F/2 with the supplemented medium.

Uses the same 424 single cells as Figure 3. Produces a combined 3 x 3 figure
(rows: oval-like, fusiform-like, triradiate; columns: cell area, minor-axis
width, circularity). Because all fields in a medium come from one culture in
one well (biological N = 1), no significance brackets are drawn across pooled cells.
"""

from __future__ import annotations
import argparse

import arcadia_pycolor as apc
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, levene, mannwhitneyu

from phaeo_pleo import pubfig as pf
from phaeo_pleo.config import DATA, FIGURES, MEDIA, RESULTS
from phaeo_pleo.labels import SHAPES, load_post_qc
from phaeo_pleo.plotting import save_figure, setup_style

PANELS = [
    ("area_um2", "Cell area (μm²)"),
    ("width_um", "Minor-axis width (μm)"),
    ("circularity", "Circularity\n(4π·area / perimeter²)"),
]
MEDIUM_COLORS = {MEDIA[0]: str(apc.aegean), MEDIA[1]: str(apc.amber)}
MEDIUM_EDGES = {MEDIA[0]: str(apc.lapis), MEDIA[1]: str(apc.umber)}
SHAPE_COLORS = {
    "oval-like": str(apc.seaweed),
    "fusiform-like": str(apc.aegean),
    "triradiate": str(apc.amber),
}
SHAPE_EDGES = {
    "oval-like": str(apc.seaweed),
    "fusiform-like": str(apc.aegean),
    "triradiate": str(apc.umber),
}
SHAPE_DISPLAY = {
    "oval-like": "Oval-like",
    "fusiform-like": "Fusiform-like",
    "triradiate": "Triradiate",
}
COMBINED_FILE = FIGURES / "fig4_cell_dimensions.png"


def _strip(ax, groups: list[np.ndarray], rng) -> None:
    for x, (values, medium) in enumerate(zip(groups, MEDIA, strict=True)):
        color = MEDIUM_COLORS[medium]
        edge = MEDIUM_EDGES[medium]
        kde = gaussian_kde(values)
        ys = np.linspace(values.min(), values.max(), 200)
        scale = 0.32 / max(kde(ys).max(), 1e-9)
        widths = kde(ys) * scale
        ax.fill_betweenx(
            ys,
            x - widths,
            x + widths,
            facecolor=color,
            alpha=0.25,
            lw=1.0,
            edgecolor=edge,
        )
        jitter = rng.uniform(-1, 1, len(values)) * kde(values) * scale * 0.85
        ax.scatter(
            x + jitter,
            values,
            s=10,
            color=color,
            edgecolors=edge,
            linewidths=0.35,
            alpha=0.72,
            zorder=3,
        )
        q1, median, q3 = np.percentile(values, [25, 50, 75])
        ax.vlines(x, q1, q3, color=str(apc.crow), lw=2.4, zorder=4)
        ax.scatter([x], [median], s=24, color="white", edgecolors=str(apc.crow), lw=1.0, zorder=5)


def _draw_panel(
    ax,
    block: pd.DataFrame,
    column: str,
    ylabel: str,
    rng,
) -> None:
    ticks = ["F/2", "+ peptone\n+ YE"]
    groups = [block.loc[block.medium == medium, column] for medium in MEDIA]
    arrays = [group.to_numpy() for group in groups]
    _strip(ax, arrays, rng)
    top = float(np.max(np.concatenate(arrays)))
    span = float(top - np.min(np.concatenate(arrays)))

    counts = [int((block.medium == medium).sum()) for medium in MEDIA]
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"{label}\nn = {n}" for label, n in zip(ticks, counts, strict=True)])
    ax.set_xlim(-0.65, 1.65)
    ax.set_ylabel(ylabel)
    low, _high = ax.get_ylim()
    ax.set_ylim(low, top + span * 0.08)
    apc.mpl.style_plot(ax, monospaced_axes="y", categorical_axes="x")


def log_shape_stats(cells: pd.DataFrame, shape: str) -> None:
    block = cells[cells["shape"] == shape]
    print(
        f"\n{shape}: {(block.medium == MEDIA[0]).sum()} on F/2, "
        f"{(block.medium == MEDIA[1]).sum()} on the supplement"
    )
    for column, _ylabel in PANELS:
        groups = [block.loc[block.medium == medium, column] for medium in MEDIA]
        variance = levene(*groups)
        pooled = mannwhitneyu(*groups)
        print(
            f"  {column}: Levene p = {variance.pvalue:.3g}; "
            f"cells U = {pooled.statistic:.0f}, p = {pooled.pvalue:.3g}"
        )


def plot_combined(cells: pd.DataFrame) -> None:
    setup_style()
    fig, axes = pf.figure("full_wide", height_px=1030, nrows=len(SHAPES), ncols=len(PANELS))
    fig.get_layout_engine().set(
        rect=(0.01, 0.01, 0.99, 0.955),
        h_pad=0.10,
        w_pad=0.08,
        hspace=0.10,
        wspace=0.08,
    )
    rng = np.random.default_rng(2)
    row_letters = "ABC"
    dot_x = {"oval-like": 0.30, "fusiform-like": 0.25, "triradiate": 0.30}
    for r, shape in enumerate(SHAPES):
        block = cells[cells["shape"] == shape]
        for c, (column, ylabel) in enumerate(PANELS):
            ax = axes[r, c]
            _draw_panel(ax, block, column, ylabel, rng)
            if c == 0:
                pf.panel_letter(ax, row_letters[r], dx=-74, dy=10)
            if c == 1:
                # Row morphotype facet label with colored swatch dot (black text, no title)
                dx_dot = dot_x[shape]
                ax.plot(
                    [dx_dot],
                    [1.10],
                    transform=ax.transAxes,
                    marker="o",
                    ms=8,
                    color=SHAPE_COLORS[shape],
                    markeredgecolor=SHAPE_EDGES[shape],
                    markeredgewidth=0.9 if shape == "triradiate" else 0.0,
                    ls="none",
                    clip_on=False,
                )
                ax.text(
                    dx_dot + 0.05,
                    1.10,
                    SHAPE_DISPLAY[shape],
                    transform=ax.transAxes,
                    ha="left",
                    va="center",
                    fontsize=15,
                    fontweight="medium",
                    color=str(apc.black),
                )

    handles = [
        pf.swatch(
            MEDIUM_COLORS[m],
            m,
            kind="dot",
            ms=8,
            markeredgecolor=MEDIUM_EDGES[m],
            markeredgewidth=0.8,
        )
        for m in MEDIA
    ]
    leg = fig.legend(
        handles=handles,
        frameon=False,
        loc="outside lower center",
        ncol=2,
        columnspacing=2.0,
        handletextpad=0.5,
    )
    apc.mpl.capitalize_legend_text(leg)
    save_figure(fig, COMBINED_FILE, png_background="white")
    print(
        f"wrote {COMBINED_FILE}, {COMBINED_FILE.with_suffix('.svg')}, "
        f"and {COMBINED_FILE.with_suffix('.pdf')}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--from-results",
        action="store_true",
        help="Read recomputed post-QC cells from results/ instead of data/shape/",
    )
    args = parser.parse_args()
    cells = load_post_qc(RESULTS if args.from_results else DATA)
    for shape in SHAPES:
        log_shape_stats(cells, shape)
    plot_combined(cells)


if __name__ == "__main__":
    main()
