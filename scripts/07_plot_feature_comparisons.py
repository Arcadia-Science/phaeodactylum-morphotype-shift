"""Figure 4: within each shape, compare F/2 with the supplemented medium.

Uses the same 424 single cells as Figure 3. Produces a combined 3 x 3 figure
(rows: oval-like, fusiform-like, triradiate; columns: cell area, minor-axis
width, circularity) as well as the per-shape 1 x 3 figures. Because all fields
in a medium come from one culture in one well (biological N = 1), the p-value
on each panel is the two-sided Mann-Whitney U test across cells of that shape.
"""

import arcadia_pycolor as apc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde, levene, mannwhitneyu

from phaeo_pleo.config import FIGURES, MEDIA
from phaeo_pleo.labels import SHAPES, load_kept
from phaeo_pleo.plotting import save_untemplated, setup_style

PANELS = [
    ("area_um2", "Cell area (\u03bcm\u00b2)"),
    ("width_um", "Minor-axis width (\u03bcm)"),
    ("primary_circularity", "Circularity (4\u03c0\u00b7area / perimeter\u00b2)"),
]
MEDIUM_COLORS = {MEDIA[0]: apc.aegean, MEDIA[1]: apc.amber}
FILES = {
    "oval-like": "fig_features_oval_by_medium.png",
    "fusiform-like": "fig_features_fusiform_by_medium.png",
    "triradiate": "fig_features_triradiate_by_medium.png",
}
COMBINED_FILE = "fig4_features_by_shape_and_medium.png"


def _format_p(p: float) -> str:
    if p < 0.001:
        return "$p$ < 0.001"
    return f"$p$ = {p:.3f}"


def _strip(ax, groups: list[np.ndarray], rng) -> None:
    for x, (values, medium) in enumerate(zip(groups, MEDIA, strict=True)):
        color = str(MEDIUM_COLORS[medium])
        kde = gaussian_kde(values)
        ys = np.linspace(values.min(), values.max(), 200)
        scale = 0.32 / max(kde(ys).max(), 1e-9)
        widths = kde(ys) * scale
        ax.fill_betweenx(ys, x - widths, x + widths, color=color, alpha=0.22, lw=1, edgecolor=color)
        jitter = rng.uniform(-1, 1, len(values)) * kde(values) * scale * 0.85
        ax.scatter(x + jitter, values, s=8, color=color, alpha=0.65, linewidths=0, zorder=3)
        q1, median, q3 = np.percentile(values, [25, 50, 75])
        ax.vlines(x, q1, q3, color=str(apc.charcoal), lw=2.4, zorder=4)
        ax.scatter([x], [median], s=22, color="white", edgecolors=str(apc.charcoal), zorder=5)


def _draw_panel(
    ax, block: pd.DataFrame, column: str, ylabel: str, rng, title: str | None = None
) -> None:
    ticks = ["F/2", "F/2 + peptone\n+ yeast extract"]
    groups = [block.loc[block.medium == medium, column] for medium in MEDIA]
    pooled = mannwhitneyu(*groups)
    arrays = [group.to_numpy() for group in groups]
    _strip(ax, arrays, rng)
    top = float(np.max(np.concatenate(arrays)))
    span = float(top - np.min(np.concatenate(arrays)))
    bar_low = top + span * 0.04
    bar_high = top + span * 0.10
    ax.plot([0, 0, 1, 1], [bar_low, bar_high, bar_high, bar_low], color="black", lw=0.8)
    ax.text(
        0.5,
        bar_high + span * 0.02,
        _format_p(pooled.pvalue),
        ha="center",
        va="bottom",
        fontsize=8,
    )
    counts = [int((block.medium == medium).sum()) for medium in MEDIA]
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"{label}\nn = {n}" for label, n in zip(ticks, counts, strict=True)])
    ax.set_xlim(-0.65, 1.65)
    ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title)
    apc.mpl.style_plot(ax, monospaced_axes="y", categorical_axes="x")
    low, _high = ax.get_ylim()
    ax.set_ylim(low, bar_high + span * 0.20)


def plot_shape(cells: pd.DataFrame, shape: str) -> None:
    block = cells[cells["shape"] == shape]
    print(
        f"\n{shape}: {(block.medium == MEDIA[0]).sum()} on F/2, "
        f"{(block.medium == MEDIA[1]).sum()} on the supplement"
    )
    setup_style()
    width, height = apc.mpl.get_figure_dimensions("full_wide")
    fig, axes = plt.subplots(1, len(PANELS), figsize=(width, height * 1.15), layout="constrained")
    fig.get_layout_engine().set(rect=(0.02, 0.02, 0.98, 0.98))
    rng = np.random.default_rng(2)
    for ax, (column, ylabel) in zip(axes, PANELS, strict=True):
        groups = [block.loc[block.medium == medium, column] for medium in MEDIA]
        variance = levene(*groups)
        pooled = mannwhitneyu(*groups)
        print(
            f"  {column}: Levene p = {variance.pvalue:.3g}; "
            f"cells U = {pooled.statistic:.0f}, p = {pooled.pvalue:.3g}"
        )
        _draw_panel(ax, block, column, ylabel, rng, title=shape)
    save_untemplated(FIGURES / FILES[shape])


def plot_combined(cells: pd.DataFrame) -> None:
    setup_style()
    width, height = apc.mpl.get_figure_dimensions("full_wide")
    fig, axes = plt.subplots(
        len(SHAPES),
        len(PANELS),
        figsize=(width * 1.05, height * 2.85),
        layout="constrained",
    )
    fig.get_layout_engine().set(rect=(0.02, 0.02, 0.98, 0.98))
    rng = np.random.default_rng(2)
    letters = "ABCDEFGHI"
    idx = 0
    for r, shape in enumerate(SHAPES):
        block = cells[cells["shape"] == shape]
        for c, (column, ylabel) in enumerate(PANELS):
            ax = axes[r, c]
            _draw_panel(ax, block, column, ylabel, rng, title=f"{shape}" if c == 1 else None)
            ax.text(
                -0.18,
                1.05,
                letters[idx],
                transform=ax.transAxes,
                fontweight="bold",
                va="bottom",
            )
            idx += 1
    fig.legend(
        handles=[
            Line2D(
                [0],
                [0],
                marker="o",
                color="none",
                markerfacecolor=str(MEDIUM_COLORS[m]),
                markersize=6,
                label=m,
            )
            for m in MEDIA
        ],
        frameon=False,
        loc="outside lower center",
        ncol=2,
    )
    out = FIGURES / COMBINED_FILE
    save_untemplated(out)
    print("wrote", out)


def main() -> None:
    cells = load_kept()
    for shape in SHAPES:
        plot_shape(cells, shape)
    plot_combined(cells)


if __name__ == "__main__":
    main()
