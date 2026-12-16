"""Figure 2: mean chlorophyll intensity of segmented chloroplasts.

Chloroplasts were outlined on the Cy5 channel alone. Cell shape is not used.
The table is the 210 chloroplasts with equivalent diameter 5–15 μm.
Because all fields in a medium come from one culture in one well (biological
N = 1), no significance bracket is drawn across pooled cells.
"""

from __future__ import annotations
import argparse
from pathlib import Path

import arcadia_pycolor as apc
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, mannwhitneyu

from phaeo_pleo import pubfig as pf
from phaeo_pleo.config import DATA, FIGURES, MEDIA, RESULTS
from phaeo_pleo.plotting import save_figure, setup_style

COLORS = {MEDIA[0]: str(apc.aegean), MEDIA[1]: str(apc.amber)}
EDGE_COLORS = {MEDIA[0]: str(apc.lapis), MEDIA[1]: str(apc.umber)}
TABLE_DATA = DATA / "chloroplast_cy5_intensity.csv"
TABLE_RESULTS = RESULTS / "chloroplast_cy5_intensity.csv"
OUT_PNG = FIGURES / "fig2_chloroplast_cy5.png"
TICKS = ("F/2", "F/2 + peptone\n+ yeast extract")


def plot(objects: pd.DataFrame) -> None:
    setup_style()
    reference = float(objects.loc[objects.medium == MEDIA[0], "cy5_mean"].median())
    relative = objects.cy5_mean / reference
    groups = [relative.loc[objects.medium == medium].to_numpy() for medium in MEDIA]

    fig, ax = pf.figure("float", height_px=470)
    rng = np.random.default_rng(2)
    for x, (values, medium) in enumerate(zip(groups, MEDIA, strict=True)):
        color = COLORS[medium]
        edge = EDGE_COLORS[medium]
        kde = gaussian_kde(values)
        ys = np.linspace(values.min(), values.max(), 200)
        scale = 0.36 / max(float(kde(ys).max()), 1e-9)
        widths = kde(ys) * scale
        ax.fill_betweenx(
            ys,
            x - widths,
            x + widths,
            facecolor=color,
            alpha=0.25,
            lw=1.1,
            edgecolor=edge,
        )
        jitter = rng.uniform(-1, 1, len(values)) * kde(values) * scale * 0.85
        ax.scatter(
            x + jitter,
            values,
            s=18,
            color=color,
            edgecolors=edge,
            linewidths=0.4,
            alpha=0.75,
            zorder=3,
        )
        q1, median, q3 = np.percentile(values, [25, 50, 75])
        ax.vlines(x, q1, q3, color=str(apc.crow), lw=2.6, zorder=4)
        ax.scatter([x], [median], s=32, color="white", edgecolors=str(apc.crow), lw=1.1, zorder=5)

    pf.ref_line(ax, 1.0, axis="y")
    test = mannwhitneyu(groups[0], groups[1])
    print(
        f"F/2 n={len(groups[0])} med={np.median(groups[0]):.3f}; "
        f"supp n={len(groups[1])} med={np.median(groups[1]):.3f}; "
        f"U={test.statistic:.0f} p={test.pvalue:.3g}"
    )
    pooled = np.concatenate(groups)
    span = float(pooled.max() - pooled.min())

    ax.set_xticks([0, 1])
    ax.set_xticklabels(
        [f"{label}\nn = {len(values)}" for label, values in zip(TICKS, groups, strict=True)]
    )
    ax.set_xlim(-0.75, 1.75)
    # Match the final published Figure 2 y-axis floor (0.35); the three lowest
    # supplemented-medium chloroplasts (0.179, 0.186, 0.209) sit below 0.35 but
    # remain included in n = 79, the KDE/quartiles, and the Mann-Whitney U test.
    ax.set_ylim(0.35, float(pooled.max()) + span * 0.09)
    ax.set_ylabel("Chloroplast Cy5 intensity\n(relative to the F/2 median)")
    apc.mpl.style_plot(ax, monospaced_axes="y", categorical_axes="x")
    save_figure(fig, OUT_PNG, png_background="white")
    print(f"wrote {OUT_PNG}, {OUT_PNG.with_suffix('.svg')}, and {OUT_PNG.with_suffix('.pdf')}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--from-results",
        action="store_true",
        help="Read recomputed chloroplast table from results/ instead of data/",
    )
    args = parser.parse_args()
    source: Path = TABLE_RESULTS if args.from_results else TABLE_DATA
    if not source.exists():
        raise FileNotFoundError(
            f"Missing chloroplast table {source}. "
            "Run scripts/03_quantify_chloroplast_cy5.py or omit --from-results."
        )
    raw = pd.read_csv(source)
    objects = pd.DataFrame(
        {
            "medium": raw.file.map(lambda name: MEDIA[1] if "Peptone" in name else MEDIA[0]),
            "cy5_mean": raw.mean_intensity,
        }
    )
    plot(objects)


if __name__ == "__main__":
    main()
