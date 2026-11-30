"""Figure 2: mean chlorophyll intensity of segmented chloroplasts.

Chloroplasts were outlined on the Cy5 channel alone. Cell shape is not used.
The table is the 210 chloroplasts with equivalent diameter 5–15 μm.
Because all fields in a medium come from one culture in one well (biological
N = 1), the p-value is a two-sided Mann-Whitney U test across chloroplasts.
"""

from __future__ import annotations
import argparse
from pathlib import Path

import arcadia_pycolor as apc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, mannwhitneyu

from phaeo_pleo.config import DATA, FIGURES, MEDIA, RESULTS
from phaeo_pleo.plotting import save_untemplated, setup_style

COLORS = {MEDIA[0]: apc.aegean, MEDIA[1]: apc.amber}
TABLE_DATA = DATA / "chloroplast_cy5_intensity.csv"
TABLE_RESULTS = RESULTS / "chloroplast_cy5_intensity.csv"
OUT_PNG = FIGURES / "fig2_chloroplast_cy5.png"
TICKS = ("F/2", "F/2 + peptone\n+ yeast extract")


def _format_p(p: float) -> str:
    if p < 0.001:
        return "$p$ < 0.001"
    return f"$p$ = {p:.3f}"


def plot(objects: pd.DataFrame) -> None:
    setup_style()
    reference = float(objects.loc[objects.medium == MEDIA[0], "cy5_mean"].median())
    relative = objects.cy5_mean / reference
    groups = [relative.loc[objects.medium == medium].to_numpy() for medium in MEDIA]

    width, height = apc.mpl.get_figure_dimensions("float")
    fig, ax = plt.subplots(figsize=(width, height), layout="constrained")
    rng = np.random.default_rng(2)
    for x, (values, medium) in enumerate(zip(groups, MEDIA, strict=True)):
        color = str(COLORS[medium])
        kde = gaussian_kde(values)
        ys = np.linspace(values.min(), values.max(), 200)
        scale = 0.36 / max(float(kde(ys).max()), 1e-9)
        widths = kde(ys) * scale
        ax.fill_betweenx(ys, x - widths, x + widths, color=color, alpha=0.22, lw=1, edgecolor=color)
        jitter = rng.uniform(-1, 1, len(values)) * kde(values) * scale * 0.85
        ax.scatter(x + jitter, values, s=14, color=color, alpha=0.7, linewidths=0, zorder=3)
        q1, median, q3 = np.percentile(values, [25, 50, 75])
        ax.vlines(x, q1, q3, color=str(apc.charcoal), lw=2.6, zorder=4)
        ax.scatter([x], [median], s=28, color="white", edgecolors=str(apc.charcoal), zorder=5)

    ax.axhline(1.0, color="0.75", ls="--", lw=0.8, zorder=0)
    test = mannwhitneyu(groups[0], groups[1])
    print(
        f"F/2 n={len(groups[0])} med={np.median(groups[0]):.3f}; "
        f"supp n={len(groups[1])} med={np.median(groups[1]):.3f}; "
        f"U={test.statistic:.0f} p={test.pvalue:.3g}"
    )
    pooled = np.concatenate(groups)
    span = float(pooled.max() - pooled.min())
    bar_low = float(pooled.max()) + span * 0.05
    bar_high = float(pooled.max()) + span * 0.11
    ax.plot([0, 0, 1, 1], [bar_low, bar_high, bar_high, bar_low], color="black", lw=0.9)
    ax.text(0.5, bar_high + span * 0.02, _format_p(test.pvalue), ha="center", va="bottom")
    ax.set_xticks([0, 1])
    ax.set_xticklabels(
        [f"{label}\nn = {len(values)}" for label, values in zip(TICKS, groups, strict=True)]
    )
    ax.set_xlim(-0.75, 1.75)
    ax.set_ylim(0.35, bar_high + span * 0.16)
    ax.set_ylabel("Chloroplast Cy5 intensity\n(relative to the F/2 median)")
    apc.mpl.style_plot(ax, monospaced_axes="y", categorical_axes="x")
    save_untemplated(OUT_PNG)
    print(f"wrote {OUT_PNG} and {OUT_PNG.with_suffix('.svg')}")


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
