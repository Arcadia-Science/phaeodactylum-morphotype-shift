"""Figure 2: chlorophyll fluorescence per cell, with the field-level test.

Segmentation (port of DiatomChlorInt.ipynb, as run for the pub): the Cy5 plane of each
snapshot is contrast-equalized (CLAHE, clip 0.03), background-subtracted with a white
top-hat (disk radius 15), thresholded with Otsu's method, cleaned of objects and holes
under 20 pixels, and labeled. Objects 5-15 um in equivalent diameter are kept, and the
mean Cy5 intensity of each object is read from the raw plane.

    python scripts/06_chlorophyll_per_cell.py              # plot the values used in the pub
    python scripts/06_chlorophyll_per_cell.py --resegment  # re-run segmentation from ND2s

Values are normalized to the median cell grown on F/2. The p-value on the figure is the
two-sided Mann-Whitney U test on the cells. Levene's test rejects equal variance, so the
figure does not report a t-test. Short horizontal lines mark the median of each field.
"""

import argparse
from pathlib import Path

import arcadia_pycolor as apc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, levene, mannwhitneyu
from skimage import exposure, filters, measure, morphology

from phaeo_pleo.config import CY5_FIELDS, DATA, FIGURES, MEDIA, PIXEL_SIZE_UM, RAW, RESULTS
from phaeo_pleo.plotting import save_untemplated, setup_style

MIN_DIAMETER_UM, MAX_DIAMETER_UM = 5, 15
COLORS = {MEDIA[0]: apc.aegean, MEDIA[1]: apc.amber}


def cy5_plane(path: Path) -> np.ndarray:
    import nd2

    with nd2.ND2File(str(path)) as handle:
        names = [c.channel.name for c in handle.metadata.channels]
        return handle.asarray()[names.index("Cy5 BP")]


def segment_cy5(image: np.ndarray) -> pd.DataFrame:
    equalized = exposure.equalize_adapthist(image, clip_limit=0.03)
    background_free = morphology.white_tophat(equalized, morphology.disk(15))
    binary = background_free > filters.threshold_otsu(background_free)
    binary = morphology.remove_small_objects(binary, min_size=20)
    binary = morphology.remove_small_holes(binary, area_threshold=20)
    labels = measure.label(binary)
    lo = (MIN_DIAMETER_UM / PIXEL_SIZE_UM) ** 2 * np.pi / 4
    hi = (MAX_DIAMETER_UM / PIXEL_SIZE_UM) ** 2 * np.pi / 4
    rows = [
        {
            "label": p.label,
            "area_um2": p.area * PIXEL_SIZE_UM**2,
            "mean_intensity": p.intensity_mean,
        }
        for p in measure.regionprops(labels, intensity_image=image)
        if lo <= p.area <= hi
    ]
    return pd.DataFrame(rows)


def resegment() -> pd.DataFrame:
    frames = []
    for medium, names in CY5_FIELDS.items():
        for name in names:
            frame = segment_cy5(cy5_plane(RAW / f"{name}.nd2"))
            frame.insert(0, "medium", medium)
            frame.insert(0, "file", name)
            frames.append(frame)
    cells = pd.concat(frames, ignore_index=True)
    RESULTS.mkdir(exist_ok=True)
    cells.to_csv(RESULTS / "chlorophyll_per_cell.csv", index=False)
    return cells


def published() -> pd.DataFrame:
    cells = pd.read_csv(DATA / "chlorophyll_per_cell_original.csv")
    cells["file"] = cells.file.str.replace("-1.tif", "", regex=False)
    cells["medium"] = np.where(cells.file.str.contains("Peptone"), MEDIA[1], MEDIA[0])
    return cells


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resegment", action="store_true")
    args = parser.parse_args()
    cells = resegment() if args.resegment else published()

    reference = cells.loc[cells.medium == MEDIA[0], "mean_intensity"].median()
    cells["relative"] = cells.mean_intensity / reference
    fields = cells.groupby(["medium", "file"]).relative.median()
    f2 = cells.loc[cells.medium == MEDIA[0], "relative"]
    supplemented = cells.loc[cells.medium == MEDIA[1], "relative"]
    variance = levene(f2, supplemented)
    field_test = mannwhitneyu(fields[MEDIA[0]], fields[MEDIA[1]], method="exact")
    pooled = mannwhitneyu(f2, supplemented)
    for medium in MEDIA:
        values = cells.loc[cells.medium == medium, "relative"]
        print(
            f"{medium}: n = {len(values)} cells, median {values.median():.2f}, "
            f"field medians {', '.join(f'{v:.2f}' for v in fields[medium])}"
        )
    print(
        f"Levene's test for equal variance: W = {variance.statistic:.2f}, p = {variance.pvalue:.3f}"
    )
    print(
        "field medians, exact Mann-Whitney: "
        f"U = {field_test.statistic:.0f}, p = {field_test.pvalue:.3f}"
    )
    print(f"pooled cells, Mann-Whitney: U = {pooled.statistic:.0f}, p = {pooled.pvalue:.1e}")

    setup_style()
    fig, ax = plt.subplots(figsize=apc.mpl.get_figure_dimensions("float"), layout="constrained")
    rng = np.random.default_rng(2)
    for x, medium in enumerate(MEDIA):
        values = cells.loc[cells.medium == medium, "relative"].to_numpy()
        kde = gaussian_kde(values)
        ys = np.linspace(values.min(), values.max(), 200)
        scale = 0.35 / kde(ys).max()
        widths = kde(ys) * scale
        color = str(COLORS[medium])
        ax.fill_betweenx(ys, x - widths, x + widths, color=color, alpha=0.25, lw=1, edgecolor=color)
        jitter = rng.uniform(-1, 1, len(values)) * kde(values) * scale * 0.8
        ax.scatter(x + jitter, values, s=6, color=color, alpha=0.7, linewidths=0, zorder=3)
        q1, median, q3 = np.percentile(values, [25, 50, 75])
        ax.vlines(x, q1, q3, color=str(apc.charcoal), lw=3, zorder=4)
        ax.scatter([x], [median], s=30, color="white", edgecolors=str(apc.charcoal), zorder=5)
        for value in fields[medium]:
            ax.hlines(value, x + 0.42, x + 0.52, color=str(apc.charcoal), lw=1.6)
    ax.axhline(1.0, color="0.75", ls="--", lw=0.8, zorder=0)
    top = 1.85
    ax.plot([0, 0, 1, 1], [top - 0.04, top, top, top - 0.04], color="black", lw=0.8)
    ax.text(0.5, top + 0.02, f"$p$ = {pooled.pvalue:.1e}", ha="center", va="bottom")
    ax.set_xticks([0, 1])
    ax.set_xticklabels(
        [
            f"F/2\nn = {(cells.medium == MEDIA[0]).sum()} cells, 4 fields",
            "F/2 + 0.5% proteose peptone\n+ 0.1% yeast extract\n"
            f"n = {(cells.medium == MEDIA[1]).sum()} cells, 4 fields",
        ]
    )
    ax.set_ylim(0, 2.0)
    ax.set_xlim(-0.6, 1.7)
    ax.set_ylabel("Chlorophyll fluorescence per cell\n(normalized to the median F/2-grown cell)")
    ax.plot([], [], color=str(apc.charcoal), lw=1.6, label="median of one field")
    ax.legend(loc="upper left", frameon=False)
    apc.mpl.style_plot(ax, monospaced_axes="y", categorical_axes="x")
    save_untemplated(FIGURES / "fig2_chlorophyll_per_cell.png")


if __name__ == "__main__":
    main()
