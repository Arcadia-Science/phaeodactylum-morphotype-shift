"""Figure 3: cell shape, with every Cellpose mask drawn as its own marker.

Triradiate is a three-armed cell in the brightfield. Oval-like and fusiform-like
are the cluster names for the other cells. Twelve masks that cover two or more
cells, or no cell, are left out.

(A) example masks at a common scale; (B) solidity against aspect ratio, with each
cell's own outline as the marker where it fits and marginal kernel density curves
comparing F/2 against F/2 + peptone + yeast extract; (C) these shape counts by medium;
(D) the hand count of the same fields.

Panel (A) reads ``data/shape/cluster_crops.npy`` by default, a frozen artifact curated
from the hand-picked ``GALLERY`` ``(file, cell_id)`` pairs on the first-draft ``.npy``
masks (``data/original_masks/``). Those IDs are only re-extracted when the
``PHAEO_MASKS`` environment variable points to a directory containing those ``.npy``
masks; otherwise the script uses the frozen ``data/shape/cluster_crops.npy`` (or
``results/cluster_crops.npy`` when ``--from-results`` is passed).
"""

import argparse
import os
from pathlib import Path

import arcadia_pycolor as apc
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.offsetbox import AnnotationBbox, DrawingArea
from matplotlib.patches import Polygon
from scipy.stats import gaussian_kde

from phaeo_pleo.config import DATA, FIGURES, MEDIA, PIXEL_SIZE_UM, RESULTS
from phaeo_pleo.labels import SHAPES, load_post_qc
from phaeo_pleo.plotting import save_untemplated, setup_style

HAND_SHAPES = SHAPES
SHAPE_COLORS = {
    "oval-like": apc.seaweed,
    "fusiform-like": apc.aegean,
    "triradiate": apc.amber,
}
TILE = 160
PER_ROW = 8
SILHOUETTE_SIZE_PT = 26.0
SILHOUETTE_GAP_PT = 1.5
SILHOUETTE_FRAME_PT = (790.0, 360.0)
ASPECT_LIMITS = (0.9, 6.5)
SOLIDITY_LIMITS = (0.45, 1.0)

OUT_PNG = FIGURES / "fig3_shape_clusters.png"

# Hand-picked (file, cell_id) pairs from the first-draft .npy masks used to build the
# frozen data/shape/cluster_crops.npy artifact (re-extracted only if PHAEO_MASKS is set).
GALLERY = {
    "oval-like": [
        ("105518_F2_SW_001", 36),
        ("105518_F2_SW_004", 78),
        ("105518_F2_SW_004", 59),
        ("105518_F2_SW_001", 15),
        ("105518_F2_SW_001", 14),
        ("105518_F2+Peptone_YeastExtract_SW_003", 17),
        ("105518_F2_SW_003", 48),
        ("105518_F2_SW_004", 56),
    ],
    "fusiform-like": [
        ("105518_F2_SW_004", 57),
        ("105518_F2_SW_002", 4),
        ("105518_F2+Peptone_YeastExtract_SW_002", 18),
        ("105518_F2+Peptone_YeastExtract_SW_004", 26),
        ("105518_F2+Peptone_YeastExtract_SW_001", 10),
        ("105518_F2+Peptone_YeastExtract_SW_004", 16),
        ("105518_F2_SW_001", 31),
        ("105518_F2+Peptone_YeastExtract_SW_002", 4),
    ],
    "triradiate": [
        ("105518_F2+Peptone_YeastExtract_SW_003", 11),
        ("105518_F2_SW_004", 8),
        ("105518_F2_SW_004", 143),
        ("105518_F2_SW_004", 77),
        ("105518_F2+Peptone_YeastExtract_SW_005", 22),
        ("105518_F2+Peptone_YeastExtract_SW_005", 16),
        ("105518_F2_SW_001", 53),
        ("105518_F2_SW_004", 98),
    ],
}


def thin_without_overlap(positions, boxes, gap) -> list[int]:
    """Greedily keep markers whose boxes don't collide, in the order given."""
    kept: list[int] = []
    for i in range(len(positions)):
        half = boxes[i] / 2 + gap / 2
        if all(not np.all(np.abs(positions[i] - positions[j]) < half + boxes[j] / 2) for j in kept):
            kept.append(i)
    return kept


def draw_mask_markers(ax, cells: pd.DataFrame, outlines) -> int:
    """Use each cell's Cellpose outline as its scatter marker, as editable SVG paths."""
    order = cells.sample(frac=1.0, random_state=11)
    keys = [f"{r.file}|{int(r.cell_id)}" for r in order.itertuples()]
    present = [k in outlines for k in keys]
    order, keys = order[present], [k for k in keys if k in outlines]
    frame = np.array(SILHOUETTE_FRAME_PT)
    low = np.array([ASPECT_LIMITS[0], SOLIDITY_LIMITS[0]])
    high = np.array([ASPECT_LIMITS[1], SOLIDITY_LIMITS[1]])
    xy = np.column_stack([order.aspect_ratio, order.solidity])
    positions = (xy - low) / (high - low) * frame
    shapes = [np.asarray(outlines[k]) for k in keys]
    size = SILHOUETTE_SIZE_PT
    boxes = np.array([(size, size * np.ptp(s[:, 1])) for s in shapes])
    kept = thin_without_overlap(positions, boxes, SILHOUETTE_GAP_PT)
    for i in kept:
        cell = order.iloc[i]
        area = DrawingArea(size, size, 0, 0)
        area.add_artist(
            Polygon(
                shapes[i] * size + size / 2,
                closed=True,
                facecolor=str(SHAPE_COLORS[cell["shape"]]),
                edgecolor="none",
            )
        )
        ax.add_artist(
            AnnotationBbox(
                area,
                (cell.aspect_ratio, cell.solidity),
                frameon=False,
                pad=0.0,
                box_alignment=(0.5, 0.5),
                zorder=5,
            )
        )
    return len(kept)


def example_sheet(mask_dir: Path) -> np.ndarray:
    """Tile the published example masks from first-draft .npy files at camera scale."""
    files = sorted({file for pairs in GALLERY.values() for file, _ in pairs})
    masks = {file: np.load(mask_dir / f"{file}.npy", allow_pickle=True) for file in files}
    crops: dict[tuple[str, int], np.ndarray] = {}
    missing: list[tuple[str, int]] = []
    for pairs in GALLERY.values():
        for file, cell_id in pairs:
            key = (file, cell_id)
            if key in crops:
                continue
            mask = masks[file]
            ys, xs = np.nonzero(mask == cell_id)
            if len(ys) == 0:
                missing.append(key)
                continue
            crops[key] = mask[ys.min() : ys.max() + 1, xs.min() : xs.max() + 1] == cell_id
    if missing:
        raise KeyError(f"example masks not found in {mask_dir}: {sorted(missing)}")
    sheet = np.zeros((len(SHAPES) * TILE, PER_ROW * TILE))
    for row, name in enumerate(SHAPES):
        for column, key in enumerate(GALLERY[name]):
            crop = crops[key]
            top = row * TILE + (TILE - crop.shape[0]) // 2
            left = column * TILE + (TILE - crop.shape[1]) // 2
            sheet[top : top + crop.shape[0], left : left + crop.shape[1]] = crop
    return sheet


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--from-results",
        action="store_true",
        help="Read recomputed shape tables and caches from results/ instead of data/shape/",
    )
    args = parser.parse_args()

    setup_style()
    source_dir = RESULTS if args.from_results else DATA
    cache_dir = RESULTS if args.from_results else DATA / "shape"
    cells = load_post_qc(source_dir)
    sheet_path = cache_dir / "cluster_crops.npy"
    # Only rebuild the GALLERY tile sheet when PHAEO_MASKS points to the internal first-draft
    # .npy masks (and not in --from-results mode); otherwise load cluster_crops.npy directly.
    mask_env = os.environ.get("PHAEO_MASKS")
    if not args.from_results and mask_env and Path(mask_env).is_dir():
        sheet = example_sheet(Path(mask_env))
        sheet_path.parent.mkdir(parents=True, exist_ok=True)
        np.save(sheet_path, sheet)
    else:
        sheet = np.load(sheet_path)
    outlines = np.load(cache_dir / "cell_outlines.npz")
    hand = (
        pd.read_csv(DATA / "hand_counts.csv")
        .groupby("medium")[["oval", "fusiform", "triradiate"]]
        .sum()
    )
    hand.columns = list(HAND_SHAPES)
    tick_labels = ["F/2", "F/2 + peptone\n+ yeast extract"]

    width, _ = apc.mpl.get_figure_dimensions("full_wide")
    fig_w = width * 1.15
    fig_h = 10.8
    fig = plt.figure(figsize=(fig_w, fig_h))

    # Explicit non-overlapping coordinates in figure fraction
    left_x = 0.105
    right_x = 0.975

    # (A) Top gallery row
    gallery = fig.add_axes([left_x, 0.780, right_x - left_x, 0.190])

    # (B) Main scatter + top & right marginal density strips
    scat_w = 0.745
    scat_h = 0.290
    scat_y = 0.380
    kde_top_h = 0.062
    kde_right_w = (right_x - left_x) - scat_w - 0.015

    scatter = fig.add_axes([left_x, scat_y, scat_w, scat_h])
    kde_top = fig.add_axes([left_x, scat_y + scat_h + 0.012, scat_w, kde_top_h])
    kde_right = fig.add_axes([left_x + scat_w + 0.015, scat_y, kde_right_w, scat_h])

    # (C, D) Bottom bar charts with generous horizontal & vertical breathing room
    bar_y = 0.075
    bar_h = 0.205
    bar_w = 0.340
    clustered = fig.add_axes([0.125, bar_y, bar_w, bar_h])
    counted = fig.add_axes([0.595, bar_y, bar_w, bar_h])

    # --- Draw (A) gallery ---
    pad, bands = 6, []
    for band_rows, name in zip(np.array_split(sheet, len(SHAPES), axis=0), SHAPES, strict=True):
        filled = np.nonzero(band_rows.any(axis=1))[0]
        band = band_rows[max(0, filled[0] - pad) : filled[-1] + pad]
        tinted = np.ones(band.shape + (3,))
        tinted[band > 0] = mcolors.to_rgb(str(SHAPE_COLORS[name]))
        bands.append(tinted)
    rgb = np.concatenate(bands, axis=0)
    columns = np.nonzero((rgb < 1).any(axis=(0, 2)))[0]
    rgb = rgb[:, max(0, columns[0] - pad) : columns[-1] + pad]
    gallery.imshow(rgb, interpolation="nearest", aspect="equal")
    gallery.set_axis_off()
    height, span = rgb.shape[:2]
    margin = height * 0.17
    gallery.set_ylim(height + margin, -0.5)
    bar = 10 / PIXEL_SIZE_UM
    gallery.plot([span - bar, span], [height + margin * 0.4] * 2, color=str(apc.charcoal), lw=3)
    gallery.text(
        span - bar / 2, height + margin * 0.54, "10 \u03bcm", ha="center", va="top", fontsize=10
    )
    edges = np.cumsum([0] + [b.shape[0] for b in bands])
    for i, name in enumerate(SHAPES):
        gallery.text(
            -span * 0.012,
            (edges[i] + edges[i + 1]) / 2,
            name,
            va="center",
            ha="right",
            fontsize=11,
            fontweight="bold",
            color=str(SHAPE_COLORS[name]),
        )

    # --- Draw (B) scatter + marginal densities ---
    handles = []
    for name in SHAPES:
        block = cells[cells["shape"] == name]
        scatter.scatter(
            block.aspect_ratio,
            block.solidity,
            s=14,
            alpha=0.3,
            linewidths=0,
            color=str(SHAPE_COLORS[name]),
        )
        handles.append(
            Line2D(
                [],
                [],
                marker="o",
                ls="none",
                ms=7,
                mew=0,
                color=str(SHAPE_COLORS[name]),
                label=name,
            )
        )
    scatter.set_xlabel("Aspect ratio (major / minor)", labelpad=6)
    scatter.set_ylabel("Solidity (area / convex hull area)", labelpad=6)
    scatter.set_xlim(*ASPECT_LIMITS)
    scatter.set_ylim(*SOLIDITY_LIMITS)
    apc.mpl.style_plot(scatter, monospaced_axes="both")
    apc.mpl.style_legend(scatter.legend(handles=handles, loc="lower right"))

    # Marginal KDEs by medium
    xs = np.linspace(*ASPECT_LIMITS, 300)
    ys = np.linspace(*SOLIDITY_LIMITS, 300)
    med_styles = [
        (MEDIA[0], str(apc.charcoal), "-", 0.16, "F/2"),
        (MEDIA[1], "#c85a32", "--", 0.16, "F/2 + peptone + YE"),
    ]
    med_handles = []
    for med, col, ls, alpha, short_lbl in med_styles:
        sub = cells[cells.medium == med]
        lbl = f"{short_lbl} (n = {len(sub)})"
        kx = gaussian_kde(sub.aspect_ratio)(xs)
        ky = gaussian_kde(sub.solidity)(ys)
        kde_top.plot(xs, kx, color=col, ls=ls, lw=1.8, label=lbl)
        kde_top.fill_between(xs, 0, kx, color=col, alpha=alpha)
        kde_right.plot(ky, ys, color=col, ls=ls, lw=1.8)
        kde_right.fill_betweenx(ys, 0, ky, color=col, alpha=alpha)
        med_handles.append(Line2D([], [], color=col, ls=ls, lw=1.8, label=lbl))

    kde_top.set_xlim(*ASPECT_LIMITS)
    kde_top.set_ylim(bottom=0)
    kde_top.set_xticks([])
    kde_top.set_yticks([])
    for s in ("top", "right", "left"):
        kde_top.spines[s].set_visible(False)
    kde_top.spines["bottom"].set_color("0.75")
    kde_top.set_ylabel("Density", fontsize=9.5, labelpad=6)
    kde_top.legend(
        handles=med_handles,
        loc="upper right",
        frameon=False,
        fontsize=9.5,
        ncol=2,
        bbox_to_anchor=(1.0, 1.12),
    )

    kde_right.set_ylim(*SOLIDITY_LIMITS)
    kde_right.set_xlim(left=0)
    kde_right.set_xticks([])
    kde_right.set_yticks([])
    for s in ("top", "right", "bottom"):
        kde_right.spines[s].set_visible(False)
    kde_right.spines["left"].set_color("0.75")
    kde_right.set_xlabel("Density", fontsize=9.5, labelpad=6)

    # --- Draw (C, D) bar charts ---
    counts = pd.crosstab(cells.medium, cells["shape"]).reindex(
        index=MEDIA, columns=list(SHAPES), fill_value=0
    )
    panels = (
        (clustered, counts, list(SHAPES), "Segmented"),
        (counted, hand, list(HAND_SHAPES), "Hand count"),
    )
    for ax, table, names, title in panels:
        totals = table.sum(axis=1)
        width_bar = 0.24
        offsets = (np.arange(len(names)) - (len(names) - 1) / 2) * width_bar
        for offset, name in zip(offsets, names, strict=True):
            values = [100 * table.loc[m, name] / totals[m] for m in MEDIA]
            x = np.arange(len(MEDIA)) + offset
            ax.bar(x, values, width=width_bar, color=str(SHAPE_COLORS[name]))
            for xi, value, medium in zip(x, values, MEDIA, strict=True):
                ax.text(
                    xi,
                    value + 2,
                    f"{int(table.loc[medium, name])}",
                    ha="center",
                    va="bottom",
                    fontsize=9.5,
                )
        ax.set_xticks(range(len(MEDIA)))
        ax.set_xticklabels(tick_labels, fontsize=9.5)
        ax.set_ylabel("Cells (%)")
        ax.set_ylim(0, 118)
        ax.set_title(
            f"{title}, {int(totals[MEDIA[0]])} and {int(totals[MEDIA[1]])} cells",
            fontsize=10.5,
            pad=10,
        )
        apc.mpl.style_plot(ax, monospaced_axes="y", categorical_axes="x")

    # Panel letters anchored in each axis's own coordinate system so nothing collides
    gallery.text(
        -0.075,
        1.02,
        "A",
        transform=gallery.transAxes,
        fontsize=14,
        fontweight="bold",
        va="bottom",
        ha="left",
    )
    kde_top.text(
        -0.095,
        1.05,
        "B",
        transform=kde_top.transAxes,
        fontsize=14,
        fontweight="bold",
        va="bottom",
        ha="left",
    )
    clustered.text(
        -0.22,
        1.08,
        "C",
        transform=clustered.transAxes,
        fontsize=14,
        fontweight="bold",
        va="bottom",
        ha="left",
    )
    counted.text(
        -0.22,
        1.08,
        "D",
        transform=counted.transAxes,
        fontsize=14,
        fontweight="bold",
        va="bottom",
        ha="left",
    )

    drawn = draw_mask_markers(scatter, cells, outlines)
    print(f"panel B: {len(cells)} cells, {drawn} drawn as their own mask outline")
    save_untemplated(OUT_PNG)
    print(f"wrote {OUT_PNG} and {OUT_PNG.with_suffix('.svg')}")


if __name__ == "__main__":
    main()
