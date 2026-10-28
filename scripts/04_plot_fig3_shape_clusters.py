"""Figure 3: cell shape, with every Cellpose mask drawn as its own marker.

Triradiate is a three-armed cell in the brightfield. Oval-like and fusiform-like
are the cluster names for the other cells. Twelve masks that cover two or more
cells, or no cell, are left out.

(A) example masks at a common scale; (B) solidity against aspect ratio, with each
cell's own outline as the marker where it fits; (C) these shape counts by medium;
(D) the hand count of the same fields.
"""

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

from phaeo_pleo.config import DATA, FIGURES, MEDIA, PIXEL_SIZE_UM
from phaeo_pleo.labels import SHAPES, assign_shape
from phaeo_pleo.plotting import save_untemplated, setup_style

HAND_SHAPES = SHAPES
SHAPE_COLORS = {
    "oval-like": apc.seaweed,
    "fusiform-like": apc.aegean,
    "triradiate": apc.amber,
}
TILE = 160
PER_ROW = 8
# Each outline is drawn this many points across its long axis, whatever the cell's size;
# area is excluded from the clustering and must not come back through the drawing.
SILHOUETTE_SIZE_PT = 27.0
SILHOUETTE_GAP_PT = 1.5
# Fixed reference frame for the overlap test, so which outlines are drawn depends only on
# the data and the axis limits, not on the renderer.
SILHOUETTE_FRAME_PT = (900.0, 385.0)
ASPECT_LIMITS = (0.9, 6.5)
SOLIDITY_LIMITS = (0.45, 1.0)
# Eight examples per form, left to right. This is the seed-3 draw, with two
# swaps: fusiform column 7 was a short blunt mask (F2_SW_002 id 34), and
# triradiate column 4 was a two-armed cell (FPY_SW_003 id 20).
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


def example_sheet(cells: pd.DataFrame, mask_dir: Path) -> np.ndarray:
    """Tile the published example masks, one row per shape, at camera scale."""
    wanted = {(file, cell_id) for pairs in GALLERY.values() for file, cell_id in pairs}
    crops: dict[tuple[str, int], np.ndarray] = {}
    for file, block in cells.groupby("file"):
        mask = np.load(mask_dir / f"{file}.npy")
        for cell in block.itertuples():
            key = (file, int(cell.cell_id))
            if key not in wanted:
                continue
            ys, xs = np.nonzero(mask == int(cell.cell_id))
            if len(ys) == 0:
                continue
            crops[key] = mask[ys.min() : ys.max() + 1, xs.min() : xs.max() + 1] == int(cell.cell_id)
    missing = wanted - set(crops)
    if missing:
        raise KeyError(f"example masks not found: {sorted(missing)}")
    sheet = np.zeros((len(SHAPES) * TILE, PER_ROW * TILE))
    for row, name in enumerate(SHAPES):
        for column, key in enumerate(GALLERY[name]):
            crop = crops[key]
            top = row * TILE + (TILE - crop.shape[0]) // 2
            left = column * TILE + (TILE - crop.shape[1]) // 2
            sheet[top : top + crop.shape[0], left : left + crop.shape[1]] = crop
    return sheet


def main() -> None:
    setup_style()
    # These three files are the clustering that the figure in the pub was drawn from.
    # scripts/03_cluster_morphotypes.py can write a fresh set under results/ after a
    # new segmentation; this script draws the published set.
    cells = assign_shape(
        pd.read_csv(DATA / "shape" / "cell_clusters.csv").rename(
            columns={"primary_aspect_ratio": "aspect_ratio", "primary_solidity": "solidity"}
        )
    )
    print(f"left out {(cells['shape'] == 'excluded').sum()} masks that are not one cell")
    cells = cells[cells["shape"] != "excluded"].copy()
    sheet_path = DATA / "shape" / "cluster_crops.npy"
    mask_dir = Path(os.environ.get("PHAEO_MASKS", ""))
    if mask_dir.is_dir():
        sheet = example_sheet(cells, mask_dir)
        np.save(sheet_path, sheet)
    else:
        sheet = np.load(sheet_path)
    outlines = np.load(DATA / "shape" / "cell_outlines.npz")
    hand = (
        pd.read_csv(DATA / "hand_counts.csv")
        .groupby("medium")[["oval", "fusiform", "triradiate"]]
        .sum()
    )
    hand.columns = list(HAND_SHAPES)
    tick_labels = ["F/2", "F/2 + peptone\n+ yeast extract"]

    width, row_height = apc.mpl.get_figure_dimensions("full_wide")
    heights = [0.85, 1.32, 0.95]
    fig = plt.figure(figsize=(width, row_height * sum(heights)), layout="constrained")
    grid = fig.add_gridspec(3, 6, height_ratios=heights)
    gallery = fig.add_subplot(grid[0, :])
    scatter = fig.add_subplot(grid[1, :])
    clustered = fig.add_subplot(grid[2, 1:3])
    counted = fig.add_subplot(grid[2, 3:5])

    # (A) example masks at one camera scale, one row per shape.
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
    gallery.imshow(rgb, interpolation="nearest")
    gallery.set_axis_off()
    height, span = rgb.shape[:2]
    margin = height * 0.17
    gallery.set_ylim(height + margin, -0.5)
    bar = 10 / PIXEL_SIZE_UM
    gallery.plot([span - bar, span], [height + margin * 0.4] * 2, color=str(apc.charcoal), lw=3)
    gallery.text(span - bar / 2, height + margin * 0.52, "10 \u03bcm", ha="center", va="top")
    edges = np.cumsum([0] + [b.shape[0] for b in bands])
    for i, name in enumerate(SHAPES):
        gallery.text(
            -span * 0.008,
            (edges[i] + edges[i + 1]) / 2,
            name,
            va="center",
            ha="right",
            color=str(SHAPE_COLORS[name]),
        )

    # (B) every cell as a faint dot, then its own mask outline as the marker on top.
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
    scatter.set_xlabel("Aspect ratio (major / minor)")
    scatter.set_ylabel("Solidity (area / convex hull area)")
    scatter.set_xlim(*ASPECT_LIMITS)
    scatter.set_ylim(*SOLIDITY_LIMITS)
    apc.mpl.style_plot(scatter, monospaced_axes="both")
    apc.mpl.style_legend(scatter.legend(handles=handles, loc="lower right"))

    # (C, D) segmented shapes and the hand count.
    counts = pd.crosstab(cells.medium, cells["shape"]).reindex(columns=list(SHAPES), fill_value=0)
    panels = (
        (clustered, counts, list(SHAPES), "Segmented"),
        (counted, hand, list(HAND_SHAPES), "Hand count"),
    )
    for ax, table, names, title in panels:
        totals = table.sum(axis=1)
        width_bar = 0.18 if len(names) == 4 else 0.24
        offsets = (np.arange(len(names)) - (len(names) - 1) / 2) * width_bar
        for offset, name in zip(offsets, names, strict=True):
            values = [100 * table.loc[m, name] / totals[m] for m in MEDIA]
            x = np.arange(len(MEDIA)) + offset
            ax.bar(x, values, width=width_bar, color=str(SHAPE_COLORS[name]))
            for xi, value, medium in zip(x, values, MEDIA, strict=True):
                ax.text(xi, value + 2, f"{int(table.loc[medium, name])}", ha="center", va="bottom")
        ax.set_xticks(range(len(MEDIA)))
        ax.set_xticklabels(tick_labels)
        ax.set_ylabel("Cells (%)")
        ax.set_ylim(0, 118)
        ax.set_title(f"{title}, {int(totals[MEDIA[0]])} and {int(totals[MEDIA[1]])} cells")
        apc.mpl.style_plot(ax, monospaced_axes="y", categorical_axes="x")

    letters = (
        ("A", gallery, -0.035),
        ("B", scatter, -0.035),
        ("C", clustered, -0.22),
        ("D", counted, -0.22),
    )
    for letter, ax, shift in letters:
        ax.text(shift, 1.06, letter, transform=ax.transAxes, fontweight="bold", va="bottom")

    drawn = draw_mask_markers(scatter, cells, outlines)
    print(f"panel B: {len(cells)} cells, {drawn} drawn as their own mask outline")
    save_untemplated(FIGURES / "fig3_shape_clusters.png")


if __name__ == "__main__":
    main()
