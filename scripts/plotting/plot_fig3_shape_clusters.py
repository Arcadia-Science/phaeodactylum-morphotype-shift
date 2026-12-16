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
masks (writing ``results/cluster_crops.npy`` unless ``--rebuild-gallery`` is also passed
to overwrite ``data/shape/cluster_crops.npy``); otherwise the script uses the frozen
``data/shape/cluster_crops.npy`` (or ``results/cluster_crops.npy`` when ``--from-results``
is passed).
"""

from __future__ import annotations
import argparse
import os
from pathlib import Path

import arcadia_pycolor as apc
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.offsetbox import AnnotationBbox, DrawingArea
from matplotlib.patches import Polygon
from scipy.stats import gaussian_kde

from phaeo_pleo import pubfig as pf
from phaeo_pleo.config import DATA, FIGURES, MEDIA, PIXEL_SIZE_UM, RESULTS
from phaeo_pleo.labels import SHAPES, load_post_qc
from phaeo_pleo.plotting import save_figure, setup_style

HAND_SHAPES = SHAPES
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

TILE = 160
PER_ROW = 8
SILHOUETTE_SIZE_PT = 22.0
SILHOUETTE_GAP_PT = 1.5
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


def draw_mask_markers(
    ax,
    cells: pd.DataFrame,
    outlines,
    frame_pt: tuple[float, float],
) -> int:
    """Use each cell's Cellpose outline as its scatter marker, as editable SVG paths."""
    order = cells.sample(frac=1.0, random_state=11)
    keys = [f"{r.file}|{int(r.cell_id)}" for r in order.itertuples()]
    present = [k in outlines for k in keys]
    order, keys = order[present], [k for k in keys if k in outlines]
    frame = np.array(frame_pt)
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
        shape_name = cell["shape"]
        area = DrawingArea(size, size, 0, 0)
        area.add_artist(
            Polygon(
                shapes[i] * size + size / 2,
                closed=True,
                facecolor=SHAPE_COLORS[shape_name],
                edgecolor=SHAPE_EDGES[shape_name] if shape_name == "triradiate" else "none",
                linewidth=0.5 if shape_name == "triradiate" else 0.0,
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


def _validate_label_mask(mask: np.ndarray, path: Path) -> np.ndarray:
    if mask.ndim != 2:
        raise ValueError(f"Expected 2D label mask in {path}, got shape {mask.shape}")
    if not np.issubdtype(mask.dtype, np.integer):
        raise ValueError(f"Expected integer label mask dtype in {path}, got {mask.dtype}")
    return mask


def example_sheet(mask_dir: Path) -> np.ndarray:
    """Tile the published example masks from first-draft .npy files at camera scale."""
    files = sorted({file for pairs in GALLERY.values() for file, _ in pairs})
    masks: dict[str, np.ndarray] = {}
    for file in files:
        mask_path = mask_dir / f"{file}.npy"
        if not mask_path.exists():
            raise FileNotFoundError(
                f"Missing first-draft mask {mask_path} required to rebuild gallery."
            )
        masks[file] = _validate_label_mask(np.load(mask_path, allow_pickle=False), mask_path)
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
    parser.add_argument(
        "--rebuild-gallery",
        action="store_true",
        help=(
            "When PHAEO_MASKS is set (without --from-results), overwrite the tracked "
            "data/shape/cluster_crops.npy instead of writing results/cluster_crops.npy"
        ),
    )
    args = parser.parse_args()

    setup_style()
    source_dir = RESULTS if args.from_results else DATA
    cache_dir = RESULTS if args.from_results else DATA / "shape"
    cells = load_post_qc(source_dir)
    sheet_path = cache_dir / "cluster_crops.npy"
    mask_env = os.environ.get("PHAEO_MASKS")
    if not args.from_results and mask_env and Path(mask_env).is_dir():
        sheet = example_sheet(Path(mask_env))
        target_sheet_path = (
            DATA / "shape" / "cluster_crops.npy"
            if args.rebuild_gallery
            else RESULTS / "cluster_crops.npy"
        )
        target_sheet_path.parent.mkdir(parents=True, exist_ok=True)
        np.save(target_sheet_path, sheet)
    else:
        if not sheet_path.exists():
            raise FileNotFoundError(
                f"Missing gallery cache {sheet_path}. "
                "Run scripts/05_cluster_cell_shapes.py or omit --from-results."
            )
        sheet = np.load(sheet_path, allow_pickle=False)
    outlines_path = cache_dir / "cell_outlines.npz"
    if not outlines_path.exists():
        raise FileNotFoundError(
            f"Missing cell outlines cache {outlines_path}. "
            "Run scripts/05_cluster_cell_shapes.py or omit --from-results."
        )
    outlines = np.load(outlines_path, allow_pickle=False)
    hand_raw = pd.read_csv(DATA / "hand_counts.csv")
    hand = hand_raw.groupby("medium")[["oval", "fusiform", "triradiate"]].sum()
    hand.columns = list(HAND_SHAPES)
    hand_by_field = hand_raw.set_index(["medium", "file"])[["oval", "fusiform", "triradiate"]]
    hand_by_field.columns = list(HAND_SHAPES)

    fig_w_px = pf.ARTBOARD_PX["full_wide"]
    fig_h_px = 1060
    fig = plt.figure(figsize=(fig_w_px * pf.PX, fig_h_px * pf.PX))

    right_x = 0.980

    # (A) Top gallery row (leave top margin for 38 pt panel letter A)
    gallery_x = 0.195
    gallery = fig.add_axes([gallery_x, 0.795, right_x - gallery_x, 0.155])

    # (B) Main scatter + top & right marginal density strips
    scat_x = 0.125
    scat_w = 0.740
    scat_h = 0.260
    scat_y = 0.420
    kde_top_h = 0.064
    kde_right_w = (right_x - scat_x) - scat_w - 0.015

    scatter = fig.add_axes([scat_x, scat_y, scat_w, scat_h])
    kde_top = fig.add_axes([scat_x, scat_y + scat_h + 0.012, scat_w, kde_top_h])
    kde_right = fig.add_axes([scat_x + scat_w + 0.015, scat_y, kde_right_w, scat_h])

    # (C, D) Bottom bar charts (generous gap below panel B x-axis label)
    bar_y = 0.075
    bar_h = 0.175
    bar_w = 0.345
    clustered = fig.add_axes([0.125, bar_y, bar_w, bar_h])
    counted = fig.add_axes([0.625, bar_y, bar_w, bar_h])

    # --- Draw (A) gallery ---
    pad, bands = 6, []
    for band_rows, name in zip(np.array_split(sheet, len(SHAPES), axis=0), SHAPES, strict=True):
        filled = np.nonzero(band_rows.any(axis=1))[0]
        if len(filled) == 0:
            band = band_rows[: min(len(band_rows), 2 * pad)]
        else:
            band = band_rows[max(0, filled[0] - pad) : filled[-1] + pad]
        tinted = np.ones(band.shape + (3,))
        tinted[band > 0] = mcolors.to_rgb(SHAPE_COLORS[name])
        bands.append(tinted)
    rgb = np.concatenate(bands, axis=0)
    columns = np.nonzero((rgb < 1).any(axis=(0, 2)))[0]
    if len(columns) > 0:
        rgb = rgb[:, max(0, columns[0] - pad) : columns[-1] + pad]
    gallery.imshow(rgb, interpolation="nearest", aspect="equal")
    gallery.set_axis_off()
    height, span = rgb.shape[:2]
    margin = height * 0.24
    gallery.set_ylim(height + margin, -0.5)
    bar = 10 / PIXEL_SIZE_UM
    gallery.plot([span - bar, span], [height + margin * 0.38] * 2, color=str(apc.charcoal), lw=3)
    gallery.text(
        span - bar / 2,
        height + margin * 0.56,
        "10 μm",
        ha="center",
        va="top",
        **pf.NUMBER_NOTE,
    )
    edges = np.cumsum([0] + [b.shape[0] for b in bands])
    for i, name in enumerate(SHAPES):
        ymid = (edges[i] + edges[i + 1]) / 2
        gallery.plot(
            [-span * 0.022],
            [ymid],
            marker="o",
            ms=8.5,
            color=SHAPE_COLORS[name],
            markeredgecolor=SHAPE_EDGES[name],
            markeredgewidth=0.9 if name == "triradiate" else 0.0,
            ls="none",
            clip_on=False,
        )
        gallery.text(
            -span * 0.042,
            ymid,
            SHAPE_DISPLAY[name],
            va="center",
            ha="right",
            fontsize=15,
            fontweight="regular",
            color=str(apc.black),
        )

    # --- Draw (B) scatter + marginal densities ---
    handles = []
    for name in SHAPES:
        block = cells[cells["shape"] == name]
        scatter.scatter(
            block.aspect_ratio,
            block.solidity,
            s=14,
            alpha=0.35,
            linewidths=0.35 if name == "triradiate" else 0.0,
            edgecolors=SHAPE_EDGES[name] if name == "triradiate" else "none",
            color=SHAPE_COLORS[name],
        )
        handles.append(
            pf.swatch(
                SHAPE_COLORS[name],
                SHAPE_DISPLAY[name],
                kind="dot",
                ms=8,
                markeredgecolor=SHAPE_EDGES[name],
                markeredgewidth=0.9 if name == "triradiate" else 0.0,
            )
        )
    scatter.set_xlabel("Aspect ratio (major / minor)", labelpad=6)
    scatter.set_ylabel("Solidity (area / convex hull area)", labelpad=6)
    scatter.set_xlim(*ASPECT_LIMITS)
    scatter.set_ylim(*SOLIDITY_LIMITS)
    apc.mpl.style_plot(scatter, monospaced_axes="both")
    pf.key(
        scatter,
        handles=handles,
        title="Morphotype",
        loc="lower right",
        bbox_to_anchor=(0.985, 0.03),
    )

    # Marginal KDEs by medium
    xs = np.linspace(*ASPECT_LIMITS, 300)
    ys = np.linspace(*SOLIDITY_LIMITS, 300)
    med_styles = [
        (MEDIA[0], str(apc.crow), "-", 0.14, "F/2"),
        (MEDIA[1], str(apc.terracotta), "--", 0.14, "F/2 + peptone + YE"),
    ]
    med_handles = []
    for med, col, ls, alpha, short_lbl in med_styles:
        sub = cells[cells.medium == med]
        lbl = f"{short_lbl} (n = {len(sub)})"
        kx = gaussian_kde(sub.aspect_ratio)(xs)
        ky = gaussian_kde(sub.solidity)(ys)
        kde_top.plot(xs, kx, color=col, ls=ls, lw=1.8)
        kde_top.fill_between(xs, 0, kx, color=col, alpha=alpha)
        kde_right.plot(ky, ys, color=col, ls=ls, lw=1.8)
        kde_right.fill_betweenx(ys, 0, ky, color=col, alpha=alpha)
        med_handles.append(pf.swatch(col, lbl, kind="line", ls=ls, lw=1.8))

    kde_top.set_xlim(*ASPECT_LIMITS)
    kde_top.set_ylim(bottom=0)
    kde_top.set_xticks([])
    kde_top.set_yticks([])
    for s in ("top", "right", "left"):
        kde_top.spines[s].set_visible(False)
    kde_top.spines["bottom"].set_color(str(apc.chateau))
    kde_top.set_ylabel("Density", labelpad=6, fontsize=14, color=str(apc.charcoal))
    pf.key(
        kde_top,
        handles=med_handles,
        loc="upper right",
        bbox_to_anchor=(1.0, 1.42),
        ncol=2,
        columnspacing=1.2,
        handletextpad=0.5,
    )

    kde_right.set_ylim(*SOLIDITY_LIMITS)
    kde_right.set_xlim(left=0)
    kde_right.set_xticks([])
    kde_right.set_yticks([])
    for s in ("top", "right", "bottom"):
        kde_right.spines[s].set_visible(False)
    kde_right.spines["left"].set_color(str(apc.chateau))
    kde_right.set_xlabel("Density", labelpad=6, fontsize=14, color=str(apc.charcoal))

    # --- Draw (C, D) bar charts ---
    counts = pd.crosstab(cells.medium, cells["shape"]).reindex(
        index=MEDIA, columns=list(SHAPES), fill_value=0
    )
    seg_by_field = pd.crosstab([cells.medium, cells.file], cells["shape"]).reindex(
        columns=list(SHAPES), fill_value=0
    )
    panels = (
        (clustered, counts, seg_by_field, list(SHAPES), "Segmented"),
        (counted, hand, hand_by_field, list(HAND_SHAPES), "Hand count"),
    )
    for ax, table, field_table, names, facet_label in panels:
        totals = table.sum(axis=1)
        field_pct = field_table.div(field_table.sum(axis=1), axis=0) * 100.0
        width_bar = 0.25
        offsets = (np.arange(len(names)) - (len(names) - 1) / 2) * width_bar
        for offset, name in zip(offsets, names, strict=True):
            values = [100 * table.loc[m, name] / totals[m] for m in MEDIA]
            x = np.arange(len(MEDIA)) + offset
            ax.bar(
                x,
                values,
                width=width_bar,
                color=SHAPE_COLORS[name],
                edgecolor=SHAPE_EDGES[name] if name == "triradiate" else "none",
                linewidth=0.7 if name == "triradiate" else 0.0,
                alpha=0.82,
                zorder=2,
            )
            for xi, value, medium in zip(x, values, MEDIA, strict=True):
                pts = field_pct.xs(medium, level="medium")[name].sort_index().to_numpy()
                x_pts = xi + np.linspace(-0.065, 0.065, len(pts))
                ax.scatter(
                    x_pts,
                    pts,
                    s=19,
                    facecolor="white",
                    edgecolor=str(apc.charcoal),
                    linewidths=0.85,
                    zorder=4,
                )
                top_y = max(value, float(np.max(pts)))
                ax.text(
                    xi,
                    top_y + 3.2,
                    f"{int(table.loc[medium, name])}",
                    ha="center",
                    va="bottom",
                    **pf.NUMBER_NOTE,
                )
        tick_labels = [
            f"F/2\nn = {int(totals[MEDIA[0]])}",
            f"F/2 + peptone\n+ yeast extract\nn = {int(totals[MEDIA[1]])}",
        ]
        ax.set_xticks(range(len(MEDIA)))
        ax.set_xticklabels(tick_labels)
        ax.set_ylabel("Cells (%)")
        ax.set_ylim(0, 118)
        ax.text(
            0.5,
            1.04,
            facet_label,
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=15,
            fontweight="medium",
            color=str(apc.black),
        )
        apc.mpl.style_plot(ax, monospaced_axes="y", categorical_axes="x")

    # Panel letters (38 pt chateau)
    pf.panel_letter(gallery, "A", dx=-175, dy=6)
    pf.panel_letter(kde_top, "B", dx=-105, dy=8)
    pf.panel_letter(clustered, "C", dx=-90, dy=12)
    pf.panel_letter(counted, "D", dx=-90, dy=12)

    drawn = draw_mask_markers(
        scatter,
        cells,
        outlines,
        frame_pt=(scat_w * fig_w_px, scat_h * fig_h_px),
    )
    print(f"panel B: {len(cells)} cells, {drawn} drawn as their own mask outline")
    save_figure(fig, OUT_PNG, png_background="white")
    print(f"wrote {OUT_PNG}, {OUT_PNG.with_suffix('.svg')}, and {OUT_PNG.with_suffix('.pdf')}")


if __name__ == "__main__":
    main()
