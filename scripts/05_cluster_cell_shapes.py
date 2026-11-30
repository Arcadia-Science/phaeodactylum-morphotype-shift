"""Filter the segmented objects to single cells and cluster them by shape.

Reads the label TIFFs from scripts/04_segment_brightfield_cells.py, measures every object,
drops debris (narrower than 2.2 um or under 300 pixels) and clumps (thicker than 7.0 um),
clusters the remaining cells with k-means on seven standardized shape descriptors, and names
the clusters from their geometry. Writes:

    results/cell_clusters.csv         all pre-QC clustered masks, with descriptors and morphotype
    results/cell_clusters_postQC.csv  post-QC single cells with final shape labels (Figures 3, 4)
    results/cell_outlines.npz         one normalized outline per cell, for Figure 3B
    results/cluster_crops.npy         example masks per cluster, for Figure 3A

With ``--from-table``, writes ``results/cell_clusters_postQC.csv`` (or ``--out``)
directly from the committed ``data/shape/cell_clusters.csv`` using ``phaeo_pleo.labels``.

If data/original_masks/ and data/three_armed_review.csv are present, the cell-by-cell
review of three-armed cells is carried over to the new masks by mask overlap and the
clustering is scored against it.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
from sklearn.mixture import GaussianMixture
from sklearn.preprocessing import StandardScaler

from phaeo_pleo.config import (
    DATA,
    FEATURES,
    FIELDS,
    MAX_THICKNESS_UM,
    MIN_AREA_PX,
    MIN_WIDTH_UM,
    RESULTS,
)
from phaeo_pleo.labels import filter_kept, load_kept
from phaeo_pleo.shape import crop_of, measure_mask, outline


def load_mask(name: str) -> np.ndarray:
    return tifffile.imread(RESULTS / "masks" / f"{name}.tif")


def load_cells() -> pd.DataFrame:
    frames = []
    for medium, names in FIELDS.items():
        for name in names:
            frame = measure_mask(load_mask(name))
            frame.insert(0, "medium", medium)
            frame.insert(0, "file", name)
            frames.append(frame)
    cells = pd.concat(frames, ignore_index=True)
    print(f"{len(cells)} masks (border-touching masks already removed)")
    narrow = cells.width_um < MIN_WIDTH_UM
    small = cells.area_px < MIN_AREA_PX
    print(f"  {narrow.sum():4d} narrower than {MIN_WIDTH_UM} um")
    print(f"  {(small & ~narrow).sum():4d} more under {MIN_AREA_PX} pixels")
    cells = cells[~narrow & ~small]
    clump = cells.thickness_um > MAX_THICKNESS_UM
    print(f"  {clump.sum():4d} thicker than {MAX_THICKNESS_UM} um (clumps)")
    cells = cells[~clump].copy()
    print(f"  {len(cells):4d} cells kept")
    return cells


def _same_partition(left, right) -> bool:
    return len(set(zip(left, right, strict=True))) == len(set(left))


def cluster(cells: pd.DataFrame, k: int = 3) -> pd.DataFrame:
    scaled = StandardScaler().fit_transform(cells[FEATURES])
    print(f"\n k   GMM BIC   silhouette   (n = {len(cells)})")
    for candidate in range(2, 7):
        bic = GaussianMixture(candidate, random_state=0, n_init=10).fit(scaled).bic(scaled)
        labels = KMeans(candidate, random_state=0, n_init=20).fit_predict(scaled)
        print(f" {candidate}  {bic:8.0f}   {silhouette_score(scaled, labels):.3f}")
    cells = cells.copy()
    cells["cluster"] = KMeans(k, random_state=0, n_init=50).fit_predict(scaled)
    stable = sum(
        _same_partition(
            cells.cluster.values, KMeans(k, random_state=s, n_init=20).fit_predict(scaled)
        )
        for s in range(20)
    )
    print(f"identical partition in {stable} of 20 seeds")
    medians = cells.groupby("cluster")[FEATURES].median()
    triradiate = medians.solidity.idxmin()
    rest = medians.drop(index=triradiate)
    fusiform = rest.aspect_ratio.idxmax()
    oval = rest.drop(index=fusiform).index[0]
    names = {oval: "oval-like", fusiform: "fusiform-like", triradiate: "triradiate-like"}
    cells["morphotype"] = cells.cluster.map(names)
    print("\ncluster medians")
    print(cells.groupby("morphotype")[FEATURES + ["area_um2"]].median().round(3).to_string())
    print("\ncells per medium")
    print(pd.crosstab(cells.medium, cells.morphotype, margins=True).to_string())
    return cells


def carry_review(cells: pd.DataFrame) -> pd.DataFrame:
    """Attach the visual three-armed calls made on the first-draft masks, by overlap."""
    review_path = DATA / "three_armed_review.csv"
    if not review_path.exists() or not (DATA / "original_masks").exists():
        return cells
    review = pd.read_csv(review_path).set_index(["file", "cell_id"])
    calls = pd.Series(index=cells.index, dtype=object)
    for name, block in cells.groupby("file"):
        old = np.load(DATA / "original_masks" / f"{name}.npy", allow_pickle=True)
        new = load_mask(name)
        for index, row in block.iterrows():
            cell = new == row.cell_id
            labels, counts = np.unique(old[cell], return_counts=True)
            counts, labels = counts[labels > 0], labels[labels > 0]
            if not len(labels):
                continue
            best = labels[counts.argmax()]
            union = np.logical_or(cell, old == best).sum()
            if counts.max() / union >= 0.5 and (name, int(best)) in review.index:
                calls[index] = review.loc[(name, int(best)), "three_armed"]
    cells = cells.copy()
    cells["reviewed_three_armed"] = calls
    matched = cells.dropna(subset=["reviewed_three_armed"])
    yes = matched.reviewed_three_armed == "yes"
    called = matched.morphotype == "triradiate-like"
    print(f"\nreview carried over to {len(matched)} of {len(cells)} cells (IoU >= 0.5)")
    if called.sum() and yes.sum():
        precision = (yes & called).sum() / called.sum()
        recall = (yes & called).sum() / yes.sum()
        print(f"triradiate-like vs review: precision {precision:.2f}, recall {recall:.2f}")
    return cells


def save_outlines(cells: pd.DataFrame) -> None:
    store = {}
    for name, block in cells.groupby("file"):
        mask = load_mask(name)
        for row in block.itertuples():
            points = outline(crop_of(mask, row))
            if len(points) >= 8:
                store[f"{name}|{row.cell_id}"] = points.astype(np.float32)
    np.savez_compressed(RESULTS / "cell_outlines.npz", **store)


def crop_examples(cells: pd.DataFrame, per_row: int = 8, tile: int = 160) -> np.ndarray:
    """Tile a random draw of masks per cluster (fixed seed) from two fields."""
    pools = {name: [] for name in cells.morphotype.unique()}
    for name in ("105518_F2+Peptone_YeastExtract_SW_001", "105518_F2_SW_001"):
        mask = load_mask(name)
        for row in cells[cells.file == name].itertuples():
            crop = crop_of(mask, row)
            if max(crop.shape) <= tile:
                pools[row.morphotype].append(crop)
    order = ["oval-like", "fusiform-like", "triradiate-like"]
    rng = np.random.default_rng(3)
    sheet = np.zeros((len(order) * tile, per_row * tile))
    for r, name in enumerate(order):
        pool = pools[name]
        for c, pick in enumerate(rng.choice(len(pool), min(per_row, len(pool)), replace=False)):
            crop = pool[pick]
            top = r * tile + (tile - crop.shape[0]) // 2
            left = c * tile + (tile - crop.shape[1]) // 2
            sheet[top : top + crop.shape[0], left : left + crop.shape[1]] = crop
    return sheet


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--from-table",
        action="store_true",
        help=(
            "Write post-QC cells from the committed data/shape/cell_clusters.csv "
            "without re-clustering masks"
        ),
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=RESULTS / "cell_clusters_postQC.csv",
        help="Output CSV path when --from-table is set (default: results/cell_clusters_postQC.csv)",
    )
    args = parser.parse_args()
    if args.from_table:
        out_path = args.out
        out_path.parent.mkdir(parents=True, exist_ok=True)
        kept = load_kept()
        kept.to_csv(out_path, index=False)
        print(f"wrote {len(kept)} post-QC cells to {out_path}")
        return

    RESULTS.mkdir(parents=True, exist_ok=True)
    cells = carry_review(cluster(load_cells()))
    cells.to_csv(RESULTS / "cell_clusters.csv", index=False)
    kept = filter_kept(cells)
    kept.to_csv(RESULTS / "cell_clusters_postQC.csv", index=False)
    save_outlines(cells)
    np.save(RESULTS / "cluster_crops.npy", crop_examples(cells))
    print(
        f"\nwrote {RESULTS / 'cell_clusters.csv'}, cell_clusters_postQC.csv, "
        "cell_outlines.npz, cluster_crops.npy"
    )


if __name__ == "__main__":
    main()
