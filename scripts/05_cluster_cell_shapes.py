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
import math
import warnings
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
from phaeo_pleo.labels import (
    EXCLUDE,
    EXCLUDE_GEOMETRY,
    FORCE_TRIRADIATE,
    FORCE_TRIRADIATE_GEOMETRY,
    SHAPES,
    filter_kept,
    load_kept,
    normalize_shape_columns,
)
from phaeo_pleo.shape import crop_of, measure_mask, outline


def _validate_label_mask(mask: np.ndarray, path: Path) -> np.ndarray:
    if mask.ndim != 2:
        raise ValueError(f"Expected 2D label mask in {path}, got shape {mask.shape}")
    if not np.issubdtype(mask.dtype, np.integer):
        raise ValueError(f"Expected integer label mask dtype in {path}, got {mask.dtype}")
    return mask


def load_mask(name: str) -> np.ndarray:
    mask_path = RESULTS / "masks" / f"{name}.tif"
    if not mask_path.exists():
        raise FileNotFoundError(
            f"Missing segmentation label TIFF {mask_path}. "
            "Run scripts/04_segment_brightfield_cells.py (or `make segment` / `make masks`) first."
        )
    return _validate_label_mask(tifffile.imread(mask_path), mask_path)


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
    pairs = set(zip(left, right, strict=True))
    return len(pairs) == len(set(left)) == len(set(right))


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
        old_path = DATA / "original_masks" / f"{name}.npy"
        if not old_path.exists():
            raise FileNotFoundError(
                f"Missing original first-draft mask {old_path} required for review carryover."
            )
        old = _validate_label_mask(np.load(old_path, allow_pickle=False), old_path)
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
    """Tile a random draw of post-QC masks per final shape (fixed seed) from two fields."""
    pools = {shape: [] for shape in SHAPES}
    for name in ("105518_F2+Peptone_YeastExtract_SW_001", "105518_F2_SW_001"):
        mask = load_mask(name)
        field_cells = cells[cells.file == name]
        for shape in SHAPES:
            for row in field_cells[field_cells["shape"] == shape].itertuples():
                crop = crop_of(mask, row)
                if max(crop.shape) <= tile:
                    pools[shape].append(crop)
    rng = np.random.default_rng(3)
    sheet = np.zeros((len(SHAPES) * tile, per_row * tile))
    for r, shape in enumerate(SHAPES):
        pool = pools[shape]
        for c, pick in enumerate(rng.choice(len(pool), min(per_row, len(pool)), replace=False)):
            crop = pool[pick]
            top = r * tile + (tile - crop.shape[0]) // 2
            left = c * tile + (tile - crop.shape[1]) // 2
            sheet[top : top + crop.shape[0], left : left + crop.shape[1]] = crop
    return sheet


def verify_pre_qc_against_reference(
    cells: pd.DataFrame,
    ref_path: Path = DATA / "shape" / "cell_clusters.csv",
    area_tol_px: float = 1.0,
    centroid_tol_px: float = 3.0,
    skip: bool = False,
) -> int:
    """Verify regenerated pre-QC masks match the reference segmentation IDs and counts.

    Returns the expected post-QC kept cell count from ``ref_path``.
    """
    if not ref_path.exists():
        raise FileNotFoundError(f"Missing reference cluster table {ref_path}")
    ref = normalize_shape_columns(pd.read_csv(ref_path))
    expected_kept = len(filter_kept(ref))

    problems: list[str] = []
    if len(cells) != len(ref):
        problems.append(f"pre-QC cell count is {len(cells)}, expected {len(ref)}")

    cell_areas = {(r.file, int(r.cell_id)): float(r.area_px) for r in cells.itertuples()}
    ref_areas = {(r.file, int(r.cell_id)): float(r.area_px) for r in ref.itertuples()}
    has_centroids = {"centroid_y", "centroid_x"}.issubset(cells.columns)
    cell_centroids = (
        {
            (r.file, int(r.cell_id)): (float(r.centroid_y), float(r.centroid_x))
            for r in cells.itertuples()
        }
        if has_centroids
        else {}
    )

    for label_name, keys, geom_refs in (
        ("EXCLUDE", sorted(EXCLUDE), EXCLUDE_GEOMETRY),
        ("FORCE_TRIRADIATE", sorted(FORCE_TRIRADIATE), FORCE_TRIRADIATE_GEOMETRY),
    ):
        missing = [k for k in keys if k not in cell_areas]
        if missing:
            problems.append(f"missing {label_name} ID(s): {missing}")
        area_mismatches = [
            (k, cell_areas[k], ref_areas[k])
            for k in keys
            if k in cell_areas
            and k in ref_areas
            and abs(cell_areas[k] - ref_areas[k]) > area_tol_px
        ]
        if area_mismatches:
            problems.append(
                f"{label_name} area_px differs from {ref_path.name} by > {area_tol_px} px: "
                f"{area_mismatches}"
            )
        if has_centroids:
            centroid_mismatches = []
            for k in keys:
                if k in cell_centroids and k in geom_refs:
                    cy, cx = cell_centroids[k]
                    ref_cy, ref_cx, _ref_area = geom_refs[k]
                    dist = math.hypot(cy - ref_cy, cx - ref_cx)
                    if dist > centroid_tol_px:
                        centroid_mismatches.append((k, round(dist, 2)))
            if centroid_mismatches:
                problems.append(
                    f"{label_name} centroid differs from reference by > {centroid_tol_px} px: "
                    f"{centroid_mismatches}"
                )

    if problems:
        message = (
            "Regenerated mask label IDs shifted relative to the reference segmentation "
            f"{ref_path} ({'; '.join(problems)}). This usually reflects a Cellpose/PyTorch "
            "version difference or hardware/device difference (the reference segmentation "
            "used Cellpose-SAM v4.0.6 on Modal cloud GPUs, whereas `make segment` runs locally "
            "on CPU/MPS/CUDA). Refusing to silently apply manual EXCLUDE/FORCE_TRIRADIATE "
            "labels to shifted IDs; pass --skip-qc-check (or QC_FLAGS=--skip-qc-check when "
            "running via Make) to override with a warning if you intentionally re-segmented "
            "locally or with custom settings."
        )
        if skip:
            warnings.warn(message, RuntimeWarning, stacklevel=2)
        else:
            raise RuntimeError(message)

    return expected_kept


def verify_post_qc_count(kept: pd.DataFrame, expected_kept: int, skip: bool = False) -> None:
    """Verify the post-QC kept count matches the reference (424 cells)."""
    if len(kept) != expected_kept:
        message = (
            f"Post-QC cell count is {len(kept)}, expected {expected_kept} relative to "
            "data/shape/cell_clusters.csv; regenerated mask label IDs shifted. "
            "Pass --skip-qc-check (or QC_FLAGS=--skip-qc-check when running via Make) "
            "to override with a warning."
        )
        if skip:
            warnings.warn(message, RuntimeWarning, stacklevel=2)
        else:
            raise RuntimeError(message)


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
    parser.add_argument(
        "--skip-qc-check",
        action="store_true",
        help=(
            "Warn instead of failing if regenerated masks differ from "
            "data/shape/cell_clusters.csv (use when intentionally re-segmenting)"
        ),
    )
    args = parser.parse_args()
    if args.from_table:
        out_path = args.out
        out_path.parent.mkdir(parents=True, exist_ok=True)
        kept = load_kept()
        kept.to_csv(out_path, index=False)
        print(f"wrote {len(kept)} post-QC cells to {out_path}")
        return

    cells = load_cells()
    expected_kept = verify_pre_qc_against_reference(cells, skip=args.skip_qc_check)
    cells = carry_review(cluster(cells))
    kept = filter_kept(cells, match_by_geometry=args.skip_qc_check)
    verify_post_qc_count(kept, expected_kept, skip=args.skip_qc_check)

    RESULTS.mkdir(parents=True, exist_ok=True)
    cells.to_csv(RESULTS / "cell_clusters.csv", index=False)
    kept.to_csv(RESULTS / "cell_clusters_postQC.csv", index=False)
    save_outlines(cells)
    np.save(RESULTS / "cluster_crops.npy", crop_examples(kept))
    print(
        f"\nwrote {RESULTS / 'cell_clusters.csv'}, cell_clusters_postQC.csv, "
        "cell_outlines.npz, cluster_crops.npy"
    )


if __name__ == "__main__":
    main()
