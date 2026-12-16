"""Shape labels used by Figures 3 and 4, after the brightfield check.

Twelve masks cover two or more cells, or no cell, and are left out. Triradiate
is a three-armed cell, including eight whose third arm was too short for the
peak counter and two whose fourth peak was another object touching an arm.
Oval-like and fusiform-like remain the cluster names for the other cells.

The post-QC 424-row table produced by ``filter_kept()`` is also committed directly
as ``data/shape/cell_clusters_postQC.csv`` (with ``morphotype`` holding the raw
k-means label and ``shape`` holding the final post-QC label).
"""

from __future__ import annotations
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from phaeo_pleo.config import DATA

# (file, cell_id) pairs below index the reference Cellpose-SAM v4.0.6 Modal
# cloud-GPU segmentation summarized in data/shape/cell_clusters.csv.
EXCLUDE = {
    ("105518_F2_SW_001", 12),
    ("105518_F2_SW_001", 18),
    ("105518_F2_SW_001", 22),
    ("105518_F2_SW_002", 62),
    ("105518_F2_SW_003", 3),
    ("105518_F2_SW_003", 4),
    ("105518_F2_SW_003", 33),
    ("105518_F2_SW_003", 40),
    ("105518_F2_SW_003", 55),
    ("105518_F2_SW_003", 57),
    ("105518_F2_SW_004", 103),
    ("105518_F2+Peptone_YeastExtract_SW_002", 7),
}
FORCE_TRIRADIATE = {
    ("105518_F2_SW_001", 8),
    ("105518_F2_SW_002", 18),
    ("105518_F2_SW_002", 23),
    ("105518_F2+Peptone_YeastExtract_SW_002", 16),
    ("105518_F2+Peptone_YeastExtract_SW_003", 11),
    ("105518_F2+Peptone_YeastExtract_SW_003", 20),
    ("105518_F2+Peptone_YeastExtract_SW_004", 8),
    ("105518_F2+Peptone_YeastExtract_SW_005", 14),
    ("105518_F2+Peptone_YeastExtract_SW_005", 15),
    ("105518_F2+Peptone_YeastExtract_SW_005", 21),
}

# Exact (centroid_y, centroid_x, area_px) signatures for the 22 overrides above,
# verified from the 436/436 mask match against data/shape/cell_clusters.csv.
# Used when re-segmenting with --skip-qc-check so shifted label IDs match by geometry.
EXCLUDE_GEOMETRY: dict[tuple[str, int], tuple[float, float, int]] = {
    ("105518_F2+Peptone_YeastExtract_SW_002", 7): (428.6, 1033.5, 1477),
    ("105518_F2_SW_001", 12): (473.4, 1416.2, 1198),
    ("105518_F2_SW_001", 18): (578.3, 2036.5, 1639),
    ("105518_F2_SW_001", 22): (782.4, 1556.2, 2362),
    ("105518_F2_SW_002", 62): (2251.1, 336.8, 1444),
    ("105518_F2_SW_003", 3): (50.4, 391.6, 794),
    ("105518_F2_SW_003", 4): (86.1, 858.0, 1168),
    ("105518_F2_SW_003", 33): (1350.6, 979.4, 1648),
    ("105518_F2_SW_003", 40): (1534.0, 1355.5, 1418),
    ("105518_F2_SW_003", 55): (1854.8, 591.6, 1368),
    ("105518_F2_SW_003", 57): (1889.2, 622.6, 1843),
    ("105518_F2_SW_004", 103): (1687.6, 1343.2, 1256),
}
FORCE_TRIRADIATE_GEOMETRY: dict[tuple[str, int], tuple[float, float, int]] = {
    ("105518_F2+Peptone_YeastExtract_SW_002", 16): (945.5, 2027.0, 1172),
    ("105518_F2+Peptone_YeastExtract_SW_003", 11): (552.8, 770.2, 1642),
    ("105518_F2+Peptone_YeastExtract_SW_003", 20): (1283.5, 1876.2, 875),
    ("105518_F2+Peptone_YeastExtract_SW_004", 8): (385.8, 939.0, 1656),
    ("105518_F2+Peptone_YeastExtract_SW_005", 14): (1294.2, 541.2, 1037),
    ("105518_F2+Peptone_YeastExtract_SW_005", 15): (1320.1, 562.1, 845),
    ("105518_F2+Peptone_YeastExtract_SW_005", 21): (1837.6, 735.7, 1530),
    ("105518_F2_SW_001", 8): (399.4, 635.6, 1430),
    ("105518_F2_SW_002", 18): (618.5, 283.8, 2585),
    ("105518_F2_SW_002", 23): (893.3, 339.0, 2547),
}
SHAPES = ("oval-like", "fusiform-like", "triradiate")

SHAPE_COLUMN_ALIASES = {
    "primary_area": "area_px",
    "primary_solidity": "solidity",
    "primary_circularity": "circularity",
    "primary_aspect_ratio": "aspect_ratio",
    "primary_extent": "extent",
    "primary_eccentricity": "eccentricity",
}


def normalize_shape_columns(cells: pd.DataFrame) -> pd.DataFrame:
    """Ensure both unprefixed and ``primary_*`` shape descriptor columns exist."""
    cells = cells.copy()
    for prefixed, unprefixed in SHAPE_COLUMN_ALIASES.items():
        if unprefixed not in cells.columns and prefixed in cells.columns:
            cells[unprefixed] = cells[prefixed]
        elif prefixed not in cells.columns and unprefixed in cells.columns:
            cells[prefixed] = cells[unprefixed]
    return cells


def match_overrides_by_geometry(
    cells: pd.DataFrame,
    max_dist_px: float = 15.0,
    max_area_rel_diff: float = 0.35,
) -> tuple[set[tuple[str, int]], set[tuple[str, int]]]:
    """Match ``EXCLUDE`` and ``FORCE_TRIRADIATE`` cells by centroid and area.

    Returns ``(exclude_keys, force_triradiate_keys)`` keyed by ``(file, cell_id)``
    of the input ``cells`` table. Falls back to an empty match for any reference
    cell whose centroid/area is not found within tolerance.
    """
    if "centroid_y" not in cells.columns or "centroid_x" not in cells.columns:
        raise ValueError("match_overrides_by_geometry requires 'centroid_y' and 'centroid_x'")

    norm = normalize_shape_columns(cells)
    claimed: set[tuple[str, int]] = set()

    def _match_group(
        group_name: str, refs: dict[tuple[str, int], tuple[float, float, int]]
    ) -> set[tuple[str, int]]:
        matched: set[tuple[str, int]] = set()
        missing: list[tuple[str, int]] = []
        for ref_key, (cy, cx, ref_area) in refs.items():
            file_name, _ = ref_key
            sub = norm[norm["file"] == file_name]
            if sub.empty:
                missing.append(ref_key)
                continue
            dists = np.hypot(sub["centroid_y"] - cy, sub["centroid_x"] - cx)
            rel_area = (sub["area_px"] - ref_area).abs() / ref_area
            candidates = sub[(dists <= max_dist_px) & (rel_area <= max_area_rel_diff)]
            if candidates.empty:
                missing.append(ref_key)
                continue
            for idx in dists.loc[candidates.index].sort_values().index:
                cand_key = (file_name, int(norm.loc[idx, "cell_id"]))
                if cand_key not in claimed:
                    claimed.add(cand_key)
                    matched.add(cand_key)
                    break
            else:
                missing.append(ref_key)
        if missing:
            warnings.warn(
                f"Geometric matching for {group_name} found no mask within {max_dist_px:.0f} px "
                f"and {max_area_rel_diff:.0%} area for {len(missing)}/{len(refs)} reference "
                f"cell(s): {missing}",
                RuntimeWarning,
                stacklevel=3,
            )
        return matched

    exclude_keys = _match_group("EXCLUDE", EXCLUDE_GEOMETRY)
    force_keys = _match_group("FORCE_TRIRADIATE", FORCE_TRIRADIATE_GEOMETRY)
    return exclude_keys, force_keys


def assign_shape(cells: pd.DataFrame, match_by_geometry: bool = False) -> pd.DataFrame:
    """Add a final post-QC shape column right after morphotype.

    Excluded masks are labeled 'excluded'. When ``match_by_geometry`` is True and
    ``centroid_y`` / ``centroid_x`` are present, ``EXCLUDE`` and
    ``FORCE_TRIRADIATE`` are matched by centroid and area rather than raw ``cell_id``.
    """
    cells = cells.copy()
    if match_by_geometry and {"centroid_y", "centroid_x"}.issubset(cells.columns):
        exclude_keys, force_keys = match_overrides_by_geometry(cells)
    else:
        exclude_keys, force_keys = EXCLUDE, FORCE_TRIRADIATE

    labels = []
    for row in cells.itertuples():
        key = (row.file, int(row.cell_id))
        if key in exclude_keys:
            labels.append("excluded")
        elif key in force_keys or row.n_arms == 3:
            labels.append("triradiate")
        elif row.morphotype == "fusiform-like":
            labels.append("fusiform-like")
        else:
            labels.append("oval-like")
    if "shape" in cells.columns:
        cells["shape"] = labels
    elif "morphotype" in cells.columns:
        cells.insert(cells.columns.get_loc("morphotype") + 1, "shape", labels)
    else:
        cells["shape"] = labels
    return cells


def filter_kept(cells: pd.DataFrame, match_by_geometry: bool = False) -> pd.DataFrame:
    """Apply post-QC shape labels and drop excluded masks."""
    labeled = assign_shape(cells, match_by_geometry=match_by_geometry)
    return labeled[labeled["shape"] != "excluded"].copy()


def _shape_dir(source_dir: Path) -> Path:
    return source_dir / "shape" if source_dir.resolve() == DATA.resolve() else source_dir


def load_kept(source_dir: Path = DATA) -> pd.DataFrame:
    """Load pre-QC ``cell_clusters.csv``, apply post-QC labels, and drop excluded masks."""
    base = _shape_dir(source_dir)
    raw = pd.read_csv(base / "cell_clusters.csv")
    kept = filter_kept(raw)
    print(f"kept {len(kept)} of {len(raw)} cells")
    print(pd.crosstab(kept.medium, kept["shape"]).reindex(columns=list(SHAPES)).to_string())
    return kept


def load_post_qc(source_dir: Path = DATA) -> pd.DataFrame:
    """Load post-QC cells from ``cell_clusters_postQC.csv`` (or filter ``cell_clusters.csv``).

    Normalizes shape descriptor column names so both unprefixed (e.g. ``circularity``)
    and ``primary_*`` (e.g. ``primary_circularity``) inputs work identically.
    """
    base = _shape_dir(source_dir)
    post_qc_path = base / "cell_clusters_postQC.csv"
    if post_qc_path.exists():
        raw = pd.read_csv(post_qc_path)
        if "shape" in raw.columns:
            kept = raw[raw["shape"] != "excluded"].copy()
        else:
            kept = filter_kept(raw)
        print(f"loaded {len(kept)} post-QC cells from {post_qc_path}")
        print(pd.crosstab(kept.medium, kept["shape"]).reindex(columns=list(SHAPES)).to_string())
        return normalize_shape_columns(kept)
    return normalize_shape_columns(load_kept(source_dir))
