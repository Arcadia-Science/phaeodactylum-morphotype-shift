"""Per-cell shape descriptors measured directly from a Cellpose label image."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.ndimage import binary_fill_holes, distance_transform_edt
from scipy.signal import find_peaks
from skimage.filters import gaussian
from skimage.measure import find_contours, regionprops

from .config import ARM_BINS, ARM_PROMINENCE, PIXEL_AREA_UM2, PIXEL_SIZE_UM


def radial_profile(crop: np.ndarray, bins: int = ARM_BINS, sigma: float = 1.0):
    """Distance from the centroid out to the boundary as a function of angle.

    Normalized by its own mean so it describes shape alone, and smoothed circularly so
    the pixel staircase doesn't register as structure. Returns None when the mask is too
    small or ragged to fill half of the angular bins.
    """
    crop = binary_fill_holes(crop)
    contours = find_contours(gaussian(np.pad(crop.astype(float), 3), sigma), 0.5)
    if not contours:
        return None
    points = max(contours, key=len) - 3
    centre = np.argwhere(crop).astype(float).mean(axis=0)
    delta = points - centre
    radius = np.hypot(delta[:, 0], delta[:, 1])
    angle = np.arctan2(delta[:, 1], delta[:, 0])
    index = ((angle + np.pi) / (2 * np.pi) * bins).astype(int) % bins
    profile = np.zeros(bins)
    for i, r in zip(index, radius, strict=True):
        profile[i] = max(profile[i], r)
    filled = profile > 0
    if filled.sum() < bins // 2:
        return None
    positions = np.arange(bins)
    profile = np.interp(positions, positions[filled], profile[filled], period=bins)
    kernel = np.ones(9) / 9
    profile = np.convolve(np.r_[profile, profile, profile], kernel, mode="same")[bins : 2 * bins]
    return profile / profile.mean()


def arm_count(crop: np.ndarray, prominence: float = ARM_PROMINENCE) -> int:
    """Number of arms: peaks in the radial profile.

    Solidity asks how deep the gaps between arms are, so it misses a triradiate cell
    lying at an angle; counting tips still gives three for that cell. A spindle gives
    two and a compact oval one.
    """
    profile = radial_profile(crop)
    if profile is None:
        return 0
    peaks, _ = find_peaks(np.r_[profile, profile, profile], prominence=prominence, height=1.0)
    return int(((peaks >= ARM_BINS) & (peaks < 2 * ARM_BINS)).sum())


def thickness_px(crop: np.ndarray) -> float:
    """Width of the widest disc that fits inside the mask: twice the largest distance
    from an interior pixel to the boundary. Separates a clump of touching cells from a
    large single cell, which is thin everywhere."""
    return 2 * distance_transform_edt(np.pad(binary_fill_holes(crop), 1)).max()


def outline(crop: np.ndarray, pad: int = 4, sigma: float = 1.0) -> np.ndarray:
    """Closed outline rotated so the long axis runs left to right, scaled so the longest
    dimension is 1. Removes orientation and size but leaves shape untouched."""
    padded = np.pad(crop.astype(float), pad)
    contours = find_contours(gaussian(padded, sigma), 0.5)
    if not contours:
        return np.empty((0, 2))
    points = max(contours, key=len)[:, ::-1] - pad
    pixels = np.argwhere(crop)[:, ::-1].astype(float)
    centre = pixels.mean(axis=0)
    _, _, axes = np.linalg.svd(pixels - centre, full_matrices=False)
    rotated = (points - centre) @ axes.T
    span = rotated.max(axis=0) - rotated.min(axis=0)
    rotated -= (rotated.max(axis=0) + rotated.min(axis=0)) / 2
    return rotated / span.max()


def measure_mask(mask: np.ndarray) -> pd.DataFrame:
    """One row per labeled object with the descriptors used for filtering and clustering."""
    rows = []
    for region in regionprops(mask):
        crop = region.image
        minor = region.axis_minor_length
        major = region.axis_major_length
        rows.append(
            {
                "cell_id": region.label,
                "area_px": region.area,
                "area_um2": region.area * PIXEL_AREA_UM2,
                "solidity": region.solidity,
                "circularity": 4 * np.pi * region.area / (region.perimeter**2 + 1e-10),
                "aspect_ratio": major / (minor + 1e-10),
                "extent": region.extent,
                "eccentricity": region.eccentricity,
                "feret_over_eqd": region.feret_diameter_max / region.equivalent_diameter_area,
                "width_um": minor * PIXEL_SIZE_UM,
                "length_um": major * PIXEL_SIZE_UM,
                "thickness_um": thickness_px(crop) * PIXEL_SIZE_UM,
                "n_arms": arm_count(crop),
                "centroid_y": float(region.centroid[0]),
                "centroid_x": float(region.centroid[1]),
                "bbox_min_y": region.bbox[0],
                "bbox_min_x": region.bbox[1],
                "bbox_max_y": region.bbox[2],
                "bbox_max_x": region.bbox[3],
            }
        )
    return pd.DataFrame(rows)


def crop_of(mask: np.ndarray, row) -> np.ndarray:
    y0, x0, y1, x1 = (
        int(row.bbox_min_y),
        int(row.bbox_min_x),
        int(row.bbox_max_y),
        int(row.bbox_max_x),
    )
    return mask[y0:y1, x0:x1] == int(row.cell_id)
