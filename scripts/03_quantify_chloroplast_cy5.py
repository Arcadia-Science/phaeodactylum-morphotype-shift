"""Segment chloroplasts on the Cy5 channel of the two-channel snapshots and measure intensity.

Implements the chloroplast segmentation reported in the pub: each raw two-channel ND2
snapshot's Cy5 plane ("Cy5 BP") is contrast-equalized with CLAHE (clip limit 0.03),
background-subtracted with a white top-hat filter (15-pixel [2.4 μm] disk), thresholded
with Otsu's method, cleaned of objects and holes smaller than 20 pixels (0.53 μm²), and
labeled. Chloroplast masks 5–15 μm in equivalent diameter are retained, and mean Cy5
intensity is measured on the raw Cy5 plane.

Usage:
    python scripts/03_quantify_chloroplast_cy5.py               # segment raw ND2s in data/raw/
    python scripts/03_quantify_chloroplast_cy5.py --from-table  # summarize committed table
"""

from __future__ import annotations
import argparse
import inspect
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from skimage import exposure, filters, measure, morphology

from phaeo_pleo.config import (
    CY5_FIELDS,
    DATA,
    MEDIA,
    PIXEL_SIZE_UM,
    RAW,
    RESULTS,
    resolve_raw_path,
)

MIN_DIAMETER_UM = 5.0
MAX_DIAMETER_UM = 15.0
COMMITTED_CSV = DATA / "chloroplast_cy5_intensity.csv"
OUT_CSV = RESULTS / "chloroplast_cy5_intensity.csv"


def _clean_binary(binary: np.ndarray, min_pixels: int = 20) -> np.ndarray:
    if "max_size" in inspect.signature(morphology.remove_small_objects).parameters:
        binary = morphology.remove_small_objects(binary, max_size=min_pixels - 1)
        return morphology.remove_small_holes(binary, max_size=min_pixels - 1)
    binary = morphology.remove_small_objects(binary, min_size=min_pixels)
    return morphology.remove_small_holes(binary, area_threshold=min_pixels)


def cy5_plane(path: Path) -> np.ndarray:
    import nd2

    with nd2.ND2File(str(path)) as handle:
        names = [c.channel.name for c in handle.metadata.channels]
        return handle.asarray()[names.index("Cy5 BP")]


def segment_cy5(image: np.ndarray) -> pd.DataFrame:
    equalized = exposure.equalize_adapthist(image, clip_limit=0.03)
    background_free = morphology.white_tophat(equalized, morphology.disk(15))
    binary = background_free > filters.threshold_otsu(background_free)
    binary = _clean_binary(binary, min_pixels=20)
    labels = measure.label(binary)
    lo = (MIN_DIAMETER_UM / PIXEL_SIZE_UM) ** 2 * np.pi / 4
    hi = (MAX_DIAMETER_UM / PIXEL_SIZE_UM) ** 2 * np.pi / 4
    rows = [
        {
            "label": p.label,
            "area": p.area * PIXEL_SIZE_UM**2,
            "perimeter": p.perimeter * PIXEL_SIZE_UM,
            "mean_intensity": p.intensity_mean,
            "equivalent_diameter": p.equivalent_diameter_area * PIXEL_SIZE_UM,
        }
        for p in measure.regionprops(labels, intensity_image=image)
        if lo <= p.area <= hi
    ]
    return pd.DataFrame(rows)


def segment_all(raw_dir: Path) -> pd.DataFrame:
    frames = []
    for _medium, names in CY5_FIELDS.items():
        for name in names:
            nd2_path = resolve_raw_path(f"{name}.nd2", raw_dir)
            if not nd2_path.exists():
                raise FileNotFoundError(
                    f"Missing raw Cy5 snapshot {name}.nd2 in {raw_dir}. "
                    "Download the BioImage Archive files with scripts/01_download_raw_data.py "
                    "or pass --from-table to summarize data/chloroplast_cy5_intensity.csv."
                )
            frame = segment_cy5(cy5_plane(nd2_path))
            frame.insert(0, "file", name)
            frames.append(frame)
    table = pd.concat(frames, ignore_index=True)
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUT_CSV, index=False)
    print(f"wrote {len(table)} chloroplasts to {OUT_CSV}")
    return table


def summarize(table: pd.DataFrame) -> None:
    medium = table.file.map(lambda name: MEDIA[1] if "Peptone" in name else MEDIA[0])
    reference = float(table.loc[medium == MEDIA[0], "mean_intensity"].median())
    relative = table.mean_intensity / reference
    f2 = relative.loc[medium == MEDIA[0]].to_numpy()
    supp = relative.loc[medium == MEDIA[1]].to_numpy()
    for med, vals in ((MEDIA[0], f2), (MEDIA[1], supp)):
        q1, med_val, q3 = np.percentile(vals, [25, 50, 75])
        print(f"{med}: n = {len(vals)}, median = {med_val:.2f} (IQR {q1:.2f}–{q3:.2f})")
    test = mannwhitneyu(f2, supp)
    print(f"two-sided Mann-Whitney U = {test.statistic:.0f}, p = {test.pvalue:.3g}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "raw_dir",
        nargs="?",
        default=Path(os.environ.get("PHAEO_RAW_DIR", RAW)),
        type=Path,
        help="Folder containing the eight two-channel Cy5 ND2 snapshots (default: data/raw/)",
    )
    parser.add_argument(
        "--from-table",
        action="store_true",
        help="Summarize the committed data/chloroplast_cy5_intensity.csv table without raw ND2s",
    )
    args = parser.parse_args()
    table = pd.read_csv(COMMITTED_CSV) if args.from_table else segment_all(args.raw_dir)
    summarize(table)


if __name__ == "__main__":
    main()
