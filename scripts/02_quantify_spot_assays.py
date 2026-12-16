"""Measure colony Cy5 on the Day-8 P. tricornutum spot-assay plates.

Reads the Azure 600 Cy5 TIFFs for F/2 (three plates), F/2 plus 0.5% proteose
peptone and 0.1% yeast extract (two plates), and Marine Broth (three plates),
and writes results/spot_assay_cy5_quantification.csv by default (or a custom path
via --out). Figure 1B is drawn from the frozen table in data/ by default, or
from results/ when passed --from-results.

Each spot is a disk of radius 48 pixels. cy5_mean_bgsub_au is the mean inside
that disk minus the median intensity of the unspotted agar on the same plate
(clipped at 0.0 AU). colony_mask_cy5_mean_au is the same background subtraction
applied only to pixels above 3,500 counts, and colony_area_frac is the fraction
of the disk those pixels occupy.

On F/2 and the supplemented plates the six spots in a row are not in a straight
line, because the dilutions were pipetted with a multichannel pipette held at a
tilt. The script finds the two brightest spots in each row, estimates that
row's step, and then walks the remaining dilutions. Marine Broth colonies are
too dim to track, so those plates use a fixed 4 by 6 grid.

By default, the script looks for the TIFFs in data/raw/ (or data/raw/spot_assay_plates_azure600/).
You can also pass a custom directory or set PHAEO_TIFF_DIR:

    python scripts/02_quantify_spot_assays.py [path/to/cy5_tifs]
"""

from __future__ import annotations
import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy.ndimage import gaussian_filter, gaussian_filter1d
from scipy.signal import find_peaks

from phaeo_pleo.config import RAW, RESULTS, resolve_raw_path

STRAINS = ["UTEX 646", "CCMP 2560", "CCAP 1055/1", "CCAP 1055/18"]
DILUTIONS = ["1:1", "1:10", "1:100", "1:1k", "1:10k", "1:100k"]
ROI_RADIUS_PX = 48
COLONY_THRESHOLD_AU = 3500.0
OUT_CSV = RESULTS / "spot_assay_cy5_quantification.csv"

# channel 0 of each RGB TIFF is the Cy5 plane
PLATES = [
    ("F/2", 1, "f2429p1cy5.tif"),
    ("F/2", 2, "f2429p2cy5.tif"),
    ("F/2", 3, "f2429pcy5.tif"),
    # fpy429p3cy5.tif is a second scan of fpy429p1cy5.tif (same colonies,
    # shifted by about 50 x 100 pixels), so the supplemented medium has two plates.
    ("F/2 + peptone + yeast extract", 1, "fpy429p1cy5.tif"),
    ("F/2 + peptone + yeast extract", 2, "fpy429p2cy5.tif"),
    ("Marine Broth", 1, "mb429p1cy5.tif"),
    ("Marine Broth", 2, "mb429p2cy5.tif"),
    ("Marine Broth", 3, "mb429p3cy5.tif"),
]


def _disk(radius: int) -> np.ndarray:
    y, x = np.ogrid[-radius : radius + 1, -radius : radius + 1]
    return (x**2 + y**2) <= radius**2


def _refine_center(foreground: np.ndarray, cy: float, cx: float) -> tuple[float, float]:
    """Move a peak to the brightness-weighted center of the spot around it."""
    height, width = foreground.shape
    ry, rx = int(round(cy)), int(round(cx))
    y0 = max(0, ry - 42)
    y1 = min(height, ry + 43)
    x0 = max(0, rx - 42)
    x1 = min(width, rx + 43)
    patch = np.maximum(0.0, foreground[y0:y1, x0:x1] - 1000.0)
    if patch.sum() <= 0:
        return cy, cx
    yy, xx = np.indices(patch.shape)
    cy = y0 + float((yy * patch).sum() / patch.sum())
    cx = x0 + float((xx * patch).sum() / patch.sum())
    return cy, cx


def locate_spots(image: np.ndarray) -> np.ndarray:
    """Return (row, column, yx) centers for a 4-strain by 6-dilution plate.

    Rows are found from the first column. Columns 1 and 2 are tracked directly.
    Later columns follow that row's own tilt, and a spot is accepted only when
    the search window still contains colony pixels.
    """
    if image.ndim != 2:
        raise ValueError(f"Expected 2D plate image in locate_spots, got shape {image.shape}")
    height, width = image.shape
    radius = ROI_RADIUS_PX
    if height < 2 * radius + 5 or width < 2 * radius + 5:
        raise ValueError(
            f"Plate image shape {image.shape} is too small for {radius}-px radius ROIs"
        )
    foreground = np.maximum(0.0, image - 1500.0)
    foreground[:340, :] = 0
    foreground[1055:, :] = 0
    foreground[:, :140] = 0
    foreground[:, 955:] = 0
    smoothed = gaussian_filter(foreground, sigma=20.0)

    x_profile = gaussian_filter1d(foreground[400:980, 150:500].mean(axis=0), sigma=12)
    x_peaks, _ = find_peaks(x_profile, distance=85, prominence=200.0)
    if len(x_peaks) < 1:
        raise ValueError(
            f"Expected at least 1 first-column spot peak, found {len(x_peaks)}. "
            "Check that the plate image matches the expected 4x6 spot-assay layout."
        )
    first_x = float(x_peaks[0] + 150)

    y_col0 = max(0, int(first_x) - 45)
    y_col1 = min(width, int(first_x) + 45)
    y_profile = gaussian_filter1d(
        foreground[360:1040, y_col0:y_col1].mean(axis=1),
        sigma=10,
    )
    y_peaks, _ = find_peaks(y_profile, distance=105, prominence=200.0)
    if len(y_peaks) < 4:
        raise ValueError(f"Expected 4 strain row peaks in first column, found {len(y_peaks)}.")
    if len(y_peaks) > 4:
        y_peaks = np.sort(y_peaks[np.argsort(y_profile[y_peaks])[-4:]])
    row_y = y_peaks + 360.0

    centers = np.zeros((4, 6, 2), dtype=float)
    found = np.zeros((4, 6), dtype=bool)

    def search(expected_y: float, expected_x: float, window: int) -> tuple[float, float]:
        iy, ix = int(round(expected_y)), int(round(expected_x))
        y0 = max(radius + 2, iy - window)
        y1 = min(height - radius - 2, iy + window + 1)
        x0 = max(radius + 2, ix - window)
        x1 = min(width - radius - 2, ix + window + 1)
        patch = smoothed[y0:y1, x0:x1]
        dy, dx = np.unravel_index(np.argmax(patch), patch.shape)
        return _refine_center(foreground, float(y0 + dy), float(x0 + dx))

    for row in range(4):
        for col in (0, 1):
            if col == 0:
                guess_y, guess_x, window = row_y[row], first_x, 38
            else:
                guess_y = centers[row, 0, 0]
                guess_x = centers[row, 0, 1] + 115.0
                window = 44
            centers[row, col] = search(guess_y, guess_x, window)
            found[row, col] = True

    typical_dy = float(np.median(centers[:, 1, 0] - centers[:, 0, 0]))
    typical_dx = float(np.median(centers[:, 1, 1] - centers[:, 0, 1]))

    for row in range(4):
        for col in range(2, 6):
            known = np.where(found[row, :col])[0]
            if len(known) >= 2:
                span = known[-1] - known[0]
                row_dy = (centers[row, known[-1], 0] - centers[row, known[0], 0]) / span
                row_dx = (centers[row, known[-1], 1] - centers[row, known[0], 1]) / span
                step_y = 0.6 * row_dy + 0.4 * typical_dy
                step_x = 0.6 * row_dx + 0.4 * typical_dx
            else:
                step_y, step_x = typical_dy, typical_dx
            last = known[-1]
            guess_y = centers[row, last, 0] + (col - last) * step_y
            guess_x = centers[row, last, 1] + (col - last) * step_x
            iy, ix = int(round(guess_y)), int(round(guess_x))
            y0 = max(radius + 2, iy - 42)
            y1 = min(height - radius - 2, iy + 43)
            x0 = max(radius + 2, ix - 42)
            x1 = min(width - radius - 2, ix + 43)
            window_fg = foreground[y0:y1, x0:x1]
            window_smooth = smoothed[y0:y1, x0:x1]
            if (window_fg > 1500).sum() >= 10 and window_smooth.max() > 60.0:
                centers[row, col] = search(guess_y, guess_x, 42)
                found[row, col] = True
            else:
                centers[row, col] = (
                    float(np.clip(guess_y, radius, height - radius - 1)),
                    float(np.clip(guess_x, radius, width - radius - 1)),
                )
                found[row, col] = False
    return centers


def marine_broth_grid() -> np.ndarray:
    """Fixed 4 by 6 grid. These plates have no bright colonies to track."""
    centers = np.zeros((4, 6, 2))
    for row, y in enumerate([485.0, 625.0, 770.0, 915.0]):
        for col, x in enumerate(270.0 + step * 115.0 for step in range(6)):
            centers[row, col] = (y, x)
    return centers


def quantify(tiff_dir: Path) -> pd.DataFrame:
    radius = ROI_RADIUS_PX
    disk = _disk(radius)
    rows: list[dict] = []
    for medium, plate, filename in PLATES:
        tif_path = resolve_raw_path(filename, tiff_dir)
        if not tif_path.exists():
            raise FileNotFoundError(
                f"Missing Cy5 plate scan {filename} in {tiff_dir}. "
                "Download the BioImage Archive spot_assay_plates_azure600 files into data/raw/ "
                "or pass the folder path to scripts/02_quantify_spot_assays.py."
            )
        raw_img = tifffile.imread(tif_path)
        if raw_img.ndim == 3:
            raw_img = raw_img[..., 0]
        elif raw_img.ndim != 2:
            raise ValueError(
                f"Expected a 2D or 3D TIFF image for {filename}, got shape {raw_img.shape}"
            )
        image = raw_img.astype(np.float32)
        height, width = image.shape
        background = float(np.median(image[350:1000, 200:900]))
        background_stored = round(background, 2)
        if medium == "Marine Broth":
            centers = marine_broth_grid()
        else:
            centers = locate_spots(image)
        for row in range(4):
            for col in range(6):
                cy, cx = centers[row, col]
                iy, ix = int(round(cy)), int(round(cx))
                sy, sx = int(round(round(float(cy), 1))), int(round(round(float(cx), 1)))
                for coord_name, (py, px) in (("raw", (iy, ix)), ("stored", (sy, sx))):
                    if (
                        py - radius < 0
                        or py + radius + 1 > height
                        or px - radius < 0
                        or px + radius + 1 > width
                    ):
                        raise ValueError(
                            f"ROI center ({py}, {px}) with radius {radius} for {filename} "
                            f"row={row} col={col} ({coord_name}) falls outside image shape "
                            f"{image.shape}"
                        )
                pixels = image[iy - radius : iy + radius + 1, ix - radius : ix + radius + 1][disk]
                mean = float(pixels.mean())
                # Colony-only stats use the coordinates as they are stored (0.1 px).
                # Rounding before the pixel index matches the table this script first wrote.
                stored = image[sy - radius : sy + radius + 1, sx - radius : sx + radius + 1][disk]
                colony = stored[stored > COLONY_THRESHOLD_AU]
                if len(colony) >= 10:
                    colony_mean = float(colony.mean() - background_stored)
                    colony_frac = len(colony) / float(disk.sum())
                else:
                    colony_mean = 0.0
                    colony_frac = 0.0
                rows.append(
                    {
                        "medium": medium,
                        "plate": plate,
                        "file": filename,
                        "strain": STRAINS[row],
                        "dilution": DILUTIONS[col],
                        "dilution_step": col,
                        "roi_center_y": round(float(cy), 1),
                        "roi_center_x": round(float(cx), 1),
                        "roi_radius_px": radius,
                        "cy5_mean_au": round(mean, 2),
                        "cy5_bg_au": background_stored,
                        "cy5_mean_bgsub_au": round(max(0.0, mean - background), 2),
                        "colony_mask_cy5_mean_au": round(colony_mean, 2),
                        "colony_area_frac": round(colony_frac, 4),
                    }
                )
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "tiff_dir",
        nargs="?",
        default=Path(os.environ.get("PHAEO_TIFF_DIR", RAW)),
        type=Path,
        help="Folder containing the eight Azure 600 Cy5 TIFFs (default: data/raw/)",
    )
    parser.add_argument(
        "--out",
        default=OUT_CSV,
        type=Path,
        help=f"Output CSV path (default: {OUT_CSV})",
    )
    args = parser.parse_args()
    table = quantify(args.tiff_dir)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out, index=False)
    print(f"wrote {len(table)} spots to {args.out}")


if __name__ == "__main__":
    main()
