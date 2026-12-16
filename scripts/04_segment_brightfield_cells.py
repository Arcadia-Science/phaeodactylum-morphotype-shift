"""Segment the nine brightfield fields with Cellpose-SAM (Kraemer and Lane 2026 pipeline).

Writes one label TIFF and one outline overlay per field to results/masks/. Runs on the
local CPU or Apple-silicon GPU; nine 2304 x 2304 fields take a few minutes.

    python scripts/04_segment_brightfield_cells.py               # DoG bandpass on (data/raw/)
    python scripts/04_segment_brightfield_cells.py path/to/nd2s  # custom raw directory
    python scripts/04_segment_brightfield_cells.py --no-dog      # skip the bandpass
"""

import argparse
import os
from pathlib import Path

import tifffile
from PIL import Image

from phaeo_pleo.config import FIELDS, RAW, RESULTS, resolve_raw_path
from phaeo_pleo.segment import load_first_brightfield_plane, segment_plane


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "raw_dir",
        nargs="?",
        default=Path(os.environ.get("PHAEO_RAW_DIR", RAW)),
        type=Path,
        help="Folder containing the nine brightfield ND2 files (default: data/raw/)",
    )
    parser.add_argument("--no-dog", action="store_true", help="skip the DoG bandpass")
    parser.add_argument("--gpu", action="store_true", help="use a CUDA/MPS device if present")
    args = parser.parse_args()

    from analysis.segment import SegmentConfig

    config = SegmentConfig(use_gpu=args.gpu)
    if args.no_dog:
        config.dog_sigma_low = config.dog_sigma_high = None
    out = RESULTS / "masks"
    out.mkdir(parents=True, exist_ok=True)
    print(f"Cellpose-SAM config: {config.to_dict()}")
    for names in FIELDS.values():
        for name in names:
            nd2_path = resolve_raw_path(f"{name}.nd2", args.raw_dir)
            if not nd2_path.exists():
                raise FileNotFoundError(
                    f"Missing brightfield ND2 file {name}.nd2 in {args.raw_dir}. "
                    "Download the BioImage Archive files with scripts/01_download_raw_data.py "
                    "or pass the folder path to scripts/04_segment_brightfield_cells.py."
                )
            result = segment_plane(load_first_brightfield_plane(nd2_path), config)
            tifffile.imwrite(out / f"{name}.tif", result.mask, compression="zlib")
            Image.fromarray(result.overlay).save(out / f"{name}_overlay.jpg", quality=85)
            print(f"{name}: {int(result.mask.max())} masks")


if __name__ == "__main__":
    main()
