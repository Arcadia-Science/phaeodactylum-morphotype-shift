"""Paths, image fields, and the fixed analysis constants used across the scripts."""

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RAW = Path(os.environ.get("PHAEO_RAW_DIR", DATA / "raw"))
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"

# BioImage Archive study S-BIAD4366 (DOI: 10.6019/S-BIAD4366).
BIA_ACCESSION = os.environ.get("PHAEO_BIA_ACCESSION", "S-BIAD4366")
BIA_STUDY_URL = f"https://www.ebi.ac.uk/biostudies/studies/{BIA_ACCESSION}"
BIA_FILES_URL = f"https://www.ebi.ac.uk/biostudies/files/{BIA_ACCESSION}"

# Raw ND2 files for the 7 May 2024 imaging session (Nikon Ti2-E with CSU-W1 SoRa).
S3_SESSION = "s3://arcadia-microscopy-data/Hina/Cameron/20240507_Ptricorn_Pleo"
# Masks from the segmentation run reported in the first draft of the pub, kept so the
# cell-by-cell review can be carried over to a new segmentation by mask overlap.
S3_ORIGINAL_RESULTS = "s3://arcadia-microscopy-data/Hina/Cameron/20240507_Ptricorn_Pleo_results"

MEDIA = ["F/2", "F/2 + peptone + yeast extract"]

# Brightfield time-lapse fields of axenic CCAP 1055/18 used for the hand count, the
# segmentation, and the shape clustering.
FIELDS = {
    "F/2": [f"105518_F2_SW_{i:03d}" for i in range(1, 5)],
    "F/2 + peptone + yeast extract": [
        f"105518_F2+Peptone_YeastExtract_SW_{i:03d}" for i in range(1, 6)
    ],
}
# Separate two-channel (Cy5, Mono) snapshots used for single-cell chlorophyll.
CY5_FIELDS = {
    "F/2": [f"105518_F2_SW_Cy5_{i:03d}" for i in range(1, 5)],
    "F/2 + peptone + yeast extract": [
        f"105518_F2+Peptone_YeastExtract_SW_Cy5_{i:03d}" for i in range(1, 5)
    ],
}

# Day-8 Azure 600 spot-assay plate TIFFs: 8 quantified 16-bit Cy5 scans plus 8 RGB plate
# photographs archived in S-BIAD4366 for visual reference only (unquantified; Figure 1A uses
# the frozen pre-cropped thumbnails in data/fig1_plate_photos.npz).
SPOT_ASSAY_CY5_TIFS = (
    "f2429p1cy5.tif",
    "f2429p2cy5.tif",
    "f2429pcy5.tif",
    "fpy429p1cy5.tif",
    "fpy429p2cy5.tif",
    "mb429p1cy5.tif",
    "mb429p2cy5.tif",
    "mb429p3cy5.tif",
)
SPOT_ASSAY_RGB_TIFS = (
    "f2429p1.tif",
    "f2429p2.tif",
    "f2429p3.tif",
    "fpy429p1.tif",
    "fpy429p2.tif",
    "mb429p1.tif",
    "mb429p2.tif",
    "mb429p3.tif",
)

# Plan Apo lambda D 40x/0.95, no relay: recorded in the ND2 metadata for this session.
PIXEL_SIZE_UM = 0.1625
PIXEL_AREA_UM2 = PIXEL_SIZE_UM**2

# Object filters for shape clustering (see the pub Methods for the reasoning).
# A P. tricornutum cell is about 3 um across its short axis in every morphotype
# (2.9-3.9 um, de Martino et al. 2007; 3.5-4 um, Murison et al. 2023). Masks narrower
# than 2.2 um were debris or slivers; masks thicker than 7.0 um (about twice the widest
# published short axis) are bundles of touching cells.
MIN_WIDTH_UM = 2.2
MIN_AREA_PX = 300
MAX_THICKNESS_UM = 7.0

# Arm counting: a peak in the radial boundary profile counts as an arm when it rises at
# least this fraction of the mean radius above the saddle beside it. Fixed in advance.
ARM_PROMINENCE = 0.10
ARM_BINS = 180

# Shape descriptors for clustering. Area is excluded so clusters cannot track size.
FEATURES = [
    "solidity",
    "circularity",
    "aspect_ratio",
    "extent",
    "eccentricity",
    "feret_over_eqd",
    "n_arms",
]

MORPHOTYPES = ("oval-like", "fusiform-like", "triradiate-like")

BIA_SUBDIRS = (
    "",
    "spot_assay_plates_azure600",
    "brightfield_morphology_time_series",
    "chlorophyll_cy5_two_channel_snapshots",
)


def bia_safe_name(name: str) -> str:
    """Convert original '+' filename to BioImage Archive sanitized '_plus_' filename."""
    return name.replace("+", "_plus_")


def resolve_raw_path(filename: str, raw_dir: Path = RAW) -> Path:
    """Locate a raw .nd2 or .tif file in raw_dir across '+' and '_plus_' naming and BIA folders."""
    candidates_names = [filename]
    if "+" in filename:
        candidates_names.append(filename.replace("+", "_plus_"))
    elif "_plus_" in filename:
        candidates_names.append(filename.replace("_plus_", "+"))

    for subdir in BIA_SUBDIRS:
        base = raw_dir / subdir if subdir else raw_dir
        for cand in candidates_names:
            path = base / cand
            if path.exists():
                return path
    return raw_dir / filename


def medium_of(field: str) -> str:
    canonical = field.replace("_plus_", "+")
    for medium, names in {**FIELDS, **CY5_FIELDS}.items():
        if canonical in names:
            return medium
    raise KeyError(field)
