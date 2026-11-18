"""Download the raw ND2 and TIFF imaging datasets into data/raw/.

Supports two sources:
1. BioImage Archive HTTP download (--source bia, default once accession S-BIADXXXX is live
   at https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIADXXXX). Because the BioImage
   Archive sanitizes '+' in filenames to '_plus_', downloaded files are saved under both the
   canonical repository filename ('105518_F2+Peptone_YeastExtract_...') and a symlink with
   the BioImage Archive filename ('105518_F2_plus_Peptone_YeastExtract_...').
2. Internal Arcadia S3 bucket (--source s3), which requires AWS credentials with read access
   to s3://arcadia-microscopy-data.
"""

from __future__ import annotations
import argparse
import subprocess
import urllib.request
from pathlib import Path

from phaeo_pleo.config import (
    BIA_ACCESSION,
    BIA_FILES_URL,
    BIA_STUDY_URL,
    CY5_FIELDS,
    DATA,
    FIELDS,
    RAW,
    S3_ORIGINAL_RESULTS,
    S3_SESSION,
    SPOT_ASSAY_CY5_TIFS,
    SPOT_ASSAY_RGB_TIFS,
    bia_safe_name,
)


def _link_both_names(dest: Path) -> None:
    """Ensure both '+' and '_plus_' filenames resolve in the same directory."""
    name = dest.name
    alt_name = None
    if "+" in name:
        alt_name = name.replace("+", "_plus_")
    elif "_plus_" in name:
        alt_name = name.replace("_plus_", "+")
    if alt_name:
        alt_path = dest.with_name(alt_name)
        if not alt_path.exists():
            try:
                alt_path.symlink_to(dest.name)
            except OSError:
                pass


def copy_s3(source: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        subprocess.run(["aws", "s3", "cp", source, str(dest), "--only-show-errors"], check=True)
    _link_both_names(dest)


def download_http(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        print(f"Downloading {url} -> {dest}")
        urllib.request.urlretrieve(url, dest)
    _link_both_names(dest)


def download_from_s3() -> None:
    for names in list(FIELDS.values()) + list(CY5_FIELDS.values()):
        for name in names:
            copy_s3(f"{S3_SESSION}/{name}.nd2", RAW / f"{name}.nd2")
    for names in FIELDS.values():
        for name in names:
            key = f"{S3_ORIGINAL_RESULTS}/{name}/roi_data/{name}_t000_masks.npy"
            copy_s3(key, DATA / "original_masks" / f"{name}.npy")
    print(f"Downloaded raw ND2 files to {RAW} and first-draft masks to {DATA / 'original_masks'}")


def download_from_bia(accession: str) -> None:
    if accession == "S-BIADXXXX":
        raise SystemExit(
            f"BioImage Archive accession is still set to placeholder '{accession}' "
            f"({BIA_STUDY_URL}).\nPass --accession S-BIAD<number> once assigned, "
            "or use --source s3 with Arcadia AWS credentials.\nAll processed CSVs and "
            "figure caches required to run the figure scripts are already in data/."
        )
    base_url = BIA_FILES_URL.replace(BIA_ACCESSION, accession)
    for tif in (*SPOT_ASSAY_RGB_TIFS, *SPOT_ASSAY_CY5_TIFS):
        url = f"{base_url}/spot_assay_plates_azure600/{tif}"
        download_http(url, RAW / tif)
    for names in FIELDS.values():
        for name in names:
            bia_file = f"{bia_safe_name(name)}.nd2"
            url = f"{base_url}/brightfield_morphology_time_series/{bia_file}"
            download_http(url, RAW / f"{name}.nd2")
    for names in CY5_FIELDS.values():
        for name in names:
            bia_file = f"{bia_safe_name(name)}.nd2"
            url = f"{base_url}/chlorophyll_cy5_two_channel_snapshots/{bia_file}"
            download_http(url, RAW / f"{name}.nd2")
    print(f"Downloaded BioImage Archive study {accession} into {RAW}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source",
        choices=("bia", "s3"),
        default="bia",
        help="Download from the BioImage Archive ('bia') or internal Arcadia S3 ('s3')",
    )
    parser.add_argument(
        "--accession",
        default=BIA_ACCESSION,
        help=f"BioImage Archive accession (default: {BIA_ACCESSION})",
    )
    args = parser.parse_args()
    if args.source == "s3":
        download_from_s3()
    else:
        download_from_bia(args.accession)


if __name__ == "__main__":
    main()
