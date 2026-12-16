"""Download raw ND2/TIFF datasets into data/raw/ (or label TIFFs into results/masks/).

Supports three modes:
1. BioImage Archive HTTP download (--source bia, default; accession S-BIAD4366 at
   https://www.ebi.ac.uk/biostudies/studies/S-BIAD4366, DOI 10.6019/S-BIAD4366). This is
   the complete public archive containing both the ND2 files and the Azure 600 spot-assay
   plate TIFFs. Because the BioImage Archive sanitizes '+' in filenames to '_plus_',
   downloaded files are saved under both the canonical repository filename
   ('105518_F2+Peptone_YeastExtract_...') and a symlink with the BioImage Archive filename
   ('105518_F2_plus_Peptone_YeastExtract_...').
2. Processed Cellpose-SAM label TIFFs from the BioImage Archive (--source bia-masks, or
   alongside --source bia via --masks). Downloads the nine brightfield label TIFFs
   (brightfield_morphology_time_series/processed/105518_*.tif) into results/masks/.
3. Internal Arcadia S3 bucket (--source s3), which requires AWS credentials and the
   ``PHAEO_S3_SESSION`` and ``PHAEO_S3_ORIGINAL_RESULTS`` environment variables pointing
   to the private S3 prefixes. Contains only the raw ND2 files and first-draft
   segmentation masks (not the spot-assay plate TIFFs).
"""

from __future__ import annotations
import argparse
import os
import subprocess
import urllib.request
from pathlib import Path

import phaeo_pleo.config as config
from phaeo_pleo.config import (
    BIA_ACCESSION,
    BIA_FILES_URL,
    CY5_FIELDS,
    DATA,
    FIELDS,
    RAW,
    RESULTS,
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


def download_http(
    url: str,
    dest: Path,
    chunk_size: int = 1024 * 1024,
    timeout: float = 60.0,
) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        print(f"Downloading {url} -> {dest}")
        tmp = dest.with_name(f"{dest.name}.part")
        bytes_written = 0
        try:
            with urllib.request.urlopen(url, timeout=timeout) as resp, tmp.open("wb") as handle:
                content_length = resp.headers.get("Content-Length")
                expected_bytes = (
                    int(content_length)
                    if content_length is not None and content_length.strip().isdigit()
                    else None
                )
                while chunk := resp.read(chunk_size):
                    handle.write(chunk)
                    bytes_written += len(chunk)
            if expected_bytes is not None and bytes_written != expected_bytes:
                raise OSError(
                    f"Incomplete download for {url}: got {bytes_written} bytes, "
                    f"expected {expected_bytes} bytes"
                )
            tmp.replace(dest)
        except Exception:
            tmp.unlink(missing_ok=True)
            raise
    _link_both_names(dest)


def download_from_s3() -> None:
    s3_session = config.S3_SESSION or os.environ.get("PHAEO_S3_SESSION")
    s3_original_results = config.S3_ORIGINAL_RESULTS or os.environ.get("PHAEO_S3_ORIGINAL_RESULTS")
    if not s3_session or not s3_original_results:
        raise RuntimeError(
            "Internal S3 download (--source s3) requires both PHAEO_S3_SESSION and "
            "PHAEO_S3_ORIGINAL_RESULTS environment variables to be set. "
            "Use --source bia (default) for the public BioImage Archive dataset."
        )
    session_prefix = s3_session.rstrip("/")
    results_prefix = s3_original_results.rstrip("/")
    for names in list(FIELDS.values()) + list(CY5_FIELDS.values()):
        for name in names:
            copy_s3(f"{session_prefix}/{name}.nd2", RAW / f"{name}.nd2")
    for names in FIELDS.values():
        for name in names:
            key = f"{results_prefix}/{name}/roi_data/{name}_t000_masks.npy"
            copy_s3(key, DATA / "original_masks" / f"{name}.npy")
    print(
        f"Downloaded raw ND2 files to {RAW} and first-draft masks to {DATA / 'original_masks'} "
        "(note: spot-assay TIFFs are only in --source bia)"
    )


def _bia_base_url(accession: str) -> str:
    return f"{BIA_FILES_URL.rsplit('/', 1)[0]}/{accession}"


def download_masks_from_bia(
    accession: str,
    masks_dir: Path = RESULTS / "masks",
) -> list[Path]:
    base_url = _bia_base_url(accession)
    downloaded: list[Path] = []
    for names in FIELDS.values():
        for name in names:
            bia_file = f"{bia_safe_name(name)}.tif"
            url = f"{base_url}/brightfield_morphology_time_series/processed/{bia_file}"
            dest = masks_dir / f"{name}.tif"
            download_http(url, dest)
            downloaded.append(dest)
    print(f"Downloaded {len(downloaded)} reference label TIFFs from {accession} into {masks_dir}")
    return downloaded


def download_from_bia(accession: str, include_masks: bool = False) -> None:
    base_url = _bia_base_url(accession)
    # Download both the quantified Cy5 scans and the unquantified RGB plate TIFFs
    # (SPOT_ASSAY_RGB_TIFS are archived for visual reference only; Figure 1A uses the
    # frozen pre-cropped thumbnails in data/fig1_plate_photos.npz).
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
    if include_masks:
        download_masks_from_bia(accession)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source",
        choices=("bia", "bia-masks", "s3"),
        default="bia",
        help=(
            "Download from the BioImage Archive ('bia': raw ND2s + spot-assay TIFFs; "
            "'bia-masks': only the 9 reference Cellpose-SAM label TIFFs into results/masks/) "
            "or internal Arcadia S3 ('s3': ND2s + first-draft masks only)"
        ),
    )
    parser.add_argument(
        "--masks",
        action="store_true",
        help=(
            "Also download the 9 reference Cellpose-SAM label TIFFs from BioImage Archive "
            "into results/masks/ when --source bia is used"
        ),
    )
    parser.add_argument(
        "--accession",
        default=BIA_ACCESSION,
        help=f"BioImage Archive accession (default: {BIA_ACCESSION})",
    )
    args = parser.parse_args()
    if args.source == "s3":
        download_from_s3()
    elif args.source == "bia-masks":
        download_masks_from_bia(args.accession)
    else:
        download_from_bia(args.accession, include_masks=args.masks)


if __name__ == "__main__":
    main()
