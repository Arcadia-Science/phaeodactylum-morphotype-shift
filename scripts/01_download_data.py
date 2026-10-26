"""Download the raw ND2 files (and the first-draft masks) from S3 into data/.

Needs AWS credentials with read access to the Arcadia microscopy bucket. The same files
are being deposited in the BioImage Archive; see the README.
"""

import subprocess

from phaeo_pleo.config import CY5_FIELDS, DATA, FIELDS, RAW, S3_ORIGINAL_RESULTS, S3_SESSION


def copy(source: str, dest) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        return
    subprocess.run(["aws", "s3", "cp", source, str(dest), "--only-show-errors"], check=True)


def main() -> None:
    for names in list(FIELDS.values()) + list(CY5_FIELDS.values()):
        for name in names:
            copy(f"{S3_SESSION}/{name}.nd2", RAW / f"{name}.nd2")
    for names in FIELDS.values():
        for name in names:
            key = f"{S3_ORIGINAL_RESULTS}/{name}/roi_data/{name}_t000_masks.npy"
            copy(key, DATA / "original_masks" / f"{name}.npy")
    print(f"raw files in {RAW}, first-draft masks in {DATA / 'original_masks'}")


if __name__ == "__main__":
    main()
