# 2026-phaeo-pleo

[![run with conda](https://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/projects/miniconda/en/latest/)

## Purpose

This repository accompanies the Arcadia Science pub "[Peptone and yeast extract shift morphotype balance in *Phaeodactylum tricornutum*](https://doi.org/10.57844/arcadia-XXXX-XXXX)" *(DOI: pending)*. It contains the analysis code, processed data tables, figure-plotting caches, BioImage Archive file-list manifests, and figure scripts for our observation on *Phaeodactylum tricornutum* grown on F/2 agar, F/2 supplemented with 0.5% proteose peptone and 0.1% yeast extract, and Marine Broth 2216 agar. This work follows up on our companion observation on *Chlamydomonas smithii* grown on Marine Broth 2216 ("[Pleomorphism and stress responses of *Chlamydomonas smithii* on Marine Broth](https://doi.org/10.57844/arcadia-q58n-51bk)").

On 7 May 2024, we imaged axenic *P. tricornutum* CCAP 1055/18 cells harvested from F/2 agar and from F/2 agar supplemented with 0.5% proteose peptone and 0.1% yeast extract. Stage coordinates in the ND2 metadata place the four or five fields per medium within a single 2–3 mm region of one well, with the two media about 10 mm apart (biological replicate *N* = 1 per medium). On 18 June 2024, we imaged Day-8 six-step tenfold serial dilution spot-assay plates (`1:1` to `1:100k`) across four *P. tricornutum* strains (UTEX 646, CCMP 2560, CCAP 1055/1, and axenic CCAP 1055/18) on F/2, supplemented F/2, and Marine Broth 2216 agar.

## Data availability

All raw and processed imaging datasets underlying the pub are being deposited in the **BioImage Archive**:

- **Accession:** `S-BIADXXXX` *(pending)*
- **URL:** [https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIADXXXX](https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIADXXXX) *(pending)*
- **DOI:** [https://doi.org/10.6019/S-BIADXXXX](https://doi.org/10.6019/S-BIADXXXX) *(pending)*

The BioImage Archive submission is organized into three Study Components (file-level metadata TSVs are included in `data/bioimage_archive/`):

1. **`spot_assay_plates_azure600`** (`data/bioimage_archive/file-list_spot_assay_plates_azure600.tsv`): Eight Day-8 true-color RGB plate photographs (`f2429p1..3.tif`, `fpy429p1..2.tif`, `mb429p1..3.tif`), eight quantified 16-bit Cy5 chlorophyll fluorescence plate scans (`f2429p1cy5.tif`, `f2429p2cy5.tif`, `f2429pcy5.tif`, `fpy429p1cy5.tif`, `fpy429p2cy5.tif`, `mb429p1..3cy5.tif`), and the 192-spot quantification table (`spot_assay_cy5_quantification.csv`). A third supplemented Cy5 file (`fpy429p3cy5.tif`) is a duplicate scan of plate 1 shifted by about 50 × 100 pixels and is excluded.
2. **`brightfield_morphology_time_series`** (`data/bioimage_archive/file-list_brightfield_morphology_time_series.tsv`): Nine raw 10-frame brightfield ND2 time series (`2304 × 2304` px, `0.1625 μm/px`; four fields on F/2 and five fields on supplemented F/2), frame-0 Cellpose-SAM integer label masks (`.tif`) and contour overlays (`.jpg`), per-cell morphometric descriptors (`cell_clusters.csv`), manual field tallies (`hand_counts.csv`), and visual curation calls (`three_armed_review.csv`).
3. **`chlorophyll_cy5_two_channel_snapshots`** (`data/bioimage_archive/file-list_chlorophyll_cy5_two_channel_snapshots.tsv`): Eight raw two-channel (Cy5 chlorophyll autofluorescence and Mono brightfield) ND2 snapshots (`2304 × 2304` px, `0.1625 μm/px`; four fields per medium), Cellpose-SAM masks on the Mono plane (`.npy`), and the 547-cell paired chloroplast Cy5 and morphotype table (`chlorophyll_chloroplast_by_shape.csv`).

> **Note on filenames:** The BioImage Archive sanitizes `+` in filenames to `_plus_` (for example, `105518_F2+Peptone_YeastExtract_SW_001.nd2` becomes `105518_F2_plus_Peptone_YeastExtract_SW_001.nd2`). All scripts in this repository resolve both naming conventions automatically via `phaeo_pleo.config.resolve_raw_path`.

Large raw `.nd2` and `.tif` image files are excluded from git (`data/raw/` is gitignored) so that the repository stays fast to clone. Every processed CSV table and `.npz`/`.npy` image-crop cache needed to reproduce the statistical analyses and regenerate all main figures (`fig1` through `fig4`) is committed directly in `data/`:

- `data/spot_assay_cy5_quantification.csv` — Day-8 colony Cy5 measurements for all 192 spots across the eight quantified plates (three plates each for F/2 and Marine Broth, two plates for supplemented F/2).
- `data/fig1_plate_photos.npz` — Cropped true-color RGB plate photographs (`1000 × 850` px) displayed in Figure 1A.
- `data/chlorophyll_chloroplast_by_shape.csv` — The 547 cells whose chloroplasts were segmented on the Cy5 plane (white top-hat and Otsu threshold, 2–15 μm equivalent diameter) and paired with the Cellpose-SAM brightfield (Mono) outline of the host cell in the same two-channel ND2 file at ≥50% overlap (408 on F/2 and 139 on supplemented F/2, four fields each). `data/chlorophyll_per_cell_original.csv` holds the 210 chloroplast objects from the initial notebook analysis (5–15 μm equivalent diameter) before brightfield pairing.
- `data/fig2_representative_crops.npz` — Paired brightfield and Cy5 single-cell image crops (`18.4 × 18.4 μm`) displayed in Figure 2A.
- `data/shape/cell_clusters.csv`, `data/shape/cell_outlines.npz`, and `data/shape/cluster_crops.npy` — The 436 width-, area-, and thickness-filtered Cellpose-SAM masks, their normalized outlines, and the 3-row example mask sheet for the 424 single cells kept after excluding 12 masks that covered touching cells or debris (`phaeo_pleo/labels.py`).
- `data/hand_counts.csv` — Per-field manual tallies of oval, fusiform, and triradiate cells across the nine brightfield fields (*n* = 537 cells).
- `data/three_armed_review.csv` — Cell-by-cell visual curation of three-armed cells and multi-cell clumps across the segmented brightfield masks.

## Installation and setup

This repository uses conda to manage software environments. After installing [miniconda](https://docs.conda.io/projects/miniconda/en/latest/) and [mamba](https://mamba.readthedocs.io/en/latest/), create the environment and install the local `phaeo_pleo` package from the repository root:

```bash
git clone https://github.com/Arcadia-Science/2026-phaeo-pleo.git
cd 2026-phaeo-pleo
mamba env create -n phaeo-pleo --file envs/dev.yml
conda activate phaeo-pleo
pip install -e .
```

Re-running the Cellpose-SAM segmentation from raw `.nd2` files (`scripts/02_segment_cells.py`) also requires the `worker` extra from [cloud-scaled-cell-phenotyping](https://github.com/Arcadia-Science/cloud-scaled-cell-phenotyping) (Kraemer and Lane 2026, "[Scaling single-cell phenotyping with Cellpose and cloud GPU compute](https://doi.org/10.57844/arcadia-tb5a-ft98)"; software DOI [10.5281/zenodo.23547346](https://doi.org/10.5281/zenodo.23547346)), pinned in `pyproject.toml`:

```bash
pip install -e ".[segmentation]"
```

## Reproducing the analysis and figures

All main figures and statistical tables can be regenerated immediately from a fresh clone using the committed tables and caches in `data/`:

```bash
python scripts/01_plot_fig1_spotassay.py
python scripts/06_chlorophyll_per_cell.py
python scripts/04_plot_fig3_shape_clusters.py
python scripts/07_plot_feature_comparisons.py
python scripts/05_hand_counts.py
```

Each figure script writes both a descriptive filename and the corresponding publication `:::media` block ID filename (as 300 DPI PNG and editable SVG) into `figures/`:

- `scripts/01_plot_fig1_spotassay.py` → `figures/fig1_spotassay.{png,svg}` and `figures/PhaeoSpots.{png,svg}` (Figure 1: Panel A shows representative Day-8 true-color RGB plate photographs; Panel B shows background-subtracted mean colony Cy5 intensity across the six-step dilution series from `data/spot_assay_cy5_quantification.csv`).
- `scripts/06_chlorophyll_per_cell.py` → `figures/fig2_chlorophyll_by_shape.{png,svg}` and `figures/PhaeoChlorophyll.{png,svg}` (Figure 2: Panel A shows paired brightfield and Cy5 single-cell crops; Panel B compares chloroplast Cy5 intensity between F/2 and supplemented F/2 within oval-like, fusiform-like, and triradiate cells and across all 547 paired cells combined, normalized to the F/2 median).
- `scripts/04_plot_fig3_shape_clusters.py` → `figures/fig3_shape_clusters.{png,svg}` and `figures/PhaeoShape.{png,svg}` (Figure 3: Panel A shows example Cellpose-SAM mask silhouettes at a common scale; Panel B plots solidity against aspect ratio for the 424 single cells with non-overlapping cell outlines drawn as markers and marginal kernel density curves by medium; Panels C and D compare segmented morphotype proportions and manual hand counts).
- `scripts/07_plot_feature_comparisons.py` → `figures/fig4_features_by_shape_and_medium.{png,svg}` and `figures/PhaeoFeatures.{png,svg}` (Figure 4: 3 × 3 comparison of cell area, minor-axis width, and circularity between F/2 and supplemented F/2 within each morphotype).
- `scripts/05_hand_counts.py` → `results/table1_hand_counts.csv` (Table 1 summary and chi-square test across the 537 hand-counted cells).

Because all fields for a medium come from one well of one culture (*N* = 1), the two-sided Mann–Whitney *U* *p*-values on Figures 2 and 4 and the chi-square test in `scripts/05_hand_counts.py` describe within-well separation among imaged cells rather than replication across independent cultures.

### Re-running from raw image files

Once the BioImage Archive accession is active (or using internal Arcadia S3 credentials), download the raw `.nd2` and `.tif` files into `data/raw/`:

```bash
# From the BioImage Archive (replace S-BIADXXXX with the assigned accession):
python scripts/01_download_data.py --source bia --accession S-BIADXXXX

# Or from internal Arcadia S3 (requires AWS credentials):
python scripts/01_download_data.py --source s3
```

With the raw files in `data/raw/` (or in a custom folder passed via argument or `PHAEO_RAW_DIR` / `PHAEO_TIFF_DIR`), you can re-run the plate-scan quantification, supplemental ROI figure, and Cellpose-SAM segmentation pipeline:

```bash
# Re-quantify the 8 Day-8 Cy5 spot-assay TIFFs and plot the ROI overlay supplement (Figure S1):
python scripts/01_quantify_spot_cy5.py
python scripts/01_plot_cy5_roi_supplement.py

# Re-segment the 9 brightfield ND2 fields with Cellpose-SAM and re-cluster morphotypes:
python scripts/02_segment_cells.py
python scripts/03_cluster_morphotypes.py
```

- `scripts/01_plot_cy5_roi_supplement.py` writes `figures/figS_cy5_rois.{png,svg}` and `figures/PhaeoSpotROIs.{png,svg}` (Supplemental Figure S1: all eight quantified Day-8 Cy5 plate scans displayed at an identical `100–35,000 AU` contrast stretch with the 48-pixel radius circular quantification ROIs overlaid).
- `scripts/02_segment_cells.py` writes label TIFFs and contour overlays under `results/masks/`.
- `scripts/03_cluster_morphotypes.py` filters those masks and writes `results/cell_clusters.csv`, `results/cell_outlines.npz`, and `results/cluster_crops.npy`.

## Repository directory structure

```text
2026-phaeo-pleo/
├── .github/
│   ├── PULL_REQUEST_TEMPLATE.md
│   └── workflows/
│       └── lint.yml
├── data/
│   ├── bioimage_archive/
│   │   ├── file-list_brightfield_morphology_time_series.tsv
│   │   ├── file-list_chlorophyll_cy5_two_channel_snapshots.tsv
│   │   └── file-list_spot_assay_plates_azure600.tsv
│   ├── shape/
│   │   ├── cell_clusters.csv
│   │   ├── cell_outlines.npz
│   │   └── cluster_crops.npy
│   ├── chlorophyll_chloroplast_by_shape.csv
│   ├── chlorophyll_per_cell_original.csv
│   ├── fig1_plate_photos.npz
│   ├── fig2_representative_crops.npz
│   ├── hand_counts.csv
│   ├── spot_assay_cy5_quantification.csv
│   └── three_armed_review.csv
├── envs/
│   └── dev.yml
├── figures/
│   ├── PhaeoChlorophyll.{png,svg}
│   ├── PhaeoFeatures.{png,svg}
│   ├── PhaeoShape.{png,svg}
│   ├── PhaeoSpotROIs.{png,svg}
│   ├── PhaeoSpots.{png,svg}
│   ├── fig1_spotassay.{png,svg}
│   ├── fig2_chlorophyll_by_shape.{png,svg}
│   ├── fig3_shape_clusters.{png,svg}
│   ├── fig4_features_by_shape_and_medium.{png,svg}
│   └── figS_cy5_rois.{png,svg}
├── phaeo_pleo/
│   ├── __init__.py
│   ├── config.py
│   ├── labels.py
│   ├── plotting.py
│   ├── segment.py
│   └── shape.py
├── scripts/
│   ├── 01_download_data.py
│   ├── 01_plot_cy5_roi_supplement.py
│   ├── 01_plot_fig1_spotassay.py
│   ├── 01_quantify_spot_cy5.py
│   ├── 02_segment_cells.py
│   ├── 03_cluster_morphotypes.py
│   ├── 04_plot_fig3_shape_clusters.py
│   ├── 05_hand_counts.py
│   ├── 06_chlorophyll_per_cell.py
│   └── 07_plot_feature_comparisons.py
├── .gitignore
├── .pre-commit-config.yaml
├── LICENSE
├── Makefile
├── README.md
└── pyproject.toml
```

## Contributing and license

See how we recognize [feedback and contributions to our code](https://github.com/Arcadia-Science/arcadia-software-handbook/blob/main/guides-and-standards/guide--credit-for-contributions.md). This repository is licensed under the MIT License (see `LICENSE`).
