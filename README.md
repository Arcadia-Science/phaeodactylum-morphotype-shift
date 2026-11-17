# 2026-phaeo-pleo

[![Arcadia Pub](https://img.shields.io/badge/Arcadia-Pub-596F74.svg)](https://thestacks.org/publications/observation-phaeodactylum-morphotype-shift)
[![run with conda](https://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/projects/miniconda/en/latest/)

## Purpose

This repository accompanies the Arcadia Science pub "[Peptone and yeast extract shift morphotype balance in *Phaeodactylum tricornutum*](https://thestacks.org/publications/observation-phaeodactylum-morphotype-shift)" *(DOI pending)*. It contains the analysis code, processed data tables, figure caches, and BioImage Archive file manifests for our observation on *Phaeodactylum tricornutum* grown on F/2 agar, F/2 agar supplemented with 0.5% proteose peptone and 0.1% yeast extract, and Marine Broth 2216 agar, following up on our companion observation "[Morphological transformation of *Chlamydomonas smithii* grown in Marine Broth medium](https://doi.org/10.57844/arcadia-q58n-51bk)."

The codebase covers two experiments:

- **Spot assays across four strains (18 June 2024):** Day-8 six-step tenfold serial dilutions (`1:1` to `1:100k`) of UTEX 646, CCMP 2560, CCAP 1055/1, and axenic CCAP 1055/18 across F/2, supplemented F/2, and Marine Broth 2216 agar, quantified by colony Cy5 chlorophyll autofluorescence (*n* = 192 spots across eight replicate plates).
- **Single-cell morphology and chloroplast autofluorescence in axenic CCAP 1055/18 (7 May 2024):** Cellpose-SAM brightfield morphometry and *k*-means shape clustering (*n* = 424 single cells), manual brightfield morphotype counts (*n* = 537 cells across nine fields), and Cy5 chloroplast fluorescence measurements (*n* = 210 chloroplasts across eight fields) comparing F/2 against supplemented F/2 agar. Stage coordinates place the imaged fields for each medium within a single 2–3 mm region of one well (*N* = 1 culture per medium).

## Installation and setup

This repository uses conda to manage environments and requires Python 3.11 or 3.12 and arcadia-pycolor (v0.7.2+). After installing [miniconda](https://docs.conda.io/projects/miniconda/en/latest/) and [mamba](https://mamba.readthedocs.io/en/latest/), create the environment and install the local `phaeo_pleo` package from the repository root:

```bash
git clone https://github.com/Arcadia-Science/2026-phaeo-pleo.git
cd 2026-phaeo-pleo
mamba env create -n phaeo-pleo --file envs/dev.yml
conda activate phaeo-pleo
pip install -e .
```

Re-running Cellpose-SAM (v4.0.6) segmentation from raw ND2 files (`scripts/02_segment_cells.py`) also requires the `worker` extra from [cloud-scaled-cell-phenotyping](https://github.com/Arcadia-Science/cloud-scaled-cell-phenotyping) ([Kraemer and Lane 2026](https://doi.org/10.57844/arcadia-tb5a-ft98); software DOI [10.5281/zenodo.23547346](https://doi.org/10.5281/zenodo.23547346)), pinned in `pyproject.toml`:

```bash
pip install -e ".[segmentation]"
```

## Repository structure

```text
2026-phaeo-pleo/
├── data/
│   ├── bioimage_archive/              # File-level TSV manifests for BioImage Archive
│   ├── shape/
│   │   ├── cell_clusters.csv          # 436 filtered Cellpose-SAM masks and descriptors
│   │   ├── cell_outlines.npz          # Normalized cell contours for Figure 3B
│   │   └── cluster_crops.npy          # Example mask silhouettes for Figure 3A
│   ├── chlorophyll_per_cell_original.csv  # 210 Cy5-segmented chloroplasts (Figure 2)
│   ├── fig1_plate_photos.npz          # Cropped RGB plate photographs (Figure 1A)
│   ├── hand_counts.csv                # Manual field tallies of 537 cells (Table 1, Figure 3D)
│   ├── spot_assay_cy5_quantification.csv  # Colony Cy5 intensity across 192 spots (Figure 1B)
│   └── three_armed_review.csv         # Visual curation leaving 424 single cells (Figures 3, 4)
├── envs/
│   └── dev.yml                        # Conda environment specification
├── figures/                           # Script-generated 300 DPI PNG and editable SVG plots
├── phaeo_pleo/                        # Shared configuration, shape metrics, labels, and styling
├── scripts/                           # Numbered data, segmentation, stats, and figure scripts
├── LICENSE
├── Makefile
├── README.md
└── pyproject.toml
```

## Reproducing the analysis and figures

All main plots and statistical tables run directly from a fresh clone using the committed CSV tables and NumPy caches in `data/`:

```bash
python scripts/01_plot_fig1_spotassay.py
python scripts/06_chlorophyll_per_cell.py
python scripts/04_plot_fig3_shape_clusters.py
python scripts/07_plot_feature_comparisons.py
python scripts/05_hand_counts.py
```

Each plotting script saves a descriptive filename alongside its publication media alias in `figures/` (both 300 DPI PNG and editable SVG, using the bundled Atkinson Hyperlegible Next and Mono fonts in `phaeo_pleo/fonts/`):

- `scripts/01_plot_fig1_spotassay.py` → `figures/fig1_spotassay.{png,svg}` and `figures/PhaeoSpots.{png,svg}` (Figure 1: representative Day-8 RGB plate photographs and background-subtracted mean colony Cy5 intensity across the six-step dilution series).
- `scripts/06_chlorophyll_per_cell.py` → `figures/fig2_chlorophyll_by_shape.{png,svg}` and `figures/PhaeoChlorophyll.{png,svg}` (Figure 2: mean Cy5 chlorophyll intensity of the 210 chloroplasts segmented on the Cy5 channel alone — 131 on F/2 and 79 on supplemented F/2, 5–15 μm equivalent diameter — normalized to the F/2 median).
- `scripts/04_plot_fig3_shape_clusters.py` → `figures/fig3_shape_clusters.{png,svg}` and `figures/PhaeoShape.{png,svg}` (Figure 3: example Cellpose-SAM mask silhouettes, solidity vs. aspect ratio across the 424 single cells with marginal kernel density curves by medium, and segmented vs. hand-counted morphotype proportions).
- `scripts/07_plot_feature_comparisons.py` → `figures/fig4_features_by_shape_and_medium.{png,svg}` and `figures/PhaeoFeatures.{png,svg}` (Figure 4: 3 × 3 comparison of cell area, minor-axis width, and circularity between F/2 and supplemented F/2 within oval-like, fusiform-like, and triradiate cells).
- `scripts/05_hand_counts.py` → `results/table1_hand_counts.csv` (Table 1 summary and chi-square test across the 537 hand-counted cells).

For the published versions of Figures 1–4, we styled the SVG outputs from these scripts in Adobe Illustrator to add the morphotype schematic in Figure 3A, morphotype icons in Figure 4, and final publication color palettes and headers. Supplemental Figure 1 (`figures/PhaeoSpotROIs.{png,svg}`) comes directly from `scripts/01_plot_cy5_roi_supplement.py`.

Because all imaged fields for a medium come from one well of one culture (*N* = 1), the two-sided Mann–Whitney *U* *p*-values in Figures 2 and 4 and the chi-square test in `scripts/05_hand_counts.py` describe separation among cells or chloroplasts within those wells rather than replication across independent cultures.

### Re-running from raw image files

Large raw ND2 and TIFF image files aren't tracked in git (`data/raw/` is gitignored). Once the BioImage Archive study is public (or with internal Arcadia S3 credentials), download the raw image files into `data/raw/`:

```bash
# From the BioImage Archive (replace S-BIADXXXX with the assigned accession):
python scripts/01_download_data.py --source bia --accession S-BIADXXXX

# Or from internal Arcadia S3 (requires AWS credentials):
python scripts/01_download_data.py --source s3
```

With the raw files in `data/raw/` (or in a directory passed on the command line or via `PHAEO_RAW_DIR` / `PHAEO_TIFF_DIR`), run the raw-image quantification, Supplemental Figure 1 overlay, and Cellpose-SAM segmentation scripts:

```bash
# Re-quantify the eight Day-8 Cy5 plate scans and generate Supplemental Figure 1:
python scripts/01_quantify_spot_cy5.py
python scripts/01_plot_cy5_roi_supplement.py

# Re-segment the nine brightfield ND2 fields with Cellpose-SAM and re-cluster morphotypes:
python scripts/02_segment_cells.py
python scripts/03_cluster_morphotypes.py
```

- `scripts/01_plot_cy5_roi_supplement.py` writes `figures/figS_cy5_rois.{png,svg}` and `figures/PhaeoSpotROIs.{png,svg}` (all eight quantified Day-8 Cy5 plate scans shown at a shared 100–35,000 AU display range with 48-pixel radius circular ROIs overlaid).
- `scripts/02_segment_cells.py` writes integer label TIFF files and contour overlay JPEG files to `results/masks/`.
- `scripts/03_cluster_morphotypes.py` filters debris (under 2.2 μm minor-axis width or 300 px area) and multi-cell clumps (over 7.0 μm maximum inscribed-disc thickness) and writes `results/cell_clusters.csv`, `results/cell_outlines.npz`, and `results/cluster_crops.npy`.

## Data availability

All raw and processed imaging datasets underlying the pub are being deposited in the **BioImage Archive** under accession `S-BIADXXXX` *(pending)* (`https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIADXXXX`, DOI `10.6019/S-BIADXXXX`). File-level metadata manifests for the three study components are in `data/bioimage_archive/`:

1. **`spot_assay_plates_azure600`** (`file-list_spot_assay_plates_azure600.tsv`): Eight Day-8 true-color RGB plate photographs, eight quantified 16-bit Cy5 chlorophyll fluorescence plate scans, and `spot_assay_cy5_quantification.csv` (three plates each for F/2 and Marine Broth 2216; two plates for supplemented F/2 because `fpy429p3cy5.tif` is a shifted duplicate scan of plate 1 and is excluded).
2. **`brightfield_morphology_time_series`** (`file-list_brightfield_morphology_time_series.tsv`): Nine 10-frame brightfield ND2 time series (`2304 × 2304` px, `0.1625 μm/px`; four fields on F/2 and five on supplemented F/2), frame-0 Cellpose-SAM label masks and contour overlays, `cell_clusters.csv`, `hand_counts.csv`, and `three_armed_review.csv`.
3. **`chlorophyll_cy5_two_channel_snapshots`** (`file-list_chlorophyll_cy5_two_channel_snapshots.tsv`): Eight two-channel (Cy5 chlorophyll autofluorescence and monochrome brightfield) ND2 snapshots (`2304 × 2304` px, `0.1625 μm/px`; four fields per medium) and `chlorophyll_per_cell_original.csv` (*n* = 210 segmented chloroplasts).

The BioImage Archive replaces `+` with `_plus_` in filenames (for example, `105518_F2_plus_Peptone_YeastExtract_SW_001.nd2`); `phaeo_pleo.config.resolve_raw_path` resolves both naming conventions automatically.

## Compute specifications

We ran these scripts on macOS (Apple silicon, at least 16 GB of RAM) with Python 3.11 and 3.12. Regenerating all figures and statistical summaries from the committed tables in `data/` takes under 15 s on CPU; re-running Cellpose-SAM segmentation across the nine brightfield fields takes a few minutes on local CPU or Apple-silicon GPU.

## Contributing and license

See how we recognize [feedback and contributions to our code](https://github.com/Arcadia-Science/arcadia-software-handbook/blob/main/guides-and-standards/guide--credit-for-contributions.md). This repository is licensed under the MIT License (see `LICENSE`).
