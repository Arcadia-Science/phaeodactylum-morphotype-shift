# phaeodactylum-morphotype-shift

[![Arcadia Pub](https://img.shields.io/badge/Arcadia-Pub-596F74.svg)](https://doi.org/10.82153/vm8k-0x77)

## Purpose

This repository accompanies the Arcadia Science pub "[Peptone and yeast extract shift morphotype balance in *Phaeodactylum tricornutum*](https://doi.org/10.82153/vm8k-0x77)." It contains the analysis code and processed data tables for our observation on *Phaeodactylum tricornutum* grown on F/2 agar, F/2 agar supplemented with 0.5% proteose peptone and 0.1% yeast extract, and Marine Broth 2216 agar, following up on our companion observation "[Morphological transformation of *Chlamydomonas smithii* grown in Marine Broth medium](https://doi.org/10.57844/arcadia-q58n-51bk)."

The codebase covers two experiments:

- **Spot assays across four strains (18 June 2024):** Day-8 six-step tenfold serial dilutions (`1:1` to `1:100k`) of UTEX 646, CCMP 2560, CCAP 1055/1, and axenic CCAP 1055/18 across F/2, supplemented F/2, and Marine Broth 2216 agar, quantified by colony Cy5 chlorophyll autofluorescence (*n* = 192 spots across eight replicate plates).
- **Single-cell morphology and chloroplast autofluorescence in axenic CCAP 1055/18 (7 May 2024):** Cellpose-SAM brightfield morphometry and *k*-means shape clustering (*n* = 424 single cells), manual brightfield morphotype counts (*n* = 537 cells across nine fields), and Cy5 chloroplast fluorescence measurements (*n* = 210 chloroplasts across eight fields) comparing F/2 against supplemented F/2 agar. Stage coordinates place the imaged fields for each medium within a single 2–3 mm region of one well (*N* = 1 culture per medium).

## Installation and setup

This repository requires Python 3.12 and `arcadia-pycolor` (v0.8.0+). Create a Python 3.12 virtual environment, install the universal pinned dependencies from `requirements.lock` (compiled from `pyproject.toml` with `uv pip compile --universal`), and install the local `phaeo_pleo` package from the repository root:

```bash
git clone https://github.com/Arcadia-Science/phaeodactylum-morphotype-shift.git
cd phaeodactylum-morphotype-shift
python3.12 -m venv venv
source venv/bin/activate
pip install -r requirements.lock
pip install --no-deps -e .
```

The reference segmentation summarized in `data/shape/cell_clusters.csv` was generated with Cellpose-SAM v4.0.6 on **Modal cloud GPUs** using the [Kraemer and Lane (2026)](https://doi.org/10.57844/arcadia-tb5a-ft98) pipeline (`cloud-scaled-cell-phenotyping`, software DOI [10.5281/zenodo.23547346](https://doi.org/10.5281/zenodo.23547346)). Re-running Cellpose-SAM segmentation locally from raw ND2 files (`scripts/04_segment_brightfield_cells.py`, which defaults to CPU with `use_gpu=False` in `make segment` or accepts `--gpu`) requires the `segmentation` extra (`cloud-scaled-cell-phenotyping@773f2684eaf1a3b709ac256a6074af0969d539a2`, `cellpose==4.0.6`, and `torch==2.9.0`, bringing `analysis.segment` and `arcadia-microscopy-tools`). `requirements-segmentation.lock` is compiled with `--universal` and constrained against `requirements.lock` so shared core packages keep identical versions; install it into the same virtual environment (or a separate Python 3.12 environment):

```bash
pip install -r requirements-segmentation.lock
pip install --no-deps -e .
```

On Linux x86_64, `torch==2.9.0` in `requirements-segmentation.lock` installs PyPI CUDA wheels (`nvidia-*` and `triton`) by default. For a lighter CPU-only Linux install (`make segment` runs with `use_gpu=False`), install the segmentation extra constrained by the lockfile with the PyTorch CPU index (omitting `--no-deps` so `cellpose`, `notebook-pub-contents`, and `arcadia-microscopy-tools` are installed, while `torch==2.9.0+cpu` skips CUDA dependencies):

```bash
pip install --extra-index-url https://download.pytorch.org/whl/cpu -e ".[segmentation]" -c requirements-segmentation.lock
```

First-time execution of `scripts/04_segment_brightfield_cells.py` (`SegmentationModel` in `phaeo_pleo/segment.py`) downloads the Cellpose-SAM (`cpsam`) weights (~1 GB) into `~/.cellpose/models/`.

Figure styling (`phaeo_pleo/pubfig.py` via `arcadia-pycolor`) expects **Atkinson Hyperlegible Next** and **Atkinson Hyperlegible Mono** to be installed on your system. If those fonts are missing, `arcadia-pycolor` prints a warning and falls back to default Matplotlib fonts; all plotted numbers and statistical summaries remain identical, though typography will differ from the published figures. To point `arcadia-pycolor` at a non-system font directory, pass `font_dirpath=...` to `phaeo_pleo.pubfig.setup()` (or `arcadia_pycolor.mpl.setup()`).

## Repository structure

```text
phaeodactylum-morphotype-shift/
├── data/
│   ├── shape/
│   │   ├── cell_clusters.csv              # 436 pre-QC Cellpose-SAM masks and raw k-means clusters
│   │   ├── cell_clusters_postQC.csv       # 424 post-QC single cells with final shape labels (Figures 3, 4)
│   │   ├── cell_outlines.npz              # Normalized cell contours for Figure 3B
│   │   └── cluster_crops.npy              # Frozen example mask silhouettes for Figure 3A
│   ├── chloroplast_cy5_intensity.csv      # 210 Cy5-segmented chloroplasts (Figure 2)
│   ├── fig1_plate_photos.npz              # Cropped RGB plate thumbnails from S-BIAD4366 (Figure 1A)
│   ├── hand_counts.csv                    # Manual field tallies of 537 cells (Table 1, Figure 3D)
│   ├── spot_assay_cy5_quantification.csv  # Colony Cy5 intensity across 192 spots (Figure 1B)
│   └── three_armed_review.csv             # Visual curation leaving 424 single cells (Figures 3, 4)
├── phaeo_pleo/                            # Shared configuration, shape metrics, labels, and styling
├── scripts/
│   ├── 01_download_raw_data.py            # Download raw TIFFs/ND2s or reference masks from BIA/S3
│   ├── 02_quantify_spot_assays.py         # Quantify colony Cy5 across Day-8 spot-assay plates
│   ├── 03_quantify_chloroplast_cy5.py     # Segment chloroplasts on Cy5 snapshots and measure Cy5
│   ├── 04_segment_brightfield_cells.py    # Segment brightfield fields with Cellpose-SAM
│   ├── 05_cluster_cell_shapes.py          # Filter masks and cluster morphotypes with k-means
│   ├── 06_summarize_hand_counts.py        # Summarize manual cell counts and run chi-square test
│   └── plotting/
│       ├── plot_fig1_spot_assays.py       # Figure 1: spot-assay plates and colony Cy5 curves
│       ├── plot_fig2_chloroplast_cy5.py   # Figure 2: chloroplast Cy5 intensity violin plot
│       ├── plot_fig3_shape_clusters.py    # Figure 3: silhouettes, scatter + KDEs, and proportions
│       ├── plot_fig4_cell_dimensions.py   # Figure 4: within-morphotype area, width, circularity
│       └── plot_supp1_spot_rois.py        # Supplement 1: Day-8 Cy5 scans with ROI overlays
├── tests/
│   └── test_phaeo_pleo.py                 # Unit and reference-data invariant tests (`make test`)
├── LICENSE
├── Makefile
├── README.md
├── pyproject.toml
├── requirements.lock
└── requirements-segmentation.lock
```

Committed tables and caches in `data/` are frozen reference inputs so a fresh clone can reproduce every statistical summary and figure without downloading raw images. Recomputed outputs are written to `results/` (gitignored, alongside `figures/`):

- In `data/shape/`, `cell_clusters.csv` is the pre-QC 436-row table with raw *k*-means cluster assignments (`morphotype`), while `cell_clusters_postQC.csv` is the post-QC 424-row table used in Figures 3 and 4 (with the 12 excluded multi-cell or non-cell masks removed and the final curated `shape` column — `oval-like`, `fusiform-like`, `triradiate` — applied by `phaeo_pleo.labels.filter_kept()` / `assign_shape()`, while `phaeo_pleo.labels.load_post_qc()` reads `cell_clusters_postQC.csv` directly when present). Running `python scripts/05_cluster_cell_shapes.py --from-table` writes `results/cell_clusters_postQC.csv` by default (pass `--out data/shape/cell_clusters_postQC.csv` to overwrite the committed file).
- `data/shape/cluster_crops.npy` is the frozen curated Figure 3A gallery assembled from the hand-picked `GALLERY` `(file, cell_id)` pairs in `scripts/plotting/plot_fig3_shape_clusters.py` on the internal first-draft `.npy` masks (`data/original_masks/`, downloaded only via `--source s3`). When `PHAEO_MASKS` points to those `.npy` masks (and `--from-results` is not set), `plot_fig3_shape_clusters.py` writes the rebuilt sheet to `results/cluster_crops.npy` by default; pass `--rebuild-gallery` explicitly to overwrite tracked `data/shape/cluster_crops.npy`. Otherwise it loads `data/shape/cluster_crops.npy` directly. By contrast, `make recompute` (`crop_examples` in `scripts/05_cluster_cell_shapes.py`) writes a seeded random sample of up to 8 post-QC masks per final `shape` (`oval-like`, `fusiform-like`, `triradiate`) drawn from two fields (`105518_F2+Peptone_YeastExtract_SW_001` and `105518_F2_SW_001`) to `results/cluster_crops.npy`, so Figure 3A's silhouettes differ when plotted with `--from-results`.
- `data/fig1_plate_photos.npz` is a frozen pre-cropped `1000 × 850` px `uint8` RGB display asset (keyed `f2`, `fpy`, and `mb`, extracted from the original Illustrator figure panels) for Figure 1A (analogous to the frozen `data/shape/cluster_crops.npy` display asset for Figure 3A). The eight full raw RGB plate TIFFs (`SPOT_ASSAY_RGB_TIFS`) archived in BioImage Archive study `S-BIAD4366` (`spot_assay_plates_azure600`) are provided for visual reference only and are not read, cropped, or quantified by any script; all quantitative spot-assay measurements come from the paired 16-bit Cy5 TIFFs via `scripts/02_quantify_spot_assays.py`.

## Reproducing the analysis and figures

All main statistical summaries and figure panels run directly from a fresh clone using the committed CSV tables and NumPy caches in `data/`:

```bash
make analysis
make figures
```

`make analysis` runs `scripts/03_quantify_chloroplast_cy5.py --from-table`, `scripts/05_cluster_cell_shapes.py --from-table`, and `scripts/06_summarize_hand_counts.py` without touching tracked files in `data/`. `make figures` runs `plot_fig1_spot_assays.py` through `plot_fig4_cell_dimensions.py` against `data/` and writes 300 DPI PNG, editable SVG, and PDF files to `figures/`:

- `scripts/plotting/plot_fig1_spot_assays.py` → `figures/fig1_spot_assays.{png,svg,pdf}` (Figure 1: representative Day-8 RGB plate photographs and background-subtracted mean colony Cy5 intensity across the six-step dilution series).
- `scripts/plotting/plot_fig2_chloroplast_cy5.py` → `figures/fig2_chloroplast_cy5.{png,svg,pdf}` (Figure 2: mean Cy5 chlorophyll intensity of the 210 chloroplasts segmented on the Cy5 channel alone — 131 on F/2 and 79 on supplemented F/2, 5–15 μm equivalent diameter — normalized to the F/2 median).
- `scripts/plotting/plot_fig3_shape_clusters.py` → `figures/fig3_shape_clusters.{png,svg,pdf}` (Figure 3: example Cellpose-SAM mask silhouettes, solidity vs. aspect ratio across the 424 single cells with marginal kernel density curves by medium, and segmented vs. hand-counted morphotype proportions).
- `scripts/plotting/plot_fig4_cell_dimensions.py` → `figures/fig4_cell_dimensions.{png,svg,pdf}` (Figure 4: 3 × 3 comparison of cell area, minor-axis width, and circularity between F/2 and supplemented F/2 within oval-like, fusiform-like, and triradiate cells).
- `scripts/06_summarize_hand_counts.py` → writes the formatted count/percentage summary table to `results/table1_hand_counts.csv` and prints the chi-square test across the 537 hand-counted cells to stdout.

Pass `--from-results` to any plotting script (`plot_fig1_spot_assays.py`, `plot_fig2_chloroplast_cy5.py`, `plot_fig3_shape_clusters.py`, `plot_fig4_cell_dimensions.py`, or `plot_supp1_spot_rois.py`) to plot from recomputed tables and caches in `results/` instead of `data/`. Because `make analysis` only writes `results/cell_clusters_postQC.csv` and `results/table1_hand_counts.csv`, plotting with `--from-results` requires first running `make recompute` (or the raw-image scripts `02_quantify_spot_assays.py`, `03_quantify_chloroplast_cy5.py`, and `05_cluster_cell_shapes.py`) to populate `results/spot_assay_cy5_quantification.csv`, `results/chloroplast_cy5_intensity.csv`, `results/cell_outlines.npz`, and `results/cluster_crops.npy`.

The published versions of Figures 1–4 were laid out and styled in Adobe Illustrator from these SVG panels (adding the morphotype diagram in Figure 3A, morphotype icons in Figure 4, and publication color palettes and headers).

Because all imaged fields for a medium come from one well of one culture (*N* = 1), the two-sided Mann–Whitney *U* *p*-values (printed to stdout by `scripts/03_quantify_chloroplast_cy5.py`, `scripts/plotting/plot_fig2_chloroplast_cy5.py`, and `scripts/plotting/plot_fig4_cell_dimensions.py`, rather than written to CSV or drawn as significance brackets on Figures 2 and 4) and the chi-square test in `scripts/06_summarize_hand_counts.py` describe separation among cells or chloroplasts within those wells rather than replication across independent cultures.

### Expected outputs

Running `make analysis` on the committed tables in `data/` prints and writes these exact reference values:

- **Chloroplast Cy5 intensity (`scripts/03_quantify_chloroplast_cy5.py --from-table`, Figure 2):** *n* = 131 chloroplasts on F/2 (median 1.00) vs. *n* = 79 on supplemented F/2 (median 0.78); two-sided Mann–Whitney *U* = 7,882, *p* = 2.21e-10.
- **Post-QC single-cell morphometry (`scripts/05_cluster_cell_shapes.py --from-table`, Figures 3–4):** 424 post-QC cells (from 436 pre-QC masks) — 264 on F/2 (`182` oval-like, `57` fusiform-like, `25` triradiate) and 160 on supplemented F/2 (`31` oval-like, `70` fusiform-like, `59` triradiate).
- **Hand-counted morphotypes (`scripts/06_summarize_hand_counts.py`, Table 1 and Figure 3D):** 537 cells — 362 on F/2 (`162` oval, `140` fusiform, `60` triradiate) and 175 on supplemented F/2 (`14` oval, `76` fusiform, `85` triradiate); table written to `results/table1_hand_counts.csv` and chi-square test printed to stdout (`χ² = 94.0, df = 2, p = 3.9e-21`).
- **Raw-image reference totals:** running `make data && make masks && make recompute` (with no `QC_FLAGS`) downloads the raw images and archived Modal cloud-GPU reference masks from `S-BIAD4366` into `data/raw/` and `results/masks/` and strictly reproduces `data/shape/cell_clusters.csv` (`436` pre-QC masks: `275` on F/2, `161` on supplemented F/2) and `424` post-QC cells (`264` on F/2, `160` on supplemented F/2, matching the `--from-table` morphotype counts above), plus 192 spot-assay ROIs (`results/spot_assay_cy5_quantification.csv`), 210 chloroplasts (`results/chloroplast_cy5_intensity.csv`), and all figures. Local re-segmentation runs (`make all QC_FLAGS=--skip-qc-check`, or `make segment && make recompute QC_FLAGS=--skip-qc-check` on CPU with `use_gpu=False` or `--gpu`) require `QC_FLAGS=--skip-qc-check` when mask boundaries or label IDs shift relative to the Modal reference, and should produce closely similar counts and the same directional shift from oval-like toward fusiform-like and triradiate cells.

### Re-running from raw image files

Large raw ND2 and TIFF image files aren't tracked in git (`data/raw/` is gitignored). Download the full raw dataset into `data/raw/` from the BioImage Archive ([S-BIAD4366](https://www.ebi.ac.uk/biostudies/studies/S-BIAD4366), containing both the ND2s and the Day-8 spot-assay Azure 600 RGB/Cy5 TIFFs) and optionally the archived Modal cloud-GPU reference label TIFFs into `results/masks/`, or fetch only the ND2 files and first-draft `.npy` masks (`data/original_masks/`) from internal Arcadia S3:

```bash
# Full raw dataset from the BioImage Archive (S-BIAD4366, default: ND2s + spot-assay TIFFs):
make data

# Download the 9 archived Modal cloud-GPU reference label TIFFs from S-BIAD4366 into results/masks/:
make masks  # runs: python scripts/01_download_raw_data.py --source bia-masks (or pass --masks with --source bia)

# Or ND2s and first-draft .npy masks only from internal Arcadia S3
# (requires AWS credentials plus PHAEO_S3_SESSION and PHAEO_S3_ORIGINAL_RESULTS):
PHAEO_S3_SESSION=s3://<bucket>/<session-prefix> \
PHAEO_S3_ORIGINAL_RESULTS=s3://<bucket>/<results-prefix> \
python scripts/01_download_raw_data.py --source s3
```

To reproduce the exact `436` pre-QC / `424` post-QC counts, tables, and figures from the raw images without re-running Cellpose locally (and without installing the `[segmentation]` extra), download the raw images and archived Modal cloud-GPU reference masks from `S-BIAD4366` and run strict `make recompute` with no `QC_FLAGS`:

```bash
# Strict reproduction using raw images and archived Modal cloud-GPU reference masks from S-BIAD4366:
make data && make masks && make recompute
```

If you want to re-run Cellpose-SAM locally on CPU (`use_gpu=False` by default) or GPU (`--gpu`) instead of downloading the archived masks, install the `[segmentation]` extra (`pip install -r requirements-segmentation.lock`, see **Installation and setup** above; without it, `scripts/04_segment_brightfield_cells.py` fails with `ModuleNotFoundError`). Because local execution can shift Cellpose-SAM mask boundaries and `cell_id` labels slightly relative to the Modal cloud-GPU reference in `data/shape/cell_clusters.csv`, plain `make all` or `make segment && make recompute` raises a `RuntimeError` in `scripts/05_cluster_cell_shapes.py`. Local re-segmentation runs therefore require `QC_FLAGS=--skip-qc-check`:

```bash
# End-to-end from download through local re-segmentation and figure regeneration (requires [segmentation]):
make all QC_FLAGS=--skip-qc-check

# Or run local segmentation and recomputation separately once raw files are in data/raw/:
make segment && make recompute QC_FLAGS=--skip-qc-check
```

`Makefile` leaves `QC_FLAGS ?=` empty so strict `make recompute` stays available as the verification command whenever `results/masks/` holds masks matching the Modal reference:

```bash
# Strict verification against archived or matching Modal reference masks in results/masks/:
make recompute
```

Passing `QC_FLAGS=--skip-qc-check` allows the pipeline to finish with a `RuntimeWarning` and switches `scripts/05_cluster_cell_shapes.py` to geometric `(centroid_y, centroid_x, area_px)` matching (`<= 15` px centroid distance and `<= 35%` area difference, using `phaeo_pleo/labels.py`) for the 22 curated QC overrides (`EXCLUDE` / `FORCE_TRIRADIATE`), avoiding brittle `cell_id` shifts if re-segmented locally or off-platform (while minor mask-boundary differences can still affect edge and size filtering slightly).

Individual raw-image steps write to `results/` and `figures/`:

- `scripts/02_quantify_spot_assays.py` writes `results/spot_assay_cy5_quantification.csv` (pass `--out` to override).
- `scripts/03_quantify_chloroplast_cy5.py` writes `results/chloroplast_cy5_intensity.csv`.
- `scripts/04_segment_brightfield_cells.py` writes integer label TIFF files and contour overlay JPEG files to `results/masks/` (local fallback running on CPU by default via `make segment` with `use_gpu=False`, or pass `--gpu` to request CUDA/MPS; the committed reference segmentation in `data/shape/cell_clusters.csv` was generated on Modal cloud GPUs).
- `scripts/05_cluster_cell_shapes.py` filters debris (under 2.2 μm minor-axis width or 300 px area) and multi-cell clumps (over 7.0 μm maximum inscribed-disc thickness), verifies that the regenerated masks match the reference `data/shape/cell_clusters.csv` (436 pre-QC rows, all `EXCLUDE` and `FORCE_TRIRADIATE` `(file, cell_id)` keys with matching `area_px`, and 424 post-QC rows; pass `--skip-qc-check` or `QC_FLAGS=--skip-qc-check` to override with a warning if intentionally re-segmenting or running on another platform), and writes `results/cell_clusters.csv`, `results/cell_clusters_postQC.csv`, `results/cell_outlines.npz`, and `results/cluster_crops.npy` (where `crop_examples` draws a seeded random sample of up to 8 post-QC masks per final `shape` from the two fields `105518_F2+Peptone_YeastExtract_SW_001` and `105518_F2_SW_001`, so Figure 3A differs in `--from-results` mode). The internal-only `carry_review` precision/recall overlap check against `data/original_masks/` (downloaded only with `--source s3`) is skipped automatically when those first-draft masks are absent and is not required for `make analysis`, `make figures`, or `make recompute`.
- `scripts/plotting/plot_supp1_spot_rois.py` writes `figures/supp1_spot_rois.{png,svg,pdf}` (all eight quantified Day-8 Cy5 plate scans shown at a shared 100–35,000 AU display range with 48-pixel radius circular ROIs overlaid; pass `--from-results` to overlay ROIs from `results/spot_assay_cy5_quantification.csv`).

## Data availability

All raw and processed imaging datasets underlying the pub are available in the **BioImage Archive** under accession [S-BIAD4366](https://www.ebi.ac.uk/biostudies/studies/S-BIAD4366) (DOI: [10.6019/S-BIAD4366](https://doi.org/10.6019/S-BIAD4366)), organized into three study components:

1. **`spot_assay_plates_azure600`:** Eight Day-8 true-color RGB plate photographs (archived for visual reference only; unquantified), eight quantified 16-bit Cy5 chlorophyll fluorescence plate scans, and `spot_assay_cy5_quantification.csv` (three plates each for F/2 and Marine Broth 2216; two plates for supplemented F/2 because `fpy429p3cy5.tif` is a shifted duplicate scan of plate 1 and is excluded).
2. **`brightfield_morphology_time_series`:** Nine 10-frame brightfield ND2 time series (`2304 × 2304` px, `0.1625 μm/px`; four fields on F/2 and five on supplemented F/2), processed label TIFFs and overlays in `processed/`, `cell_clusters.csv`, `hand_counts.csv`, and `three_armed_review.csv`. `scripts/01_download_raw_data.py` downloads the nine raw `.nd2` files from BIA by default, or downloads the nine `processed/*.tif` label TIFFs into `results/masks/` with `--source bia-masks` (or `make masks`; pass `--masks` with `--source bia` to fetch both, while the first-draft `.npy` masks in `data/original_masks/` are fetched only with `--source s3`). The nine `processed/*.tif` files hosted on `S-BIAD4366` are the archived Modal cloud-GPU reference masks summarized in `data/shape/cell_clusters.csv`, so downloading them with `make masks` (or `--masks`) allows strict `make recompute` to reproduce the exact `436` pre-QC and `424` post-QC counts and figures.
3. **`chlorophyll_cy5_two_channel_snapshots`:** Eight two-channel (Cy5 chlorophyll autofluorescence and monochrome brightfield) ND2 snapshots (`2304 × 2304` px, `0.1625 μm/px`; four fields per medium) and the Cy5-segmented chloroplast intensity table (*n* = 210 segmented chloroplasts; committed here as `data/chloroplast_cy5_intensity.csv`).

The BioImage Archive replaces `+` with `_plus_` in filenames (for example, `105518_F2_plus_Peptone_YeastExtract_SW_001.nd2`); `phaeo_pleo.config.resolve_raw_path` resolves both naming conventions automatically.

## Compute specifications

The reference Cellpose-SAM v4.0.6 segmentation (`data/shape/cell_clusters.csv`) was run on **Modal cloud GPUs** using the [Kraemer and Lane (2026)](https://doi.org/10.57844/arcadia-tb5a-ft98) pipeline (`cloud-scaled-cell-phenotyping`). All downstream analysis scripts, figure generation, and local fallback re-segmentation (`make segment`, `use_gpu=False`, or `--gpu`) were run on macOS (Apple silicon, at least 16 GB of RAM) with Python 3.12. Regenerating all figures and statistical summaries from the committed tables in `data/` takes under 15 s on CPU; re-running Cellpose-SAM segmentation locally across the nine brightfield fields on CPU (`make segment`, `use_gpu=False`) takes a few minutes.

## Contributing and license

See how we recognize [feedback and contributions to our code](https://github.com/Arcadia-Science/arcadia-software-handbook/blob/main/guides-and-standards/guide--credit-for-contributions.md). This repository is licensed under the MIT License (see `LICENSE`).
