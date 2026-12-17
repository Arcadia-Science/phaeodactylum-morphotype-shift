# phaeodactylum-morphotype-shift

[![Arcadia Pub](https://img.shields.io/badge/Arcadia-Pub-596F74.svg)](https://doi.org/10.82153/vm8k-0x77)

## Purpose

This repository accompanies the Arcadia Science pub "[Peptone and yeast extract shift morphotype balance in *Phaeodactylum tricornutum*](https://doi.org/10.82153/vm8k-0x77)." It contains the analysis code and processed data tables for our observation on *Phaeodactylum tricornutum* grown on F/2 agar, F/2 agar supplemented with 0.5% proteose peptone and 0.1% yeast extract, and Marine Broth 2216 agar, following up on "[Morphological transformation of *Chlamydomonas smithii* grown in Marine Broth medium](https://doi.org/10.57844/arcadia-q58n-51bk)."

The codebase covers two experiments:

- **Spot assays across four strains:** Day-8 six-step tenfold serial dilutions (`1:1` to `1:100k`) of UTEX 646, CCMP 2560, CCAP 1055/1, and axenic CCAP 1055/18 across F/2, supplemented F/2, and Marine Broth 2216 agar, quantified by colony Cy5 chlorophyll autofluorescence (*n* = 192 spots across eight replicate plates).
- **Single-cell morphology and chloroplast autofluorescence in axenic CCAP 1055/18:** Cellpose-SAM brightfield morphometry and *k*-means shape clustering (*n* = 424 single cells), manual brightfield morphotype counts (*n* = 537 cells across nine fields), and Cy5 chloroplast fluorescence measurements (*n* = 210 chloroplasts across eight fields) comparing F/2 against supplemented F/2 agar.

## Installation and setup

This repository requires Python 3.12. Create a virtual environment, install the pinned core dependencies from `requirements.lock`, and install the local `phaeo_pleo` package:

```bash
git clone https://github.com/Arcadia-Science/phaeodactylum-morphotype-shift.git
cd phaeodactylum-morphotype-shift
python3.12 -m venv venv
source venv/bin/activate
pip install -r requirements.lock
pip install --no-deps -e .
```

The reference segmentation in `data/shape/cell_clusters.csv` was generated with Cellpose-SAM v4.0.6 on Modal cloud GPUs using the [Kraemer and Lane (2026)](https://doi.org/10.57844/arcadia-tb5a-ft98) pipeline (`cloud-scaled-cell-phenotyping`, software DOI [10.5281/zenodo.23547346](https://doi.org/10.5281/zenodo.23547346)). To re-run Cellpose-SAM locally from raw ND2 files (`scripts/04_segment_brightfield_cells.py`), also install the `segmentation` extra:

```bash
pip install -r requirements-segmentation.lock
pip install --no-deps -e .
```

On Linux x86_64, use the PyTorch CPU index to avoid downloading CUDA wheels when running on CPU:

```bash
pip install --extra-index-url https://download.pytorch.org/whl/cpu -e ".[segmentation]" -c requirements-segmentation.lock
```

First-time execution of `scripts/04_segment_brightfield_cells.py` downloads Cellpose-SAM (`cpsam`) weights (~1 GB) into `~/.cellpose/models/`. Figure styling (`phaeo_pleo/pubfig.py` via `arcadia-pycolor`) uses **Atkinson Hyperlegible Next** and **Atkinson Hyperlegible Mono** when installed on your system and falls back to default Matplotlib fonts otherwise without changing plotted values.

## Repository structure

```text
phaeodactylum-morphotype-shift/
├── data/
│   ├── shape/
│   │   ├── cell_clusters.csv              # 436 pre-QC Cellpose-SAM masks and raw k-means clusters
│   │   ├── cell_clusters_postQC.csv       # 424 post-QC single cells with final shape labels (Figures 3, 4)
│   │   ├── cell_outlines.npz              # Normalized cell contours for Figure 3B
│   │   └── cluster_crops.npy              # Curated example mask silhouettes for Figure 3A
│   ├── chloroplast_cy5_intensity.csv      # 210 Cy5-segmented chloroplasts (Figure 2)
│   ├── fig1_plate_photos.npz              # Cropped RGB plate thumbnails from S-BIAD4366 (Figure 1A)
│   ├── hand_counts.csv                    # Manual field tallies of 537 cells (Table 1, Figure 3D)
│   ├── spot_assay_cy5_quantification.csv  # Colony Cy5 intensity across 192 spots (Figure 1B)
│   └── three_armed_review.csv             # Visual curation leaving 424 single cells (Figures 3, 4)
├── phaeo_pleo/                            # Shared configuration, shape metrics, labels, and styling
├── scripts/
│   ├── 01_download_raw_data.py            # Download raw images or reference masks from BioImage Archive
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
├── CITATION.cff
├── LICENSE
├── Makefile
├── README.md
├── pyproject.toml
├── requirements.lock
└── requirements-segmentation.lock
```

## Reproducing the analysis and figures

Committed CSVs and NumPy caches in `data/` let you reproduce every statistical summary and figure offline from a fresh clone (outputs are written to `results/` and `figures/`):

```bash
make analysis
make figures
make test
```

- `make analysis` runs `03_quantify_chloroplast_cy5.py --from-table`, `05_cluster_cell_shapes.py --from-table`, and `06_summarize_hand_counts.py`, writing `results/cell_clusters_postQC.csv` and `results/table1_hand_counts.csv`.
- `make figures` generates Figures 1–4 as 300 DPI PNG, SVG, and PDF files in `figures/`. Pass `--from-results` to any plotting script (including `plot_supp1_spot_rois.py`) after `make recompute` to plot from newly computed tables in `results/` instead of `data/`.
- `make test` runs the unit and data-invariant test suite (`tests/test_phaeo_pleo.py`).

### Expected outputs

Running `make analysis` on `data/` prints and writes these exact reference values:

- **Chloroplast Cy5 intensity (Figure 2):** *n* = 131 chloroplasts on F/2 (median 1.00) vs. *n* = 79 on supplemented F/2 (median 0.78); two-sided Mann–Whitney *U* = 7,882, *p* = 2.21e-10.
- **Post-QC single-cell morphometry (Figures 3–4):** 424 post-QC cells (from 436 pre-QC masks) — 264 on F/2 (`182` oval-like, `57` fusiform-like, `25` triradiate) and 160 on supplemented F/2 (`31` oval-like, `70` fusiform-like, `59` triradiate).
- **Hand-counted morphotypes (Table 1, Figure 3D):** 537 cells — 362 on F/2 (`162` oval, `140` fusiform, `60` triradiate) and 175 on supplemented F/2 (`14` oval, `76` fusiform, `85` triradiate); chi-square test `χ² = 94.0, df = 2, p = 3.9e-21`.

### Re-running from raw image files

Large raw ND2 and TIFF files are not tracked in git. To reproduce the exact `436` pre-QC and `424` post-QC tables and figures from the raw images without re-running Cellpose locally, download the raw images (`make data`) and archived Modal reference label TIFFs (`make masks`) from the BioImage Archive ([S-BIAD4366](https://www.ebi.ac.uk/biostudies/studies/S-BIAD4366)), then run `make recompute`:

```bash
make data && make masks && make recompute
```

To re-run Cellpose-SAM segmentation locally instead (requires the `[segmentation]` extra; defaults to CPU via `use_gpu=False`, or pass `--gpu` to `04_segment_brightfield_cells.py`), pass `QC_FLAGS=--skip-qc-check` so `05_cluster_cell_shapes.py` matches the 22 curated QC overrides by cell geometry rather than failing on shifted local mask IDs:

```bash
make all QC_FLAGS=--skip-qc-check
# Or, if raw files are already in data/raw/:
make segment && make recompute QC_FLAGS=--skip-qc-check
```

## Data availability

All raw and processed imaging datasets are deposited in the **BioImage Archive** under accession [S-BIAD4366](https://www.ebi.ac.uk/biostudies/studies/S-BIAD4366) (DOI: [10.6019/S-BIAD4366](https://doi.org/10.6019/S-BIAD4366)) across three study components:

1. **`spot_assay_plates_azure600`:** Eight Day-8 RGB plate photographs (visual reference), eight quantified 16-bit Cy5 chlorophyll fluorescence plate scans, and `spot_assay_cy5_quantification.csv`.
2. **`brightfield_morphology_time_series`:** Nine 10-frame brightfield ND2 time series (`2304 × 2304` px, `0.1625 μm/px`), archived Cellpose-SAM label TIFFs and overlays in `processed/`, `cell_clusters.csv`, `hand_counts.csv`, and `three_armed_review.csv`.
3. **`chlorophyll_cy5_two_channel_snapshots`:** Eight two-channel (Cy5 and brightfield) ND2 snapshots (`2304 × 2304` px, `0.1625 μm/px`) and `chloroplast_cy5_intensity.csv`.

The BioImage Archive replaces `+` with `_plus_` in filenames; `phaeo_pleo.config.resolve_raw_path` handles both naming conventions automatically.

## Compute specifications

The reference Cellpose-SAM v4.0.6 segmentation was run on Modal cloud GPUs (`cloud-scaled-cell-phenotyping`). Downstream analysis, figure generation, and local fallback segmentation were run on macOS (Apple silicon, 16 GB RAM) with Python 3.12; offline reproduction from `data/` finishes in under 15 s on CPU, and local CPU segmentation across the nine brightfield fields takes a few minutes.

## Contributing and license

See how we recognize [feedback and contributions to our code](https://github.com/Arcadia-Science/arcadia-software-handbook/blob/main/guides-and-standards/guide--credit-for-contributions.md). This repository is licensed under the MIT License (see `LICENSE`).
