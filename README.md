# 2026-phaeo-pleo

[![run with conda](https://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/projects/miniconda/en/latest/)

Analysis for the observation on *Phaeodactylum tricornutum* CCAP 1055/18 grown on F/2 and on F/2 with 0.5% proteose peptone and 0.1% yeast extract. The cells were imaged on 7 May 2024. Stage coordinates in the ND2 metadata place the four or five fields per medium within a single 2–3 mm region of one well, with the two media about 10 mm apart (biological replicate *N* = 1 per medium).

## Installation

After installing [miniconda](https://docs.conda.io/projects/miniconda/en/latest/) and [mamba](https://mamba.readthedocs.io/en/latest/), create the environment from this directory:

```bash
mamba env create -n phaeo-pleo --file envs/dev.yml
conda activate phaeo-pleo
```

Re-running the Cellpose segmentation also needs the worker extra from [cloud-scaled-cell-phenotyping](https://github.com/Arcadia-Science/cloud-scaled-cell-phenotyping) (Kraemer and Lane 2026, ["Scaling single-cell phenotyping with Cellpose and cloud GPU compute"](https://doi.org/10.57844/arcadia-tb5a-ft98); software DOI [10.5281/zenodo.23547346](https://doi.org/10.5281/zenodo.23547346)), pinned in `pyproject.toml`:

```bash
pip install -e ".[segmentation]"
```

## Data

The raw ND2 files are not in this repository. They are at `s3://arcadia-microscopy-data/Hina/Cameron/20240507_Ptricorn_Pleo`. `scripts/01_download_data.py` copies the fields used here, and the original Cellpose masks from `s3://arcadia-microscopy-data/Hina/Cameron/20240507_Ptricorn_Pleo_results`, into `data/raw/` and `data/original_masks/`. Those two directories are gitignored.

The tables the figures were drawn from are committed:

- `data/chlorophyll_chloroplast_by_shape.csv` holds the 547 cells whose chloroplasts were segmented on the Cy5 plane (white top-hat and Otsu threshold, 2–15 μm equivalent diameter) and paired with the Cellpose brightfield (Mono) outline of the host cell in the same two-channel ND2 file at ≥50% overlap (408 on F/2 and 139 on the supplemented medium, four fields each). `data/chlorophyll_per_cell_original.csv` holds the 210 chloroplast objects from `DiatomChlorInt.ipynb` (5–15 μm equivalent diameter) before brightfield pairing.
- `data/shape/cell_clusters.csv`, `cell_outlines.npz`, and `cluster_crops.npy` hold the 436 filtered masks, their outlines, and the 3-row example mask sheet for the 424 single cells kept after excluding 12 masks that covered touching cells or debris (`phaeo_pleo/labels.py`).
- `data/spot_assay_cy5_quantification.csv` holds the Day-8 colony Cy5 measurements behind Figure 1 (192 spots: F/2 and Marine Broth are 3 plates each, and F/2 plus peptone and yeast extract is 2 plates). `scripts/01_quantify_spot_cy5.py` writes it from the Azure 600 Cy5 TIFFs. `fpy429p3cy5.tif` is a second scan of `fpy429p1cy5.tif` and is left out. Those TIFFs are not in this repository; pass the folder that contains them. The copies used here are in `Desktop/20240618`.
- `data/hand_counts.csv` is the per-field hand tally of oval, fusiform, and triradiate cells on the same nine brightfield fields.
- `data/three_armed_review.csv` is the cell-by-cell visual check of three-armed cells on those masks.

## Figures

From the repository root:

```bash
PYTHONPATH=. python scripts/01_quantify_spot_cy5.py /path/to/cy5_tifs
PYTHONPATH=. python scripts/01_plot_fig1_spotassay.py
PYTHONPATH=. python scripts/06_chlorophyll_per_cell.py
PYTHONPATH=. python scripts/04_plot_fig3_shape_clusters.py
PYTHONPATH=. python scripts/07_plot_feature_comparisons.py
PYTHONPATH=. python scripts/05_hand_counts.py
```

- `figures/fig1_spotassay.png`: Figure 1 (`PhaeoSpots`). Panel A is the plate photographs. Panel B is the mean colony Cy5 across the dilution series from `data/spot_assay_cy5_quantification.csv`.
- `figures/fig2_chlorophyll_by_shape.png` (and `.svg`): Figure 2 (`PhaeoChlorophyll`), comparing chloroplast Cy5 intensity between F/2 and the supplemented medium within oval-like, fusiform-like, and triradiate cells and across all morphotypes combined (547 paired cells, normalized to the F/2 median).
- `figures/fig3_shape_clusters.png` (and `.svg`): Figure 3 (`PhaeoShape`), showing example mask silhouettes, solidity against aspect ratio for the 424 single cells with non-overlapping Cellpose outlines drawn as markers, segmented shape proportions, and the hand count.
- `figures/fig4_features_by_shape_and_medium.png` (and `.svg`, plus per-shape panels `fig_features_{oval,fusiform,triradiate}_by_medium.png`): Figure 4 (`PhaeoFeatures`), comparing cell area, minor-axis width, and circularity between F/2 and the supplemented medium within each cell form.

Because all fields for a medium come from one well of one culture (*N* = 1), the Mann–Whitney *p*-values on Figures 2 and 4 and the chi-square test in `scripts/05_hand_counts.py` describe within-well separation among imaged cells rather than replication across independent cultures.

## Re-running the segmentation

`scripts/02_segment_cells.py` segments the nine brightfield fields with the Cellpose-SAM settings from cloud-scaled-cell-phenotyping and writes label images under `results/masks/`. `scripts/03_cluster_morphotypes.py` filters those masks and clusters the remaining cells. `results/` is gitignored. The figure scripts read `data/`, which holds the tables used in the publication.

## Contributing

See how we recognize [feedback and contributions to our code](https://github.com/Arcadia-Science/arcadia-software-handbook/blob/main/guides-and-standards/guide--credit-for-contributions.md).
