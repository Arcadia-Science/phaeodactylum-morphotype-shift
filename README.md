# 2026-phaeo-pleo

[![run with conda](https://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/projects/miniconda/en/latest/)

Analysis for the observation on *Phaeodactylum tricornutum* CCAP 1055/18 grown on F/2 and on F/2 with 0.5% proteose peptone and 0.1% yeast extract. The cells were imaged on 7 May 2024.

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

- `data/chlorophyll_per_cell_original.csv` holds one row per segmented cell from the Cy5 snapshots used for Figure 2. There are 131 cells on F/2 and 79 on the supplemented medium, four fields each.
- `data/shape/cell_clusters.csv`, `cell_outlines.npz`, and `cluster_crops.npy` are the 436 cells, their outlines, and the example masks used for Figure 3. They come from the Cellpose masks on S3 after the width, area, and thickness filters described in the methods.
- `data/hand_counts.csv` is the per-field hand tally of oval, fusiform, and triradiate cells on the same nine brightfield fields.
- `data/three_armed_review.csv` is the cell-by-cell visual check of three-armed cells on those masks.

## Figures

From the repository root:

```bash
python scripts/06_chlorophyll_per_cell.py
python scripts/04_plot_fig3_shape_clusters.py
python scripts/05_hand_counts.py
```

Figure 2 divides each cell's mean Cy5 intensity by the median of the F/2 cells, so that median sits at 1. Each cell is a point. A short line marks the median of one field. The printed *p* value is a two-sided Mann–Whitney U test on the cells. Levene's test rejects equal variance for these two samples.

Figure 3 draws the shape clustering. Panel B keeps every cell as a faint point and draws that cell's own Cellpose outline as the marker where the outlines fit without overlapping.

`scripts/05_hand_counts.py` pools the hand tally and reports a chi-square test. That test treats every cell as independent.

## Re-running the segmentation

`scripts/02_segment_cells.py` segments the nine brightfield fields with the Cellpose-SAM settings from cloud-scaled-cell-phenotyping and writes label images under `results/masks/`. `scripts/03_cluster_morphotypes.py` filters those masks and clusters the remaining cells. `results/` is gitignored. The figure script reads `data/shape/`, which is the clustering in the publication.

## Contributing

See how we recognize [feedback and contributions to our code](https://github.com/Arcadia-Science/arcadia-software-handbook/blob/main/guides-and-standards/guide--credit-for-contributions.md).
