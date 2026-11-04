.PHONY: lint
lint:
	ruff check --exit-zero .

.PHONY: format
format:
	ruff check --fix .
	ruff format .

.PHONY: pre-commit
pre-commit:
	pre-commit run --all-files

.PHONY: data
data:
	python scripts/01_download_data.py

.PHONY: segment
segment:
	python scripts/02_segment_cells.py

.PHONY: analysis
analysis:
	python scripts/03_cluster_morphotypes.py
	python scripts/05_hand_counts.py

.PHONY: figures
figures:
	python scripts/01_plot_fig1_spotassay.py
	python scripts/06_chlorophyll_per_cell.py
	python scripts/04_plot_fig3_shape_clusters.py
	python scripts/07_plot_feature_comparisons.py

.PHONY: all
all: data segment analysis figures
