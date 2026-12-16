QC_FLAGS ?=

.PHONY: lint
lint:
	ruff check .
	ruff format --check .

.PHONY: format
format:
	ruff check --fix .
	ruff format .

.PHONY: test
test:
	python -m unittest discover -s tests

.PHONY: pre-commit
pre-commit:
	pre-commit run --all-files

.PHONY: data
data:
	python scripts/01_download_raw_data.py

.PHONY: masks
masks:
	python scripts/01_download_raw_data.py --source bia-masks

.PHONY: segment
segment:
	python scripts/04_segment_brightfield_cells.py

.PHONY: analysis
analysis:
	python scripts/03_quantify_chloroplast_cy5.py --from-table
	python scripts/05_cluster_cell_shapes.py --from-table
	python scripts/06_summarize_hand_counts.py

.PHONY: figures
figures:
	python scripts/plotting/plot_fig1_spot_assays.py
	python scripts/plotting/plot_fig2_chloroplast_cy5.py
	python scripts/plotting/plot_fig3_shape_clusters.py
	python scripts/plotting/plot_fig4_cell_dimensions.py

.PHONY: recompute
recompute:
	python scripts/02_quantify_spot_assays.py
	python scripts/03_quantify_chloroplast_cy5.py
	python scripts/05_cluster_cell_shapes.py $(QC_FLAGS)
	python scripts/06_summarize_hand_counts.py
	python scripts/plotting/plot_fig1_spot_assays.py --from-results
	python scripts/plotting/plot_fig2_chloroplast_cy5.py --from-results
	python scripts/plotting/plot_fig3_shape_clusters.py --from-results
	python scripts/plotting/plot_fig4_cell_dimensions.py --from-results
	python scripts/plotting/plot_supp1_spot_rois.py --from-results

.PHONY: all
all:
	$(MAKE) data
	$(MAKE) segment
	$(MAKE) recompute QC_FLAGS="$(QC_FLAGS)"
