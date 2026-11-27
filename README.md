# scDB pipeline

User-facing analysis examples and final Documentation for scDB Pipeline v2.

[Download Documentation.html](Documentation.html) and open it in a browser. Flow diagrams are embedded PNG images. The code examples below are extracted from this document.

## Study-level order

1. `study_01_cellranger.sh`
2. `study_02_valiDrops.R`
3. `study_03_scDblFinder.R`
4. `study_04_MAD3.R`
5. TF embedding generation (`05_run_embeddings.py`), then `study_05_TF_fine_annotation.py`.
6. `study_06_normalization.py`: save raw counts separately and normalize/log1p once. Reuse `lognorm`.
7. Assess integration with `study_07a_SCIntRuler.R`. If selected, use `study_07b_scVI_scANVI.py` with `counts` as model input.
8. Run exactly one clustering branch: `study_08a_cluster_scANVI.py` or `study_08b_cluster_PCA.py`. TF fine labels remain unchanged. `cell_composition.py` is an optional display summary.
9. `DEG.py`
10. `GO.R`, then `CellChat_export.py` and `CellChat.R`.

## Data-level order

Run `data_01_load_TF_labels.py`, `data_02_normalization_scaling.py`, and `data_03_PCA_clustering.py`. Reuse existing TF fine labels; do not rerun TF annotation. Use the same `cell_composition.py`, `DEG.py`, `GO.R`, `CellChat_export.py`, and `CellChat.R` examples afterward.

## Inputs and environments

These are session-based examples, not a turnkey command-line workflow. Load your data and define the input/output variables shown in each example before running it. Python examples assume `import scanpy as sc`; composition also uses `import pandas as pd`. Carry the same AnnData/SCE objects between consecutive steps. Load species-matched reference assets for TF annotation and GO/CellChat.

- Preserve full-gene raw counts in `adata.layers['counts']` and normalized/log1p expression in `adata.layers['lognorm']`.
- TF annotation expects completed `q.obsm['embeddings']`, a matching FAISS index and labels. Merge cell-aligned annotation/training metadata with the full-gene AnnData before normalization and integration.
- scANVI retains the documented training-seed fields; use only its latent coordinates downstream. `tf_cell_type_fine` remains the per-cell label.
- Data subsetting requires a cell-ID-aligned metadata table and the sample IDs belonging to the Data ID.
- DEG compares each Leiden cluster and each global top20 TF fine type against the remaining cells; detection threshold is 10%. These cell-level comparisons do not implement donor-aware condition testing.
- CellChat selects global top20 TF fine types excluding Unknown, then requires at least 10 cells per retained type. It reads `lognorm`, not latent coordinates.
- `05_run_embeddings.py` is a separate CUDA embedding runner. Use `--help` and `--preflight-only`; supply the model checkpoint and manifest matching `embedding_manifest.example.tsv`. Data, reference vectors and model weights are not bundled.
- Software versions are recorded in Documentation. `embedding_environment_observed.txt` records the embedding runner environment; it is not a complete lockfile. Use separate compatible R/Python environments as needed.

Monocle3 trajectory code is in preparation and is not included. Publication does not constitute a new end-to-end analysis run. Extracted Python examples were checked for syntax; execution still requires the documented inputs and installed packages.

Upstream package licenses apply. No blanket license is assigned to inherited institutional code.
