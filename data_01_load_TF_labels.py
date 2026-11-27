# Documentation example: run in the prepared analysis session; see README.md.
# Python
import pandas as pd

# cell_map_file: final-QC TF metadata with historical_cell_id and sample_id.
# sample_ids: source sample ID(s) mapped to the requested Data ID.
adata_raw = sc.read_h5ad(raw_count_file)
cell_map = pd.read_csv(cell_map_file, index_col=0, keep_default_na=False)
raw_ids = cell_map['historical_cell_id'].astype(str)
assert cell_map.index.is_unique and raw_ids.is_unique
assert raw_ids.isin(adata_raw.obs_names).all()
adata = adata_raw[raw_ids].copy()
adata.obs = cell_map.copy()
assert 'tf_cell_type_fine' in adata.obs
assert set(sample_ids).issubset(set(adata.obs['sample_id']))
adata = adata[adata.obs['sample_id'].isin(sample_ids)].copy()
assert adata.n_obs > 0
adata.layers.clear()
adata.raw = None
adata.layers['counts'] = adata.X.copy()
