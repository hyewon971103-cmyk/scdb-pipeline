# Documentation example: run in the prepared analysis session; see README.md.
# Python: normalized/log1p expression from the Normalization step.
import numpy as np
import pandas as pd
from scipy import sparse, io

original_fine = adata.obs['tf_cell_type_fine'].copy()
fine = original_fine.astype(str)
counts = fine[~fine.str.strip().str.casefold().eq('unknown')].value_counts()
top20 = sorted(counts.index, key=lambda name: (-counts[name], name))[:20]
eligible = [name for name in top20 if counts[name] >= 10]
assert len(eligible) >= 2, 'At least two eligible TF fine groups are required.'
selected = adata[fine.isin(eligible)].copy()
expression = sparse.csr_matrix(selected.layers['lognorm'])
assert selected.var_names.is_unique
assert np.isfinite(expression.data).all() and (expression.data >= 0).all()
metadata = selected.obs[['tf_cell_type_fine']].copy()
metadata['tf_group'] = metadata['tf_cell_type_fine']
metadata['analysis_unit'] = 'pooled'
io.mmwrite('expression.mtx', sparse.coo_matrix(expression.T))
pd.Series(selected.var_names).to_csv('genes.txt', index=False, header=False)
metadata.to_csv('metadata.csv')
pd.testing.assert_series_equal(adata.obs['tf_cell_type_fine'], original_fine)
