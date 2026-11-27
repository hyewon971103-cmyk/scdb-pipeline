# Documentation example: run in the prepared analysis session; see README.md.
# Input: full-gene raw counts retained in adata.layers['counts'].
if 'lognorm' not in adata.layers:
    adata.X = adata.layers['counts'].copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.layers['lognorm'] = adata.X.copy()
