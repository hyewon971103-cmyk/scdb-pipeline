# Documentation example: run in the prepared analysis session; see README.md.
# Input: full-gene raw counts retained in adata.layers['counts'].
if 'lognorm' not in adata.layers:
    adata.X = adata.layers['counts'].copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.layers['lognorm'] = adata.X.copy()

adata.X = adata.layers['lognorm'].copy()

# 2. Highly Variable Gene (HVG) Selection
sc.pp.highly_variable_genes(
    adata,
    flavor='seurat',
    min_mean=0.0125,
    max_mean=3,
    min_disp=0.5,
    inplace=True
)

# 3. Scaling (Standardize data)
sc.pp.scale(
    adata,
    zero_center=True,
    max_value=None
)
