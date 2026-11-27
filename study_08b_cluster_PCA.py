# Documentation example: run in the prepared analysis session; see README.md.
# Run this branch only when batch correction is not selected.
adata.X = adata.layers['lognorm'].copy()
sc.pp.highly_variable_genes(adata, flavor='seurat', min_mean=0.0125,
                          max_mean=3, min_disp=0.5, inplace=True)
sc.pp.scale(adata, zero_center=True, max_value=None)
sc.pp.pca(adata, n_comps=50, zero_center=True, svd_solver='auto', random_state=0)
sc.pp.neighbors(adata, n_neighbors=15, use_rep='X_pca',
                knn=True, method='umap', metric='euclidean', random_state=0)
sc.tl.leiden(adata, resolution=1.0, use_weights=True,
             random_state=0, directed=None, n_iterations=-1)
