# Documentation example: run in the prepared analysis session; see README.md.
sc.pp.neighbors(adata, use_rep='X_scANVI', n_neighbors=15,
                metric='euclidean', random_state=0,
                key_added='scanvi_neighbors')
sc.tl.leiden(adata, neighbors_key='scanvi_neighbors', resolution=1.0,
             random_state=0, key_added='leiden_scanvi',
             flavor='leidenalg', directed=True, n_iterations=-1)
adata.obs['leiden'] = adata.obs['leiden_scanvi'].copy()
