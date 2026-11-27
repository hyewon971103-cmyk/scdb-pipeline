# Documentation example: run in the prepared analysis session; see README.md.
# Python
# 1. Principal Component Analysis (PCA)
sc.pp.pca(
    adata,
    n_comps=50,
    zero_center=True,
    svd_solver='auto',
    random_state=0
)

# 2. Neighbor Graph Generation (Calculate cell-to-cell similarity based on PCA results)
sc.pp.neighbors(
    adata,
    n_neighbors=15,
    n_pcs=None,
    use_rep=None,
    knn=True,
    method='umap',
    metric='euclidean',
    random_state=0
)

# 3. Non-linear Dimensionality Reduction (tSNE, UMAP)
sc.tl.tsne(
    adata,
    n_pcs=None,
    use_rep=None,
    perplexity=30,
    early_exaggeration=12,
    learning_rate=1000,
    random_state=0
)

sc.tl.umap(
    adata,
    min_dist=0.5,
    spread=1.0,
    n_components=2,
    init_pos='random',
    random_state=0
)

# 4. Clustering - Using the Leiden algorithm
sc.tl.leiden(
    adata,
    resolution=1.0,
    use_weights=True,
    random_state=0,
    directed=None,
    n_iterations=-1
)
