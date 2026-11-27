# Documentation example: run in the prepared analysis session; see README.md.
import numpy as np
import pandas as pd
from scipy import sparse
import matplotlib.pyplot as plt

original_fine = adata.obs['tf_cell_type_fine'].copy()
adata.obs['leiden'] = adata.obs['leiden'].astype(str).astype('category')
fine = adata.obs['tf_cell_type_fine']
assert fine.notna().all() and fine.astype(str).str.len().gt(0).all()
adata.obs['marker_tf_fine'] = pd.Categorical(fine.astype(str))
fine_counts = fine.astype(str).value_counts()
top20_types = sorted(fine_counts.index, key=lambda name: (-fine_counts[name], name))[:20]

# Raw-count detection; normalized expression is not recalculated after filtering.
detected = (sparse.csr_matrix(adata.layers['counts']) > 0).astype(np.int32)
total_detected = np.asarray(detected.sum(axis=0)).ravel()

def find_markers(groupby, groups):
    tables = []
    for group in groups:
        in_group = adata.obs[groupby].astype(str).eq(str(group)).to_numpy()
        n_in = int(in_group.sum())
        n_out = adata.n_obs - n_in
        assert n_in >= 2 and n_out >= 2
        n_detected = np.asarray(detected[in_group].sum(axis=0)).ravel()
        pct_in = n_detected / n_in
        pct_out = (total_detected - n_detected) / n_out
        keep = np.maximum(pct_in, pct_out) >= 0.10
        sc.tl.rank_genes_groups(
            adata, groupby=groupby, groups=[str(group)], reference='rest',
            layer='lognorm', use_raw=False, mask_var=keep,
            method='t-test', corr_method='benjamini-hochberg',
            tie_correct=False, key_added='filtered_markers'
        )
        table = sc.get.rank_genes_groups_df(adata, group=str(group), key='filtered_markers')
        pos = adata.var_names.get_indexer(table['names'])
        table.insert(0, 'group', str(group))
        table['pct_in'] = pct_in[pos]
        table['pct_out'] = pct_out[pos]
        tables.append(table)
    return pd.concat(tables, ignore_index=True)

cluster_markers = find_markers('leiden', adata.obs['leiden'].cat.categories)
fine_markers = find_markers('marker_tf_fine', top20_types)
pd.testing.assert_series_equal(adata.obs['tf_cell_type_fine'], original_fine)

# Volcano display only: retain all tested genes in the result tables.
def plot_volcano(table, title):
    pattern = r'^(?:MT-|MRP[LS]\d|RP[LS]\d+[A-Z]?(?:P\d+)?$|RPLP[012](?:P\d+)?$|RPSA(?:P\d+)?$)'
    view = table[~table['names'].str.upper().str.match(pattern)].copy()
    positive_p = view['pvals_adj'].gt(0)
    finite_y = -np.log10(view.loc[positive_p, 'pvals_adj'])
    zero_y = max(2.0, float(finite_y.max()) if len(finite_y) else 2.0) + 1
    y = np.full(len(view), zero_y)
    y[positive_p.to_numpy()] = finite_y
    colors = np.where(view['pvals_adj'].ge(0.05), '#b8bec5',
                      np.where(view['logfoldchanges'].gt(0), '#c94343', '#2b76b7'))
    fig, ax = plt.subplots(figsize=(9, 7))
    ax.scatter(view['logfoldchanges'], y, c=colors, s=7, alpha=0.55, edgecolors='none')
    ax.axvline(0, color='#777', lw=0.7, ls=':')
    ax.axhline(-np.log10(0.05), color='#777', lw=0.7, ls='--')
    ax.set(xlim=(-10, 10), ylim=(0, zero_y * 1.06), title=title,
           xlabel='log2 fold change', ylabel='-log10(BH-adjusted p)')
    fig.text(0.5, 0.02, 'Adjusted p = 0: max finite -log10(p) + 1. Values outside x limits remain in result tables.',
             ha='center', fontsize=8)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    return fig

# One volcano for each cluster and each global top20 TF fine type.
for label, table in [('Cluster', cluster_markers), ('TF fine', fine_markers)]:
    for group, result in table.groupby('group', sort=False):
        fig = plot_volcano(result, f'{label}: {group} vs rest')
        plt.show()
        plt.close(fig)
