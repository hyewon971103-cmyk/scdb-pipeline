# Documentation example: run in the prepared analysis session; see README.md.
# Display only; original fine labels and downstream groups are unchanged.
fine = adata.obs['tf_cell_type_fine'].dropna().astype(str)
fine = fine[fine != '']
global_counts = fine.value_counts()
ranked = sorted(global_counts.index, key=lambda name: (-global_counts[name], name))
global_top20 = set(ranked[:20])
major_by_cluster = {}
counts_by_cluster = {}
for cid, frame in adata.obs.groupby('leiden', observed=True, sort=True):
    counts = frame['tf_cell_type_fine'].dropna().astype(str).value_counts()
    counts = counts[counts.index != '']
    counts_by_cluster[str(cid)] = (counts, len(frame))
    major_by_cluster[str(cid)] = set(counts.index[counts.eq(counts.max())]) if len(counts) else set()
selected = global_top20 | set().union(*major_by_cluster.values())
display_order = [name for name in ranked if name in selected]
composition_rows = []
for cid, (counts, total) in counts_by_cluster.items():
    for name in display_order:
        n = int(counts.get(name, 0))
        composition_rows.append(dict(cluster=cid, cell_type=name,
            cells=n, fraction=n / total, is_major=name in major_by_cluster[cid],
            display_kind='fine_label'))
    remainder = total - int(counts.reindex(display_order, fill_value=0).sum())
    if remainder:
        composition_rows.append(dict(cluster=cid, cell_type='Other',
            cells=remainder, fraction=remainder / total, is_major=False,
            display_kind='remainder'))
cluster_composition = pd.DataFrame(composition_rows)
