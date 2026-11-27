# Documentation example: run in the prepared analysis session; see README.md.
# q.obsm["embeddings"]: completed TF-Exemplar embeddings.
# index and labels: matching species reference assets.
from collections import Counter
import numpy as np
import faiss

emb = np.array(q.obsm["embeddings"], dtype=np.float32, order="C", copy=True)
assert np.isfinite(emb).all() and (np.linalg.norm(emb, axis=1) > 0).all()
assert index.metric_type == faiss.METRIC_INNER_PRODUCT
assert index.nlist == 4096 and index.d == emb.shape[1]
faiss.normalize_L2(emb)
index.nprobe = 64
records = []
for start in range(0, q.n_obs, 128):
    distances, indices = index.search(emb[start:start + 128], 30)
    assert (indices >= 0).all() and (indices < len(labels)).all()
    assert np.isfinite(distances).all()
    for ds, ix in zip(distances, indices):
        fine = [str(x) for x in labels[ix]]
        fine_majority = Counter(fine).most_common(1)[0][0]
        records.append((fine_majority, float(ds[0])))
predicted_fine = [r[0] for r in records]
if "tf_cell_type_fine" in q.obs:
    assert q.obs["tf_cell_type_fine"].astype(str).tolist() == predicted_fine
else:
    q.obs["tf_cell_type_fine"] = predicted_fine
q.obs["tf_top1_cosine"] = [r[1] for r in records]
