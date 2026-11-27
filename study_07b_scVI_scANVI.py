# Documentation example: run in the prepared analysis session; see README.md.
import pandas as pd
import scvi

scvi.settings.seed = 0
label = adata.obs["tf_cell_type"].astype(str).str.strip()
seed = (~label.str.strip().str.casefold().isin(
    ["unknown", "unlabeled", "__unlabeled__", "nan", "none", ""]))
seed &= adata.obs["tf_uncertainty"].le(0.4)
seed &= adata.obs["tf_top1_cosine"].ge(0.65)
counts = label[seed].value_counts()
seed &= label.isin(counts[counts >= 5].index)
assert label[seed].nunique() >= 2
adata.obs["scanvi_label_input"] = pd.Categorical(
    label.where(seed, "__unlabeled__"))
adata.obs["scanvi_seed_selected"] = seed

scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key="sample_id")
model = scvi.model.SCVI(adata, n_latent=30, n_layers=2)
options = dict(accelerator="cpu", devices=1, batch_size=128,
               early_stopping=True, enable_progress_bar=False)
model.train(max_epochs=200, **options)
adata.obsm["X_scVI"] = model.get_latent_representation()
# Optional scANVI fine-tuning
classifier = scvi.model.SCANVI.from_scvi_model(
    model, labels_key="scanvi_label_input", unlabeled_category="__unlabeled__")
classifier.train(max_epochs=100, **options)
adata.obsm["X_scANVI"] = classifier.get_latent_representation()
