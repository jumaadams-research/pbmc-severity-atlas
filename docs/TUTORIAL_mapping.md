# Tutorial: project your own PBMC data onto the atlas

You need a `.h5ad` with **raw counts** (integers) for one or more PBMC samples. You do not need cell-type labels. That is what the reference gives you.

## 1. Install
```bash
git clone https://github.com/jumaadams-research/pbmc-severity-atlas && cd pbmc-severity-atlas
pip install -e .
```

## 2. Get the reference model
Either run the pipeline (`results/reference_model/`) or download the published model:
```python
from huggingface_hub import snapshot_download
model_dir = snapshot_download("jumaadams-research/pbmc-severity-atlas-scanvi")
```

## 3. Map
Command line:
```bash
atlas map --query my_pbmc.h5ad --model results/reference_model --out my_pbmc_mapped.h5ad \
          --batch-key sample_id --epochs 100 --min-confidence 0.7
```
Python:
```python
import scanpy as sc, scvi
q = sc.read_h5ad("my_pbmc.h5ad")            # raw counts in .X, Ensembl IDs or symbols as var_names
q.obs["study"] = q.obs["sample_id"]           # batch key the model was trained with
q.obs["atlas_label"] = "Unknown"
scvi.model.SCANVI.prepare_query_anndata(q, model_dir)
m = scvi.model.SCANVI.load_query_data(q, model_dir)
m.train(max_epochs=100, plan_kwargs={"weight_decay": 0.0})
q.obsm["X_scANVI"] = m.get_latent_representation()
q.obs["predicted_label"] = m.predict()
```
`atlas map` also accepts gene symbols (translated with `gene_symbols.csv`), checks that `.X` holds counts, reports the share of reference genes present, and flags low-confidence cells.

## 4. Check the mapping before trusting it
* **Gene overlap**: more than 20% of reference genes missing, and labels become unreliable.
* **Confidence**: the reference is calibrated on unseen studies (see the model card). Treat cells below ~0.7 as unassigned. Clusters of low-confidence cells often mean a population the reference does not contain, such as tissue cells or stimulated states.
* **Joint UMAP**: concatenate with the reference latent (`results/reference/ref_latent.npz`) and check that your cells overlap the reference instead of forming an island.

## 5. Compare your samples with the atlas
With `predicted_label` and a severity-like grouping, you can reuse the atlas statistics directly:
```bash
python -c "from atlas.annotate import pseudobulk; pseudobulk('mine.h5ad', 'pb_mine', {})"
Rscript workflow/scripts/edger_pseudobulk.R pb_mine de.tsv.gz comp.tsv sex 3
```
(`mine.h5ad` needs `final_label` = `predicted_label`, `layers['counts']`, and the obs columns listed in `annotate.pseudobulk`.)
