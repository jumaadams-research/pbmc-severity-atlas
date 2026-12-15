"""Assemble analysis-ready objects for both cohorts.

Final cell-type label:
  * training cohort: harmonised author label; scANVI prediction where the
    author label is missing or coarser than the atlas ("Unknown");
  * held-out cohort: the reference-mapped label (what a new user of the atlas
    would get), or the author label if `heldout_label_source: author`.
Latent space: the benchmark-selected embedding for the training cohort; the
scArches latent for the held-out cohort. A joint UMAP of reference + query
latent (scANVI space) is computed for figures and the explorer.
"""
from __future__ import annotations

import json

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

from .integrate import load_embedding
from .utils import LOG, ensure_dir


def run(train_h5ad, mapped_h5ad, ref_latent_npz, choice_json, emb_dir, out_train, out_heldout, out_umap_csv,
        cfg: dict) -> None:
    choice = json.load(open(choice_json))["selected"]
    tr = ad.read_h5ad(train_h5ad)
    z = np.load(ref_latent_npz)
    pos = {n: i for i, n in enumerate(z["obs_names"])}
    ix = [pos[n] for n in tr.obs_names]
    ref_lat, ref_pred = z["embedding"][ix], z["predicted"][ix]
    author = tr.obs["atlas_label"].astype(str).values
    tr.obs["final_label"] = pd.Categorical(np.where(author == "Unknown", ref_pred, author))
    tr.obs["label_source"] = pd.Categorical(np.where(author == "Unknown", "scANVI", "author"))
    tr.obsm["X_latent"] = load_embedding(f"{emb_dir}/{choice}.npz", tr.obs_names)
    tr.obsm["X_scANVI"] = ref_lat
    tr.uns["latent_method"] = choice

    q = ad.read_h5ad(mapped_h5ad)
    src = cfg.get("heldout_label_source", "predicted")
    qa = q.obs["atlas_label"].astype(str).values
    q.obs["final_label"] = pd.Categorical(q.obs["predicted_label"].astype(str) if src == "predicted"
                                          else np.where(qa == "Unknown", q.obs["predicted_label"].astype(str), qa))
    q.obs["label_source"] = src
    q.obsm["X_latent"] = q.obsm["X_scANVI"]
    q.uns["latent_method"] = "scanvi_query"

    # joint UMAP in the shared scANVI space
    j = ad.AnnData(X=np.zeros((tr.n_obs + q.n_obs, 1), np.float32),
                   obs=pd.DataFrame(index=list(tr.obs_names) + list(q.obs_names)))
    j.obsm["X"] = np.vstack([ref_lat, q.obsm["X_scANVI"]])
    sc.pp.neighbors(j, use_rep="X", n_neighbors=15, random_state=0)
    sc.tl.umap(j, random_state=0, min_dist=0.3)
    um = pd.DataFrame(j.obsm["X_umap"], index=j.obs_names, columns=["umap1", "umap2"])
    tr.obsm["X_umap"] = um.loc[tr.obs_names].values
    q.obsm["X_umap"] = um.loc[q.obs_names].values
    ensure_dir(out_umap_csv)
    um.to_csv(out_umap_csv)
    for x, f in [(tr, out_train), (q, out_heldout)]:
        x.write_h5ad(f, compression="gzip")
    LOG.info("Annotated: train latent=%s; labels %s", choice, tr.obs.final_label.value_counts().to_dict())


def pseudobulk(h5ad: str, out_dir: str, cfg: dict) -> None:
    """Sum raw counts per (sample, cell type); write one genes x samples matrix per cell type.

    Donor (= sample, one per donor) is the unit of replication, not the cell.
    """
    from pathlib import Path
    import scipy.sparse as sp

    a = ad.read_h5ad(h5ad)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    X = a.layers["counts"].tocsr() if sp.issparse(a.layers["counts"]) else sp.csr_matrix(a.layers["counts"])
    meta_cols = ["sample_id", "donor_id", "study", "severity", "severity_group", "severity_ordinal", "age", "sex",
                 "sampling_day"]
    smeta = a.obs[meta_cols].drop_duplicates("sample_id").set_index("sample_id")
    min_cells = cfg.get("min_cells_per_pseudobulk", 10)
    comp = pd.crosstab(a.obs["sample_id"], a.obs["final_label"])
    comp.to_csv(out / "composition_counts.csv")
    smeta.loc[comp.index].to_csv(out / "samples.csv")
    genes = pd.DataFrame({"gene_id": a.var_names, "gene_symbol": a.var["gene_symbol"].values})
    genes.to_csv(out / "genes.csv", index=False)
    manifest = []
    for ct in comp.columns:
        if ct == "Unknown":
            continue
        cols, mats = [], []
        for s in comp.index:
            if comp.loc[s, ct] < min_cells:
                continue
            idx = np.where((a.obs["sample_id"].values == s) & (a.obs["final_label"].values == ct))[0]
            mats.append(np.asarray(X[idx].sum(0)).ravel())
            cols.append(s)
        if len(cols) < cfg.get("min_samples_per_celltype", 6):
            continue
        M = pd.DataFrame(np.vstack(mats).T.astype(np.int64), index=a.var_names, columns=cols)
        fn = f"pb_{ct.replace(' ', '_')}.csv.gz"
        M.to_csv(out / fn, compression="gzip")
        manifest.append({"cell_type": ct, "file": fn, "n_samples": len(cols),
                         "n_cells": int(comp.loc[cols, ct].sum())})
    pd.DataFrame(manifest).to_csv(out / "manifest.csv", index=False)
    LOG.info("Pseudobulk %s: %d cell types", h5ad, len(manifest))
