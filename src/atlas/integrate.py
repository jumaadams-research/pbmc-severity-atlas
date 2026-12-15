"""Integration methods for the benchmark. Each writes one embedding (.npz).

Batch key is the *study*, not the sample: severity is a donor-level variable,
so correcting sample-level variation would remove part of the very signal
this atlas is built to measure.

scVI/scANVI use the architecture recommended for scArches surgery
(layer norm, no batch norm, covariates encoded), so the trained scANVI model
is directly usable as the reusable reference in step 4.
"""
from __future__ import annotations

import subprocess
import time
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc
import scipy.io
import scipy.sparse as sp

from .utils import LOG, ensure_dir, write_json

SCARCHES_ARCH = dict(use_layer_norm="both", use_batch_norm="none", encode_covariates=True,
                     dropout_rate=0.2, n_layers=2)


def _hvg(a: ad.AnnData) -> ad.AnnData:
    return a[:, a.var["highly_variable"].values].copy()


def _pca(a: ad.AnnData, n_comps: int, seed: int = 0) -> np.ndarray:
    b = a.copy()
    b.X = b.layers["counts"].copy()
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    sc.pp.scale(b, max_value=10)
    sc.tl.pca(b, n_comps=n_comps, random_state=seed)
    return b.obsm["X_pca"]


def save_embedding(path, obs_names, emb, runtime_s: float, extra: dict | None = None) -> None:
    ensure_dir(path)
    np.savez_compressed(path, obs_names=np.asarray(obs_names, dtype=str), embedding=emb.astype(np.float32))
    write_json({"runtime_s": round(runtime_s, 1), "dims": int(emb.shape[1]), **(extra or {})},
               str(path).replace(".npz", ".json"))


def load_embedding(path, obs_names) -> np.ndarray:
    z = np.load(path, allow_pickle=False)
    pos = {n: i for i, n in enumerate(z["obs_names"])}
    return z["embedding"][[pos[n] for n in obs_names]]


def run_method(method: str, train_h5ad: str, out_npz: str, cfg: dict, model_dir: str | None = None,
               threads: int = 1) -> None:
    import torch
    torch.set_num_threads(max(1, threads))
    a = _hvg(ad.read_h5ad(train_h5ad))
    bk = cfg.get("batch_key", "study")
    seed = cfg.get("seed", 0)
    t0 = time.time()
    extra = {}
    if method == "pca":
        emb = _pca(a, cfg.get("n_pcs", 50), seed)
    elif method == "harmony":
        import harmonypy
        pcs = _pca(a, cfg.get("n_pcs", 50), seed)
        ho = harmonypy.run_harmony(pcs, a.obs, [bk], random_state=seed, verbose=False)
        emb = np.asarray(ho.Z_corr)
        if emb.shape[0] != a.n_obs:
            emb = emb.T
    elif method in ("scvi", "scanvi"):
        import scvi
        scvi.settings.seed = seed
        ad_ = a.copy()
        ad_.X = ad_.layers["counts"].copy()
        sv = cfg.get("scvi", {})
        if method == "scvi":
            scvi.model.SCVI.setup_anndata(ad_, layer="counts", batch_key=bk)
            m = scvi.model.SCVI(ad_, n_latent=sv.get("n_latent", 30), gene_likelihood="nb", **SCARCHES_ARCH)
            m.train(max_epochs=sv.get("max_epochs", 200), early_stopping=True, batch_size=sv.get("batch_size", 512),
                    plan_kwargs={"lr": 1e-3}, enable_progress_bar=False)
            extra["final_elbo_validation"] = float(m.history["elbo_validation"].iloc[-1, 0]) \
                if "elbo_validation" in m.history else None
        else:
            scvi_dir = Path(model_dir).parent / "scvi"
            base = scvi.model.SCVI.load(str(scvi_dir), adata=ad_)
            m = scvi.model.SCANVI.from_scvi_model(base, unlabeled_category="Unknown", labels_key="atlas_label")
            m.train(max_epochs=sv.get("scanvi_epochs", 30), n_samples_per_label=sv.get("n_samples_per_label", 100),
                    batch_size=sv.get("batch_size", 512), enable_progress_bar=False)
        emb = m.get_latent_representation()
        if model_dir:
            ensure_dir(Path(model_dir) / "x")
            m.save(model_dir, overwrite=True, save_anndata=False)
            np.savez_compressed(Path(model_dir) / "var_names.npz", var_names=np.asarray(ad_.var_names, dtype=str))
    elif method == "seurat_rpca":
        emb = _seurat_rpca(a, bk, cfg, Path(out_npz).parent / "seurat_tmp")
    else:
        raise ValueError(method)
    save_embedding(out_npz, a.obs_names, emb, time.time() - t0, extra)
    LOG.info("%s embedding %s in %.0fs", method, emb.shape, time.time() - t0)


def _seurat_rpca(a: ad.AnnData, bk: str, cfg: dict, tmp: Path) -> np.ndarray:
    """Seurat v5 IntegrateLayers(RPCAIntegration) via Rscript (needs r-seurat)."""
    tmp.mkdir(parents=True, exist_ok=True)
    scipy.io.mmwrite(tmp / "counts.mtx", sp.csr_matrix(a.layers["counts"]).T.tocoo())
    a.obs[[bk]].to_csv(tmp / "obs.csv")
    (tmp / "genes.txt").write_text("\n".join(a.var_names))
    script = Path(__file__).resolve().parents[2] / "workflow" / "scripts" / "seurat_rpca.R"
    subprocess.run(["Rscript", str(script), str(tmp), bk, str(cfg.get("n_pcs", 50))], check=True)
    import pandas as pd
    emb = pd.read_csv(tmp / "embedding.csv", index_col=0).loc[a.obs_names].values
    return emb
