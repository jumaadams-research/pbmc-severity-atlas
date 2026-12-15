"""Quantitative integration benchmark with scib-metrics; method picked by score.

* Metrics are computed on cells with a known atlas label (bio-conservation
  metrics need labels), stratified-subsampled for tractability.
* Score = 0.6 x bio conservation + 0.4 x batch correction (scIB convention,
  Luecken et al. 2022), using min-max scaled metrics as in scIB.
* scANVI sees the labels during training, so its bio-conservation is
  optimistic. The table therefore also reports the ranking restricted to
  label-free methods, and the config decides which pool the selection uses.
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd

from .integrate import load_embedding
from .utils import LOG, ensure_dir, set_plot_style, write_json

SUPERVISED = {"scanvi"}


def _patch_scib_neighbors() -> None:
    """scib-metrics slices kNN arrays (non C-contiguous); umap-learn's numba
    kernels then refuse them. Make the subset contiguous. Harmless if fixed upstream."""
    import numpy as _np
    from scib_metrics.nearest_neighbors import NeighborsResults

    def subset_neighbors(self, n):
        if n > self.n_neighbors:
            raise ValueError("n must be smaller than the number of neighbors")
        return self.__class__(indices=_np.ascontiguousarray(self.indices[:, :n]),
                              distances=_np.ascontiguousarray(self.distances[:, :n]))
    NeighborsResults.subset_neighbors = subset_neighbors


def run(train_h5ad: str, emb_files: dict, out_csv: str, out_choice: str, out_fig: str, cfg: dict) -> None:
    from scib_metrics.benchmark import BatchCorrection, Benchmarker, BioConservation
    _patch_scib_neighbors()

    a = ad.read_h5ad(train_h5ad, backed="r")
    obs = a.obs[["study", "atlas_label"]].copy()
    a.file.close()
    obs = obs[obs.atlas_label != "Unknown"]
    rng = np.random.default_rng(0)
    cap = cfg.get("max_cells", 40000)
    if len(obs) > cap:
        frac = cap / len(obs)
        keep = obs.groupby(["study", "atlas_label"], observed=True, group_keys=False).apply(
            lambda d: d.sample(max(1, int(round(len(d) * frac))), random_state=0)).index
        obs = obs.loc[keep]
    b = ad.AnnData(X=np.zeros((len(obs), 1), np.float32), obs=obs)
    for m, f in emb_files.items():
        b.obsm[m] = load_embedding(f, b.obs_names)
    bm = Benchmarker(b, batch_key="study", label_key="atlas_label", embedding_obsm_keys=list(emb_files),
                     pre_integrated_embedding_obsm_key="pca" if "pca" in emb_files else None,
                     bio_conservation_metrics=BioConservation(),
                     batch_correction_metrics=BatchCorrection(),
                     n_jobs=cfg.get("n_jobs", 1), progress_bar=False)
    bm.benchmark()
    raw = bm.get_results(min_max_scale=False)
    scaled = bm.get_results(min_max_scale=True)
    types = raw.loc["Metric Type"]
    raw = raw.drop(index="Metric Type").astype(float)
    scaled = scaled.drop(index="Metric Type").astype(float)
    res = raw.copy()
    res["bio_score_scaled"] = scaled["Bio conservation"]
    res["batch_score_scaled"] = scaled["Batch correction"]
    res["total_scaled"] = scaled["Total"]
    res["supervised"] = res.index.isin(SUPERVISED)
    res.index.name = "method"
    res = res.sort_values("total_scaled", ascending=False)
    ensure_dir(out_csv)
    res.to_csv(out_csv)
    pool = res if cfg.get("selection_pool", "all") == "all" else res[~res.supervised]
    pool = pool.drop(index=[i for i in pool.index if i == "pca"], errors="ignore")
    best = pool.index[0]
    choice = {"selected": best, "pool": cfg.get("selection_pool", "all"),
              "ranking_all": res.index.tolist(),
              "ranking_label_free": res[~res.supervised].index.tolist(),
              "scores": res[["Bio conservation", "Batch correction", "Total", "total_scaled"]].round(4).to_dict("index"),
              "n_cells_scored": int(b.n_obs)}
    write_json(choice, out_choice)
    _plot(res, types, best, out_fig)
    LOG.info("Integration benchmark: selected %s (%s)", best, choice["ranking_all"])


def _plot(res: pd.DataFrame, types: pd.Series, best: str, path: str) -> None:
    import matplotlib.pyplot as plt
    set_plot_style()
    metrics = [c for c in types.index if types[c] in ("Bio conservation", "Batch correction")]
    order = res.index.tolist()
    M = res.loc[order, metrics]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(1.0 * len(metrics) + 4.5, 0.55 * len(order) + 1.6),
                                  gridspec_kw={"width_ratios": [len(metrics), 3]})
    ax.imshow(M.values, cmap="YlGnBu", vmin=0, vmax=1, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            ax.text(j, i, f"{M.values[i, j]:.2f}", ha="center", va="center", fontsize=7,
                    color="white" if M.values[i, j] > 0.6 else "black")
    ax.set_xticks(range(len(metrics)))
    ax.set_xticklabels([m.replace(" ", "\n") for m in metrics], fontsize=7, rotation=0)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{m}{'  ★' if m == best else ''}" for m in order])
    nb = sum(types[m] == "Bio conservation" for m in metrics)
    ax.axvline(nb - 0.5, color="white", lw=3)
    ax.set_title("Bio conservation  |  Batch correction", loc="left")
    y = np.arange(len(order))
    ax2.barh(y - 0.2, res.loc[order, "bio_score_scaled"], 0.4, label="bio", color="#59A14F")
    ax2.barh(y + 0.2, res.loc[order, "batch_score_scaled"], 0.4, label="batch", color="#4E79A7")
    ax2.scatter(res.loc[order, "total_scaled"], y, color="black", zorder=3, label="total")
    ax2.set_yticks([])
    ax2.invert_yaxis()
    ax2.set_xlim(0, 1.05)
    ax2.set_title("Aggregate (scaled)")
    ax2.legend(loc="lower right", fontsize=7)
    fig.tight_layout()
    ensure_dir(path)
    fig.savefig(path)
    plt.close(fig)
