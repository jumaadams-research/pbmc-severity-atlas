"""Differential abundance on kNN neighbourhoods (Milo).

Milo (Dann et al., Nat Biotechnol 2022): neighbourhoods are built and counted
with pertpy's Milo port; testing reproduces miloR::testNhoods exactly (edgeR
quasi-likelihood GLM via Rscript, TMM, k-distance weighted spatial FDR).
Rscript is used instead of rpy2 so the step has no R/Python ABI coupling.
Design: ~ 0 + severity_group + study.

Neighbourhoods are cohort-specific, so replication is assessed at the
cell-type level: per cell type, the median neighbourhood logFC and the share
of significant neighbourhoods, compared between cohorts.
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

from .utils import LOG, ensure_dir, set_plot_style



def spatial_fdr(pvalues: np.ndarray, kth_distance: np.ndarray) -> np.ndarray:
    """miloR graphSpatialFDR (k-distance weighting): weighted Benjamini-Hochberg."""
    p = np.asarray(pvalues, float)
    w = 1.0 / np.asarray(kth_distance, float)
    w[~np.isfinite(w)] = np.nanmax(w[np.isfinite(w)]) if np.isfinite(w).any() else 1.0
    ok = ~np.isnan(p)
    out = np.full_like(p, np.nan)
    o = np.argsort(p[ok])
    ps, ws = p[ok][o], w[ok][o]
    adj = ws.sum() * ps / np.cumsum(ws)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    tmp = np.empty_like(adj)
    tmp[o] = np.minimum(adj, 1.0)
    out[ok] = tmp
    return out


def run(h5ad: str, out_csv: str, out_summary: str, cfg: dict) -> None:
    import subprocess
    import tempfile
    from pathlib import Path

    import pertpy as pt

    a = ad.read_h5ad(h5ad)
    a = a[a.obs.severity_group.isin(["healthy", "mild", "severe"])].copy()
    a.X = a.layers["counts"]
    sc.pp.neighbors(a, use_rep="X_latent", n_neighbors=cfg.get("k", 30), random_state=0)
    milo = pt.tl.Milo()
    mdata = milo.load(a)
    milo.make_nhoods(mdata["rna"], prop=cfg.get("prop", 0.1), seed=0)
    milo.count_nhoods(mdata, sample_col="sample_id")
    rna = mdata["rna"]
    index_cells = np.where(rna.obs["nhood_ixs_refined"].values == 1)[0]
    kth = rna.obs["nhood_kth_distance"].values[index_cells]
    # majority label per neighbourhood
    nh = rna.obsm["nhoods"].tocsc()
    labels = rna.obs["final_label"].astype(str).values
    ann, frac = [], []
    for j in range(nh.shape[1]):
        members = nh.indices[nh.indptr[j]:nh.indptr[j + 1]]
        vc = pd.Series(labels[members]).value_counts()
        ann.append(vc.index[0])
        frac.append(vc.iloc[0] / vc.sum())
    C = mdata["milo"].X  # samples x nhoods
    C = C.toarray() if hasattr(C, "toarray") else np.asarray(C)
    counts = pd.DataFrame(C.T, columns=mdata["milo"].obs_names, index=[f"nh{j}" for j in range(C.shape[1])])
    meta = a.obs.drop_duplicates("sample_id").set_index("sample_id")[["severity_group", "study"]]
    covars = "study" if a.obs.study.nunique() > 1 else ""
    script = Path(__file__).resolve().parents[2] / "workflow" / "scripts" / "milo_edger.R"
    with tempfile.TemporaryDirectory() as td:
        counts.to_csv(f"{td}/counts.csv")
        meta.to_csv(f"{td}/samples.csv")
        subprocess.run(["Rscript", str(script), f"{td}/counts.csv", f"{td}/samples.csv", f"{td}/res.csv", covars],
                       check=True, capture_output=True)
        res = pd.read_csv(f"{td}/res.csv")
    info = pd.DataFrame({"nhood": counts.index, "nhood_annotation": ann, "nhood_annotation_frac": frac,
                         "kth_distance": kth, "n_cells": np.diff(nh.indptr)})
    res = res.merge(info, on="nhood")
    res["SpatialFDR"] = np.nan
    for c, d in res.groupby("contrast"):
        res.loc[d.index, "SpatialFDR"] = spatial_fdr(d.PValue.values, d.kth_distance.values)
    res["nhood_annotation"] = np.where(res["nhood_annotation_frac"] < cfg.get("min_annotation_frac", 0.6),
                                       "Mixed", res["nhood_annotation"].astype(str))
    ensure_dir(out_csv)
    res.to_csv(out_csv, index=False)
    alpha = cfg.get("spatial_fdr", 0.1)
    res["sig_up"] = (res.SpatialFDR < alpha) & (res.logFC > 0)
    res["sig_down"] = (res.SpatialFDR < alpha) & (res.logFC < 0)
    summ = (res.groupby(["contrast", "nhood_annotation"])
            .agg(n_nhoods=("logFC", "size"), median_logFC=("logFC", "median"),
                 frac_sig_up=("sig_up", "mean"), frac_sig_down=("sig_down", "mean")).reset_index())
    summ.to_csv(out_summary, index=False)
    LOG.info("Milo (edgeR QL): %d neighbourhoods; significant (SpatialFDR<%.2f): %s", len(counts), alpha,
             res.groupby("contrast")[["sig_up", "sig_down"]].sum().to_dict("index"))


def plot(train_csv: str, out_png: str, alpha: float = 0.1) -> None:
    import matplotlib.pyplot as plt
    set_plot_style()
    res = pd.read_csv(train_csv)
    cons = sorted(res.contrast.unique(), reverse=True)
    order = (res[res.contrast == cons[0]].groupby("nhood_annotation").logFC.median().sort_values().index)
    fig, axes = plt.subplots(1, len(cons), figsize=(4.6 * len(cons), 0.32 * len(order) + 1.6), sharey=True)
    axes = np.atleast_1d(axes)
    rng = np.random.default_rng(0)
    for ax, c in zip(axes, cons):
        d = res[res.contrast == c]
        for i, ct in enumerate(order):
            x = d[d.nhood_annotation == ct]
            y = i + rng.uniform(-0.28, 0.28, len(x))
            col = np.where(x.SpatialFDR < alpha, np.where(x.logFC > 0, "#C0392B", "#2E86C1"), "#C8C8C8")
            ax.scatter(x.logFC, y, s=7, c=col, alpha=0.8, linewidths=0)
        ax.axvline(0, color="black", lw=0.6)
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels(order)
        ax.set_xlabel("log fold change (neighbourhood abundance)")
        ax.set_title(f"Milo DA: {c}", loc="left")
    fig.tight_layout()
    ensure_dir(out_png)
    fig.savefig(out_png)
    plt.close(fig)
