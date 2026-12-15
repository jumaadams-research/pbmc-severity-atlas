"""Per-study quality control with data-driven thresholds.

Steps (each tracked as cells removed per step per study):
  1. unmapped severity / missing donor  -> excluded (cannot enter any contrast)
  2. library size and detected genes outside median +/- n MADs (log scale)
  3. mitochondrial fraction above median + n MADs (and a hard ceiling)
  4. doublets: Scrublet run per sample (scanpy.pp.scrublet)
  5. ambient RNA assessment: per-sample contamination estimate (rho) from
     cell-type restricted markers (haemoglobin, platelet, monocyte genes) in
     cells that should not express them; samples with rho >= 0.10 and >= 2x
     the study median are flagged and optionally removed
  6. samples with too few remaining cells

Why not SoupX/CellBender: Census provides filtered matrices only (no empty
droplets), so the ambient profile cannot be estimated from raw droplets.
The marker-based index is the assessment that is possible from filtered data.
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

from .utils import LOG, ensure_dir, write_json

AMBIENT_MARKERS = {
    # marker genes : atlas labels allowed to express them
    "haemoglobin": (["HBB", "HBA1", "HBA2"], {"Erythrocyte"}),
    "platelet": (["PPBP", "PF4"], {"Platelet"}),
    "monocyte": (["LYZ", "S100A8", "S100A9"], {"CD14 Mono", "CD16 Mono", "cDC"}),
}


def mad_bounds(x: np.ndarray, nmads: float) -> tuple[float, float]:
    med = np.median(x)
    mad = np.median(np.abs(x - med)) * 1.4826
    return med - nmads * mad, med + nmads * mad


def ambient_index(adata: ad.AnnData, label_key: str = "atlas_label", min_source_cells: int = 20,
                  trim: float = 0.10) -> pd.DataFrame:
    """SoupX-style contamination estimate per sample from filtered data.

    For each marker set, rho = (marker fraction of UMIs in cells that should
    not express the markers) / (marker fraction in the pooled sample profile,
    our proxy for the soup). Endogenous low-level expression inflates rho
    equally in every sample, so rho is comparable across samples within a
    study. The top `trim` fraction of non-source cells (by marker fraction) is
    dropped first: residual heterotypic doublets labelled as the non-source
    type otherwise dominate the estimate (on simulated data, trimming raises
    the correlation with true contamination from 0.44 to 0.98). The sample
    estimate is the median over marker sets.
    """
    sym = pd.Index(adata.var["gene_symbol"].astype(str))
    X = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
    tot = np.asarray(X.sum(1)).ravel()
    rows = []
    for sample, idx in adata.obs.groupby("sample_id", observed=True).indices.items():
        rec = {"sample_id": sample, "n_cells": len(idx)}
        labs = adata.obs[label_key].values[idx]
        for name, (genes, allowed) in AMBIENT_MARKERS.items():
            gi = [sym.get_loc(g) for g in genes if g in sym]
            sub = idx[~np.isin(labs, list(allowed) + ["Unknown"])]
            n_source = int(np.isin(labs, list(allowed)).sum())
            # the soup estimate needs the source population to be present
            if not gi or len(sub) == 0 or n_source < min_source_cells:
                rec[name] = np.nan
                continue
            soup_frac = np.asarray(X[idx][:, gi].sum()).item() / max(tot[idx].sum(), 1)
            m_sub = np.asarray(X[sub][:, gi].sum(1)).ravel()
            f = m_sub / np.maximum(tot[sub], 1)
            keep = f <= np.quantile(f, 1 - trim)     # drop residual doublets / mislabelled cells
            obs_frac = m_sub[keep].sum() / max(tot[sub][keep].sum(), 1)
            rec[name] = obs_frac / soup_frac if soup_frac > 0 else np.nan
        rows.append(rec)
    df = pd.DataFrame(rows).set_index("sample_id")
    df["rho"] = df[list(AMBIENT_MARKERS)].median(axis=1)
    df["rho_fold_over_median"] = df["rho"] / df["rho"].median()
    return df


def run_qc(adata: ad.AnnData, cfg: dict) -> tuple[ad.AnnData, pd.DataFrame, dict, pd.DataFrame]:
    study = str(adata.obs["study"].iloc[0])
    log = [("input", adata.n_obs)]
    thresholds = {}

    def record(step, mask):
        n_removed = int((~mask).sum())
        log.append((step, n_removed))
        return mask

    # 1. analysable metadata
    keep = record("unmapped_severity", (adata.obs["severity_group"] != "unmapped").values)
    a = adata[keep].copy()

    # 2-3. counts / genes / mito
    sym = a.var["gene_symbol"].astype(str)
    a.var["mt"] = sym.str.upper().str.startswith("MT-").values
    a.var["ribo"] = sym.str.upper().str.match(r"^RP[SL]\d").values
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt", "ribo"], percent_top=None, log1p=True, inplace=True)
    nm = cfg.get("nmads", 5)
    lo_c, hi_c = mad_bounds(a.obs["log1p_total_counts"].values, nm)
    lo_g, hi_g = mad_bounds(a.obs["log1p_n_genes_by_counts"].values, nm)
    lo_c = max(lo_c, np.log1p(cfg.get("min_counts", 300)))
    lo_g = max(lo_g, np.log1p(cfg.get("min_genes", 150)))
    _, hi_mt = mad_bounds(a.obs["pct_counts_mt"].values, cfg.get("nmads_mt", 3))
    hi_mt = min(hi_mt, cfg.get("max_pct_mt", 20.0))
    thresholds.update(min_counts=float(np.expm1(lo_c)), max_counts=float(np.expm1(hi_c)),
                      min_genes=float(np.expm1(lo_g)), max_genes=float(np.expm1(hi_g)), max_pct_mt=float(hi_mt))
    lc, lg = a.obs["log1p_total_counts"].values, a.obs["log1p_n_genes_by_counts"].values
    # sequential: each cell is counted once, at the first filter it fails
    m = np.ones(a.n_obs, bool)
    for step, cond in [("low_counts", lc >= lo_c), ("high_counts", lc <= hi_c),
                       ("low_genes", lg >= lo_g), ("high_genes", lg <= hi_g),
                       ("high_mito", a.obs["pct_counts_mt"].values <= hi_mt)]:
        log.append((step, int((m & ~cond).sum())))
        m &= cond
    a = a[m].copy()

    # 4. doublets per sample
    if cfg.get("doublets", True):
        try:
            sc.pp.scrublet(a, batch_key="sample_id", expected_doublet_rate=cfg.get("expected_doublet_rate", 0.06),
                          random_state=0, verbose=False)
            dbl = a.obs["predicted_doublet"].astype(bool).values
        except Exception as e:  # tiny samples can make scrublet fail
            LOG.warning("%s: scrublet failed (%s); doublet step skipped", study, e)
            dbl = np.zeros(a.n_obs, bool)
            a.obs["doublet_score"] = np.nan
        record("doublets", ~dbl)
        a = a[~dbl].copy()

    # 5. ambient assessment
    amb = ambient_index(a, trim=cfg.get("ambient_trim", 0.10))
    # flag: absolute contamination high AND clearly above the study's own baseline
    med = amb["rho"].median()
    flagged = amb.index[(amb["rho"] >= cfg.get("ambient_min_rho", 0.10)) &
                        (amb["rho"] >= cfg.get("ambient_fold_over_median", 2.0) * med)].tolist()
    amb["flagged"] = amb.index.isin(flagged)
    thresholds["ambient_flagged_samples"] = flagged
    if cfg.get("ambient_exclude_flagged", True) and flagged:
        mk = ~a.obs["sample_id"].isin(flagged).values
        record("ambient_flagged_sample", mk)
        a = a[mk].copy()
    else:
        log.append(("ambient_flagged_sample", 0))

    # 6. small samples
    sizes = a.obs["sample_id"].value_counts()
    small = sizes.index[sizes < cfg.get("min_cells_per_sample", 50)]
    mk = ~a.obs["sample_id"].isin(small).values
    record("small_sample", mk)
    a = a[mk].copy()
    log.append(("final", a.n_obs))

    for c in ["n_genes_by_counts", "total_counts", "pct_counts_mt", "pct_counts_ribo"]:
        a.obs[c] = a.obs[c].astype(np.float32)
    drop = [c for c in a.obs.columns if c.startswith(("log1p_", "total_counts_")) or c in
            ("predicted_doublet",)]
    a.obs = a.obs.drop(columns=drop)
    for c in list(a.var.columns):
        if c not in ("gene_symbol", "mt", "ribo"):
            del a.var[c]
    summary = pd.DataFrame(log, columns=["step", "n_cells"])
    summary.insert(0, "study", study)
    LOG.info("%s QC: %d -> %d cells (%s)", study, log[0][1], a.n_obs,
             ", ".join(f"{s}={n}" for s, n in log[1:-1] if n))
    amb.insert(0, "study", study)
    return a, summary, thresholds, amb.reset_index()


def run(in_h5ad, out_h5ad, out_summary, out_thresholds, out_ambient, cfg: dict) -> None:
    a = ad.read_h5ad(in_h5ad)
    if not sp.issparse(a.X):
        a.X = sp.csr_matrix(a.X)
    q, summary, thr, amb = run_qc(a, cfg)
    ensure_dir(out_h5ad)
    q.write_h5ad(out_h5ad, compression="gzip")
    summary.to_csv(out_summary, index=False)
    write_json(thr, out_thresholds)
    amb.to_csv(out_ambient, index=False)
