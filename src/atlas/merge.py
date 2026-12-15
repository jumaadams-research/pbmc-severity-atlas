"""Merge QC'd studies into a training cohort and a held-out cohort.

* one sample per donor (earliest sampling day) so donors are independent
  units in every downstream test;
* optional cap on cells per sample (keeps memory bounded on Kaggle/Colab and
  stops large samples dominating the latent space);
* gene space = genes shared by all studies; HVGs selected on the training
  cohort only (batch-aware, Seurat v3 on raw counts), so nothing about the
  held-out data leaks into the reference.
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

from .utils import LOG, ensure_dir, write_json


def one_sample_per_donor(a: ad.AnnData) -> tuple[ad.AnnData, list]:
    s = (a.obs[["donor_id", "sample_id", "sampling_day"]].drop_duplicates("sample_id")
         .assign(day=lambda d: d.sampling_day.fillna(-1)).sort_values(["donor_id", "day", "sample_id"]))
    keep = s.drop_duplicates("donor_id")["sample_id"]
    dropped = sorted(set(s.sample_id) - set(keep))
    return a[a.obs["sample_id"].isin(keep).values].copy(), dropped


def cap_cells(a: ad.AnnData, max_per_sample: int | None, seed: int = 0) -> ad.AnnData:
    if not max_per_sample:
        return a
    rng = np.random.default_rng(seed)
    idx = []
    for _, ix in a.obs.groupby("sample_id", observed=True).indices.items():
        idx.extend(ix if len(ix) <= max_per_sample else rng.choice(ix, max_per_sample, replace=False))
    return a[np.sort(np.array(idx))].copy()


def run(qc_files: list[str], train_studies: list[str], heldout_studies: list[str], out_train: str,
        out_heldout: str, out_info: str, cfg: dict) -> None:
    parts = []
    info = {"dropped_longitudinal_samples": {}}
    for f in qc_files:
        a = ad.read_h5ad(f)
        study = str(a.obs.study.iloc[0])
        a.obs["cohort"] = "heldout" if study in heldout_studies else "train"
        a, dropped = one_sample_per_donor(a)
        info["dropped_longitudinal_samples"][study] = dropped
        a = cap_cells(a, cfg.get("max_cells_per_sample"))
        parts.append(a)
    full = ad.concat(parts, join="inner", merge="same")
    full.obs_names_make_unique()
    for c in ["study", "cohort", "donor_id", "sample_id", "severity", "severity_group", "atlas_label",
              "atlas_parent", "sex", "assay", "dataset_id", "disease", "cell_type_author", "severity_raw"]:
        if c in full.obs:
            full.obs[c] = full.obs[c].astype(str).astype("category")
    full.layers["counts"] = full.X.copy()
    # drop genes that are essentially never detected
    sc.pp.filter_genes(full, min_cells=cfg.get("min_cells_per_gene", 10))
    train = full[full.obs.cohort == "train"].copy()
    held = full[full.obs.cohort == "heldout"].copy()
    hv = sc.pp.highly_variable_genes(train, flavor="seurat_v3", n_top_genes=cfg.get("n_hvg", 3000),
                                     batch_key="study", layer="counts", inplace=False, span=0.5)
    hvg = hv.index[hv["highly_variable"]] if hv.index.dtype == object else train.var_names[hv["highly_variable"].values]
    for x in (train, held):
        x.var["highly_variable"] = x.var_names.isin(hvg)
    ensure_dir(out_train)
    train.write_h5ad(out_train, compression="gzip")
    held.write_h5ad(out_heldout, compression="gzip")
    info.update(n_genes=int(full.n_vars), n_hvg=int(len(hvg)),
                train={"cells": train.n_obs, "donors": train.obs.donor_id.nunique(),
                       "studies": sorted(train.obs.study.unique().tolist()),
                       "donors_by_group": train.obs.drop_duplicates("donor_id").severity_group.value_counts().to_dict()},
                heldout={"cells": held.n_obs, "donors": held.obs.donor_id.nunique(),
                         "studies": sorted(held.obs.study.unique().tolist()),
                         "donors_by_group": held.obs.drop_duplicates("donor_id").severity_group.value_counts().to_dict()})
    write_json(info, out_info)
    LOG.info("train %s | heldout %s | %d genes, %d HVG", info["train"]["cells"], info["heldout"]["cells"],
             full.n_vars, len(hvg))
