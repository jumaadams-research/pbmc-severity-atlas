"""CELLxGENE Census access: discover candidate studies and download them.

Severity and sampling day are *author* metadata. Census standardises only
schema fields (donor_id, sex, disease, development_stage, cell_type, assay,
tissue...), so for harmonisation we download each study's original H5AD
(`download_source_h5ad`), which carries every author column, and subset it
to blood/PBMC, primary data, the target disease and healthy controls.
"""
from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from .utils import LOG, ensure_dir


def discover(census_cfg: dict, out_csv: str | Path) -> pd.DataFrame:
    import cellxgene_census

    disease, control = census_cfg["disease"], census_cfg.get("control_disease", "normal")
    filt = (f"tissue_general == '{census_cfg.get('tissue_general', 'blood')}' and is_primary_data == True "
            f"and disease in ['{disease}', '{control}']")
    with cellxgene_census.open_soma(census_version=census_cfg.get("version", "stable")) as census:
        obs = cellxgene_census.get_obs(census, census_cfg.get("organism", "homo_sapiens"), value_filter=filt,
                                       column_names=["dataset_id", "donor_id", "disease", "assay", "tissue",
                                                     "suspension_type"])
        datasets = census["census_info"]["datasets"].read().concat().to_pandas()
    assays = set(census_cfg.get("assays", []))
    if assays:
        obs = obs[obs["assay"].isin(assays)]
    if census_cfg.get("suspension_type"):
        obs = obs[obs["suspension_type"] == census_cfg["suspension_type"]]
    g = obs.groupby("dataset_id")
    tab = pd.DataFrame({
        "n_cells": g.size(),
        "n_donors_disease": g.apply(lambda d: d.loc[d.disease == disease, "donor_id"].nunique()),
        "n_donors_control": g.apply(lambda d: d.loc[d.disease == control, "donor_id"].nunique()),
        "assays": g["assay"].agg(lambda s: ";".join(sorted(set(s)))),
        "tissues": g["tissue"].agg(lambda s: ";".join(sorted(set(s)))),
    }).reset_index()
    tab = tab.merge(datasets[["dataset_id", "collection_name", "dataset_title", "citation",
                              "collection_doi"]], on="dataset_id", how="left")
    tab["eligible"] = (tab.n_donors_disease >= census_cfg.get("min_disease_donors", 5))
    tab = tab.sort_values(["eligible", "n_donors_disease"], ascending=False)
    ensure_dir(out_csv)
    tab.to_csv(out_csv, index=False)
    LOG.info("%d candidate datasets, %d eligible", len(tab), int(tab.eligible.sum()))
    return tab


def download_study(dataset_id: str, out_path: str | Path, census_cfg: dict) -> None:
    import cellxgene_census

    out_path = Path(out_path)
    tmp = out_path.with_suffix(".source.h5ad")
    ensure_dir(out_path)
    if not tmp.exists():
        cellxgene_census.download_source_h5ad(dataset_id, to_path=str(tmp),
                                              census_version=census_cfg.get("version", "stable"))
    a = ad.read_h5ad(tmp)
    keep = np.ones(a.n_obs, bool)
    if "is_primary_data" in a.obs:
        keep &= a.obs["is_primary_data"].astype(bool).values
    keep &= a.obs["disease"].isin([census_cfg["disease"], census_cfg.get("control_disease", "normal")]).values
    tg = census_cfg.get("tissue_keep", ["blood", "peripheral blood mononuclear cell", "venous blood"])
    if "tissue" in a.obs:
        keep &= a.obs["tissue"].astype(str).isin(tg).values
    a = a[keep].copy()
    # CELLxGENE schema: if X is normalised, raw counts live in .raw.X
    if a.raw is not None:
        a = ad.AnnData(X=a.raw.X, obs=a.obs, var=a.raw.var.loc[:, []].join(a.var, how="left"), uns=a.uns)
    if "feature_name" not in a.var:
        a.var["feature_name"] = a.var_names
    _assert_counts(a)
    cap = census_cfg.get("max_cells_per_study")
    if cap and a.n_obs > cap:
        a = a[np.random.default_rng(0).choice(a.n_obs, cap, replace=False)].copy()
    a.uns["source_dataset_id"] = dataset_id
    a.write_h5ad(out_path, compression="gzip")
    LOG.info("%s -> %s (%d cells)", dataset_id, out_path, a.n_obs)


def _assert_counts(a) -> None:
    X = a.X[:2000]
    data = X.data if hasattr(X, "data") else np.asarray(X).ravel()
    if data.size and not np.allclose(data[:50000], np.round(data[:50000])):
        raise ValueError("Matrix does not look like raw counts; this study cannot be used for "
                         "count-based models (scVI, pseudobulk). Exclude it in config.")
