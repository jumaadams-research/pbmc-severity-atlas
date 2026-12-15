"""Cell-cell communication with LIANA (consensus resource, rank aggregation).

LIANA is run per severity group on log-normalised expression, with gene
symbols as features. An interaction (source, target, ligand, receptor) is a
"severity-gained" finding when it is specific in the severe group
(specificity_rank < alpha) and not specific in healthy (rank > beta, or absent).
"Severity-lost" is the reverse. The same calls are made in the held-out
cohort, so replication is a direct set comparison.

Limitation (stated in the report): group-level CCC pools donors; it ranks
interactions, it does not test donor-level differences.
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

from .utils import LOG, ensure_dir

KEY = ["source", "target", "ligand_complex", "receptor_complex"]


def _liana_group(a: ad.AnnData, cfg: dict) -> pd.DataFrame:
    import liana as li
    b = ad.AnnData(X=a.layers["counts"].copy(), obs=a.obs[["final_label"]].copy())
    b.var_names = a.var["gene_symbol"].astype(str).values
    b.var_names_make_unique()
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    vc = b.obs.final_label.value_counts()
    b = b[b.obs.final_label.isin(vc.index[vc >= cfg.get("min_cells", 20)])].copy()
    b.obs["final_label"] = b.obs["final_label"].astype(str).astype("category")
    li.mt.rank_aggregate(b, groupby="final_label", resource_name=cfg.get("resource", "consensus"),
                         expr_prop=cfg.get("expr_prop", 0.1), use_raw=False, n_perms=cfg.get("n_perms", 100),
                         seed=0, verbose=False)
    return b.uns["liana_res"]


def run(h5ad: str, out_csv: str, out_calls: str, cfg: dict) -> None:
    a = ad.read_h5ad(h5ad)
    rng = np.random.default_rng(0)
    res = []
    for g in ["healthy", "mild", "severe"]:
        s = a[a.obs.severity_group == g]
        cap = cfg.get("max_cells_per_group", 30000)
        if s.n_obs > cap:
            s = s[rng.choice(s.n_obs, cap, replace=False)]
        if s.n_obs < 200:
            continue
        r = _liana_group(s.copy(), cfg)
        r["severity_group"] = g
        res.append(r)
    res = pd.concat(res, ignore_index=True)
    ensure_dir(out_csv)
    res.to_csv(out_csv, index=False)
    alpha, beta = cfg.get("specific_rank", 0.05), cfg.get("nonspecific_rank", 0.2)
    piv = res.pivot_table(index=KEY, columns="severity_group", values="specificity_rank", aggfunc="min")
    for g in ["healthy", "severe"]:
        if g not in piv:
            piv[g] = np.nan
    gained = piv[(piv["severe"] < alpha) & ((piv["healthy"] > beta) | piv["healthy"].isna())]
    lost = piv[(piv["healthy"] < alpha) & ((piv["severe"] > beta) | piv["severe"].isna())]
    calls = pd.concat([gained.assign(direction="gained_in_severe"), lost.assign(direction="lost_in_severe")])
    calls = calls.reset_index()
    calls.to_csv(out_calls, index=False)
    LOG.info("LIANA %s: %d interactions scored; %d gained / %d lost in severe", h5ad, len(piv), len(gained),
             len(lost))
