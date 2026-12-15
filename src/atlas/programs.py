"""Severity-associated gene programmes with NMF (cNMF-style), replicated by projection.

Per cell type (training cohort):
  1. log-normalised expression, cell-type HVGs, genes scaled to unit variance
     without centring (keeps non-negativity, as in cNMF);
  2. k chosen by stability: NMF from several random starts, components matched
     across runs (Hungarian on cosine similarity); the largest k whose mean
     match stays above `min_stability` (finest resolution that is reproducible);
  3. per-cell usages normalised to sum to 1, averaged per sample (donor);
  4. association: usage ~ severity score (healthy 0, mild 1, severe 2) + study,
     OLS on donors; BH across all programmes.
Held-out cohort: cells are projected onto the *fixed* training loadings
(same genes, same scaling) and the same donor-level model is fitted.
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.optimize import linear_sum_assignment
from sklearn.decomposition import NMF

from .utils import LOG, bh_fdr, ensure_dir

SEV_SCORE = {"healthy": 0.0, "mild": 1.0, "severe": 2.0}


def _prep(a: ad.AnnData, genes=None, scale=None, n_hvg: int = 1500):
    b = a.copy()
    b.X = b.layers["counts"].copy()
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    if genes is None:
        sc.pp.highly_variable_genes(b, n_top_genes=min(n_hvg, b.n_vars - 1), flavor="seurat")
        genes = b.var_names[b.var.highly_variable].tolist()
    b = b[:, genes]
    X = b.X.toarray() if hasattr(b.X, "toarray") else np.asarray(b.X)
    if scale is None:
        scale = X.std(0)
        scale[scale == 0] = 1
    return np.clip(X / scale, 0, 20), genes, scale


def _stability(X, k, seeds) -> float:
    Hs = [NMF(k, init="random", random_state=s, max_iter=400, tol=1e-4).fit(X).components_ for s in seeds]
    Hs = [H / np.linalg.norm(H, axis=1, keepdims=True) for H in Hs]
    sims = []
    for H in Hs[1:]:
        S = Hs[0] @ H.T
        r, c = linear_sum_assignment(-S)
        sims.append(S[r, c].mean())
    return float(np.mean(sims))


def _donor_assoc(usage: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    import statsmodels.formula.api as smf
    rows = []
    d = usage.join(meta)
    d["sev"] = d["severity_group"].astype(str).map(SEV_SCORE).astype(float)
    d["study"] = d["study"].astype(str)
    multi = d["study"].nunique() > 1
    for p in usage.columns:
        f = f"Q('{p}') ~ sev" + (" + C(study)" if multi else "")
        try:
            m = smf.ols(f, data=d).fit()
            rows.append({"program": p, "coef": m.params["sev"], "se": m.bse["sev"], "p": m.pvalues["sev"],
                         "n_donors": int(m.nobs)})
        except Exception as e:  # pragma: no cover
            LOG.warning("assoc failed %s: %s", p, e)
    return pd.DataFrame(rows)


def run(train_h5ad: str, heldout_h5ad: str, out_csv: str, out_usage: str, cfg: dict) -> None:
    tr = ad.read_h5ad(train_h5ad)
    ho = ad.read_h5ad(heldout_h5ad)
    rng = np.random.default_rng(0)
    results, usages = [], []
    cts = cfg.get("cell_types") or tr.obs.final_label.value_counts().index[:5].tolist()
    for ct in cts:
        a = tr[tr.obs.final_label == ct]
        if a.n_obs < 300:
            continue
        if a.n_obs > cfg.get("max_cells", 15000):
            a = a[rng.choice(a.n_obs, cfg.get("max_cells", 15000), replace=False)]
        X, genes, scale = _prep(a, n_hvg=cfg.get("n_hvg", 1500))
        ks = cfg.get("ks", [4, 6, 8])
        stab = {k: _stability(X, k, cfg.get("seeds", [0, 1, 2])) for k in ks}
        stable = [kk for kk in ks if stab[kk] >= cfg.get("min_stability", 0.9)]
        k = max(stable) if stable else max(ks, key=lambda kk: stab[kk])
        model = NMF(k, init="nndsvda", random_state=0, max_iter=600, tol=1e-4)
        W = model.fit_transform(X)
        H = model.components_
        names = [f"{ct.replace(' ', '')}_P{i + 1}" for i in range(k)]
        Hz = (H - H.mean(0)) / (H.std(0) + 1e-9)        # specificity of each gene to a programme
        sym = tr.var.loc[genes, "gene_symbol"].values
        top = {n: ", ".join(sym[np.argsort(-Hz[i])[:15]]) for i, n in enumerate(names)}
        cohort_res = {}
        for cohort, obj, Wc in [("train", a, W), ("heldout", ho[ho.obs.final_label == ct], None)]:
            if obj.n_obs < 100:
                continue
            if Wc is None:
                Xq, _, _ = _prep(obj, genes=genes, scale=scale)
                Wc = model.transform(Xq)
            U = Wc / np.maximum(Wc.sum(1, keepdims=True), 1e-12)
            u = pd.DataFrame(U, columns=names, index=obj.obs_names)
            u["sample_id"] = obj.obs["sample_id"].astype(str).values
            us = u.groupby("sample_id").mean()
            n_cells = u.groupby("sample_id").size()
            us = us[n_cells.reindex(us.index) >= cfg.get("min_cells_per_sample", 10)]
            meta = obj.obs.drop_duplicates("sample_id").set_index("sample_id")[["severity_group", "study"]]
            meta.index = meta.index.astype(str)
            r = _donor_assoc(us, meta)
            r["cohort"] = cohort
            cohort_res[cohort] = r
            usages.append(us.reset_index().melt(id_vars="sample_id", var_name="program", value_name="usage")
                          .assign(cohort=cohort, cell_type=ct))
        res = cohort_res["train"].rename(columns={"coef": "coef_train", "se": "se_train", "p": "p_train",
                                                  "n_donors": "n_donors_train"}).drop(columns="cohort")
        if "heldout" in cohort_res:
            res = res.merge(cohort_res["heldout"].drop(columns="cohort").rename(
                columns={"coef": "coef_heldout", "se": "se_heldout", "p": "p_heldout",
                         "n_donors": "n_donors_heldout"}), on="program", how="left")
        res["cell_type"] = ct
        res["k"] = k
        res["stability"] = round(stab[k], 3)
        res["top_genes"] = res["program"].map(top)
        results.append(res)
        LOG.info("NMF %s: k=%d (stability %s)", ct, k, {kk: round(v, 3) for kk, v in stab.items()})
    out = pd.concat(results, ignore_index=True)
    out["fdr_train"] = bh_fdr(out["p_train"].values)
    ensure_dir(out_csv)
    out.to_csv(out_csv, index=False)
    pd.concat(usages).to_csv(out_usage, index=False)
