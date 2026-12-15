"""Static, dependency-free UMAP explorer for GitHub Pages.

Writes `index.html` + `data.json` (downsampled cells, colour fields, quantised
expression for marker and top-DE genes). Open locally with any static server
(`python -m http.server`) or publish the folder with GitHub Pages.
"""
from __future__ import annotations

import base64
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from .utils import COHORT_COLORS, SEVERITY_COLORS, label_palette

MARKERS = ["CD3E", "CD4", "CD8A", "FOXP3", "NKG7", "GNLY", "MS4A1", "CD79A", "JCHAIN", "CD14", "LYZ",
           "FCGR3A", "FCER1A", "LILRA4", "PPBP", "ISG15", "IFI27", "HLA-DRA", "S100A8", "CD163", "MKI67"]


def build(train_h5ad: str, heldout_h5ad: str, de_train: str, out_dir: str, cfg: dict) -> None:
    import scipy.sparse as sp
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    parts = []
    for f in (train_h5ad, heldout_h5ad):
        a = ad.read_h5ad(f)
        n = min(a.n_obs, cfg.get("max_cells", 40000) // 2)
        a = a[np.random.default_rng(0).choice(a.n_obs, n, replace=False)].copy()
        parts.append(a)
    de = pd.read_csv(de_train, sep="\t")
    top = (de[de.FDR < 0.05].sort_values("FDR").gene_symbol.dropna().drop_duplicates()
           .head(cfg.get("n_de_genes", 30)).tolist())
    genes = list(dict.fromkeys(MARKERS + top))
    fields = {"final_label": "Cell type", "severity_group": "Severity", "study": "Study", "cohort": "Cohort"}
    rec = {"n": 0, "x": [], "y": [], "fields": {}, "genes": {}, "conf": []}
    obs = pd.concat([p.obs[list(fields)].astype(str) for p in parts])
    U = np.vstack([np.asarray(p.obsm["X_umap"]) for p in parts])
    U = (U - U.min(0)) / (U.max(0) - U.min(0))
    rec["n"] = len(obs)
    rec["x"] = np.round(U[:, 0], 4).tolist()
    rec["y"] = np.round(U[:, 1], 4).tolist()
    pals = {"final_label": label_palette(obs.final_label), "severity_group": SEVERITY_COLORS,
            "cohort": COHORT_COLORS, "study": label_palette(obs.study)}
    for k, title in fields.items():
        cats = sorted(obs[k].unique())
        rec["fields"][k] = {"title": title, "categories": cats,
                            "colors": [pals[k].get(c, "#999999") for c in cats],
                            "codes": obs[k].map({c: i for i, c in enumerate(cats)}).astype(int).tolist()}
    conf = np.concatenate([np.ones(parts[0].n_obs), parts[1].obs["prediction_confidence"].values])
    rec["conf"] = np.round(conf, 3).tolist()
    for g in genes:
        vals = []
        for p in parts:
            hit = np.where(p.var["gene_symbol"].astype(str).values == g)[0]
            if len(hit) == 0:
                break
            c = p.layers["counts"][:, hit[0]]
            c = np.asarray(c.todense()).ravel() if sp.issparse(c) else np.asarray(c).ravel()
            lib = np.asarray(p.layers["counts"].sum(1)).ravel()
            vals.append(np.log1p(c / np.maximum(lib, 1) * 1e4))
        if len(vals) != 2:
            continue
        v = np.concatenate(vals)
        mx = np.quantile(v, 0.995) or v.max() or 1
        q = np.clip(np.round(v / mx * 255), 0, 255).astype(np.uint8)
        rec["genes"][g] = {"max": round(float(mx), 3), "b64": base64.b64encode(q.tobytes()).decode()}
    meta = {"title": cfg.get("title", "PBMC severity atlas"), "subtitle": cfg.get("subtitle", ""),
            "n_cells_total": int(sum(ad.read_h5ad(f, backed="r").n_obs for f in (train_h5ad, heldout_h5ad)))}
    rec["meta"] = meta
    (out / "data.json").write_text(json.dumps(rec, separators=(",", ":")))
    tpl = (Path(__file__).parent / "explorer_template.html").read_text()
    (out / "index.html").write_text(tpl.replace("__TITLE__", meta["title"]))
