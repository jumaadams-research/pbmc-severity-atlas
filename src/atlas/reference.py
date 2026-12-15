"""Reusable reference: scArches mapping of unseen studies + label-transfer evaluation.

The scANVI model trained on the training studies is the reference. Held-out
studies are mapped with scArches architectural surgery (scvi-tools'
implementation: `SCANVI.load_query_data`; only the new batch embedding
weights are trained, the reference weights stay frozen). Query author labels
are hidden from the model during mapping and used only to score it.

Evaluation:
  * accuracy, balanced accuracy, macro / weighted F1, per-class P/R/F1
  * parent-level accuracy for author labels coarser than the atlas
    (e.g. "B cell" scored against predicted B naive / B memory)
  * calibration: accuracy by prediction-confidence bin
  * baseline: kNN classifier (k=15) on the same latent space
  * per-study results
"""
from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.metrics import (accuracy_score, balanced_accuracy_score, classification_report,
                             confusion_matrix, f1_score)
from sklearn.neighbors import KNeighborsClassifier

from .utils import LOG, ensure_dir, label_palette, load_yaml, set_plot_style, write_json


def parent_of(labels, celltype_map: dict) -> dict:
    out = {}
    for r in celltype_map["rules"]:
        out.setdefault(r["label"], r.get("parent", r["label"]))
    return {l: out.get(l, l) for l in labels}


def map_query(train_h5ad: str, heldout_h5ad: str, model_dir: str, out_h5ad: str, out_ref_latent: str,
              cfg: dict, threads: int = 1) -> None:
    import scvi
    import torch
    torch.set_num_threads(max(1, threads))
    scvi.settings.seed = cfg.get("seed", 0)
    ref = ad.read_h5ad(train_h5ad)
    ref = ref[:, ref.var["highly_variable"].values].copy()
    ref.X = ref.layers["counts"].copy()
    ref_model = scvi.model.SCANVI.load(model_dir, adata=ref)
    ref_lat = ref_model.get_latent_representation()
    ref_pred = ref_model.predict(ref)
    ensure_dir(out_ref_latent)
    np.savez_compressed(out_ref_latent, obs_names=np.asarray(ref.obs_names, dtype=str), embedding=ref_lat,
                        predicted=np.asarray(ref_pred, dtype=str))

    full_q = ad.read_h5ad(heldout_h5ad)
    q = full_q.copy()
    q.X = q.layers["counts"].copy()
    q.obs["atlas_label_author"] = q.obs["atlas_label"].astype(str)
    q.obs["atlas_label"] = "Unknown"          # hide author labels from the model
    scvi.model.SCANVI.prepare_query_anndata(q, model_dir)
    qm = scvi.model.SCANVI.load_query_data(q, model_dir)
    sv = cfg.get("scvi", {})
    qm.train(max_epochs=sv.get("query_epochs", 100), plan_kwargs={"weight_decay": 0.0},
             batch_size=sv.get("batch_size", 512), check_val_every_n_epoch=None, enable_progress_bar=False)
    lat = qm.get_latent_representation()
    soft = qm.predict(soft=True)
    full_q.obsm["X_scANVI"] = lat
    full_q.obs["predicted_label"] = pd.Categorical(soft.idxmax(axis=1).values)
    full_q.obs["prediction_confidence"] = soft.max(axis=1).values.astype(np.float32)
    # kNN baseline on the reference latent
    known = ref.obs["atlas_label"].astype(str).values != "Unknown"
    knn = KNeighborsClassifier(n_neighbors=15, weights="distance", n_jobs=threads)
    knn.fit(ref_lat[known], ref.obs["atlas_label"].astype(str).values[known])
    full_q.obs["knn_label"] = pd.Categorical(knn.predict(lat))
    ensure_dir(out_h5ad)
    full_q.write_h5ad(out_h5ad, compression="gzip")
    qm.save(str(Path(out_h5ad).parent / "query_model"), overwrite=True, save_anndata=False)
    LOG.info("Mapped %d held-out cells onto the reference", full_q.n_obs)


def evaluate(mapped_h5ad: str, celltype_map: str, out_dir: str) -> dict:
    import matplotlib.pyplot as plt
    set_plot_style()
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    q = ad.read_h5ad(mapped_h5ad, backed="r")
    obs = q.obs.copy()
    q.file.close()
    cmap = load_yaml(celltype_map)
    author = obs["atlas_label"].astype(str)
    pred = obs["predicted_label"].astype(str)
    knn = obs["knn_label"].astype(str)
    known = author != "Unknown"
    labels = sorted(set(author[known]) | set(pred[known]))
    res = {"n_cells_scored": int(known.sum()), "n_cells_total": int(len(obs))}
    for name, p in [("scanvi", pred), ("knn", knn)]:
        res[name] = {"accuracy": accuracy_score(author[known], p[known]),
                     "balanced_accuracy": balanced_accuracy_score(author[known], p[known]),
                     "macro_f1": f1_score(author[known], p[known], average="macro"),
                     "weighted_f1": f1_score(author[known], p[known], average="weighted")}
        res[name]["per_study"] = {
            s: {"accuracy": accuracy_score(author[known & (obs.study == s)], p[known & (obs.study == s)]),
                "macro_f1": f1_score(author[known & (obs.study == s)], p[known & (obs.study == s)], average="macro")}
            for s in obs.study.unique()}
    # parent-level for coarse author labels
    par = parent_of(labels + list(pred.unique()), cmap)
    coarse = (~known) & (obs["atlas_parent"].astype(str) != "Unknown")
    if coarse.any():
        ok = pred[coarse].map(par) == obs.loc[coarse, "atlas_parent"].astype(str)
        res["parent_level"] = {"n_cells": int(coarse.sum()), "accuracy": float(ok.mean()),
                               "author_labels": sorted(obs.loc[coarse, "cell_type_author"].astype(str).unique())}
    rep = pd.DataFrame(classification_report(author[known], pred[known], output_dict=True, zero_division=0)).T
    rep.index.name = "label"
    rep.to_csv(out / "per_class.csv")
    # calibration
    conf = obs.loc[known, "prediction_confidence"].values
    corr = (author[known] == pred[known]).values
    bins = np.clip(np.floor(conf * 10) / 10, 0, 0.9)
    cal = pd.DataFrame({"bin": bins, "correct": corr}).groupby("bin").agg(n=("correct", "size"),
                                                                        accuracy=("correct", "mean")).reset_index()
    cal.to_csv(out / "calibration.csv", index=False)
    res["expected_calibration_error"] = float(
        np.sum(cal.n * np.abs(cal.accuracy - (cal.bin + 0.05))) / cal.n.sum())
    write_json(res, out / "metrics.json")

    # figures: confusion + calibration
    cm = confusion_matrix(author[known], pred[known], labels=labels)
    cmn = cm / np.maximum(cm.sum(1, keepdims=True), 1)
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 5.4), gridspec_kw={"width_ratios": [1.5, 1]})
    im = ax.imshow(cmn, cmap="Oranges", vmin=0, vmax=1)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=60, ha="right")
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels)
    for i in range(len(labels)):
        for j in range(len(labels)):
            if cmn[i, j] >= 0.05:
                ax.text(j, i, f"{cmn[i, j]:.2f}", ha="center", va="center", fontsize=6.5,
                        color="white" if cmn[i, j] > 0.6 else "black")
    ax.set_xlabel("Predicted (reference mapping)")
    ax.set_ylabel("Author annotation (harmonised)")
    ax.set_title(f"Label transfer to unseen studies: accuracy {res['scanvi']['accuracy']:.3f}, "
                 f"macro-F1 {res['scanvi']['macro_f1']:.3f}", loc="left")
    fig.colorbar(im, ax=ax, fraction=0.04)
    ax2.plot([0, 1], [0, 1], ls="--", color="grey", lw=1)
    ax2.plot(cal.bin + 0.05, cal.accuracy, marker="o", color="#D17A22")
    for _, r in cal.iterrows():
        ax2.annotate(f"n={int(r.n)}", (r.bin + 0.05, r.accuracy), fontsize=6, xytext=(3, -9),
                     textcoords="offset points")
    ax2.set_xlabel("Prediction confidence")
    ax2.set_ylabel("Observed accuracy")
    ax2.set_title(f"Calibration (ECE {res['expected_calibration_error']:.3f})", loc="left")
    ax2.set_xlim(0, 1.02)
    ax2.set_ylim(0, 1.02)
    fig.tight_layout()
    fig.savefig(out / "label_transfer.png")
    plt.close(fig)
    LOG.info("Label transfer: scANVI acc %.3f (macro-F1 %.3f) vs kNN acc %.3f", res["scanvi"]["accuracy"],
             res["scanvi"]["macro_f1"], res["knn"]["accuracy"])
    return res


def write_model_card(model_dir: str, train_info: str, metrics_json: str, bench_choice: str, cfg: dict) -> None:
    import json
    info = json.load(open(train_info))
    met = json.load(open(metrics_json))
    ch = json.load(open(bench_choice))
    vars_ = np.load(Path(model_dir) / "var_names.npz")["var_names"]
    card = f"""---
library_name: scvi-tools
license: cc-by-4.0
tags: [biology, genomics, single-cell, scanvi, scarches, reference-mapping, pbmc, {cfg.get('disease_tag', 'covid-19')}]
---
# {cfg.get('model_name', 'PBMC severity atlas — scANVI reference')}

scANVI reference model of circulating immune cells across {cfg.get('disease_label', 'COVID-19')} severity,
trained on {info['train']['cells']:,} cells from {info['train']['donors']} donors in
{len(info['train']['studies'])} independent studies ({', '.join(info['train']['studies'])}).
Built for scArches query mapping: layer norm, no batch norm, encoded covariates.

## Use
```python
import scvi
scvi.model.SCANVI.prepare_query_anndata(query, "path/to/model")   # raw counts in .X
m = scvi.model.SCANVI.load_query_data(query, "path/to/model")
m.train(max_epochs=100, plan_kwargs={{"weight_decay": 0.0}})
query.obsm["X_scANVI"] = m.get_latent_representation()
query.obs["predicted_label"] = m.predict()
```
Query genes: {len(vars_)} highly variable genes (Ensembl IDs, `var_names.npz`). Missing genes are zero-filled by
`prepare_query_anndata`; mapping quality drops if more than ~10% are missing.

## Training data
Studies: {', '.join(info['train']['studies'])}. Donors by severity group: {info['train']['donors_by_group']}.
Batch key: `study`. Labels: harmonised atlas labels (Cell Ontology-derived).

## Validation on unseen studies
Held-out studies ({', '.join(info['heldout']['studies'])}, {info['heldout']['cells']:,} cells) were never seen in training.
| metric | scANVI mapping | kNN on latent |
|---|---|---|
| accuracy | {met['scanvi']['accuracy']:.3f} | {met['knn']['accuracy']:.3f} |
| balanced accuracy | {met['scanvi']['balanced_accuracy']:.3f} | {met['knn']['balanced_accuracy']:.3f} |
| macro F1 | {met['scanvi']['macro_f1']:.3f} | {met['knn']['macro_f1']:.3f} |

Expected calibration error: {met['expected_calibration_error']:.3f}.
Integration benchmark ranking (scib-metrics, scaled total): {', '.join(ch['ranking_all'])}.

## Limitations
* Trained on PBMC; other tissues map poorly.
* Labels are coarse (~15 types). Rare populations (e.g. HSPC, ILC) are underrepresented.
* Confidence is calibrated on held-out studies of the same assay family (10x); other platforms are untested.
"""
    (Path(model_dir) / "README.md").write_text(card)
