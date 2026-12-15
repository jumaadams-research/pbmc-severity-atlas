"""Command-line tools for atlas users.

    atlas map --query my_pbmc.h5ad --model results/reference_model --out mapped.h5ad
    atlas simulate --out data/sim
    atlas discover --config config/config.yaml

`atlas map` projects any PBMC count matrix onto the trained reference with
scArches and returns predicted labels, confidence and the shared latent space.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np


def _map(args) -> None:
    import anndata as ad
    import pandas as pd
    import scipy.sparse as sp
    import scvi

    q = ad.read_h5ad(args.query)
    if args.layer:
        q.X = q.layers[args.layer]
    ref_vars = np.load(Path(args.model) / "var_names.npz")["var_names"]
    # accept gene symbols: translate via the model's symbol table if needed
    sym_file = Path(args.model) / "gene_symbols.csv"
    overlap = np.isin(ref_vars, q.var_names).mean()
    if overlap < 0.5 and sym_file.exists():
        tab = pd.read_csv(sym_file)
        m = dict(zip(tab.gene_symbol, tab.gene_id))
        q.var_names = [m.get(g, g) for g in q.var_names]
        q.var_names_make_unique()
        overlap = np.isin(ref_vars, q.var_names).mean()
    print(f"Reference genes present in query: {overlap:.1%}")
    if overlap < 0.8:
        print("WARNING: >20% of reference genes missing; mapping quality will drop.", file=sys.stderr)
    X = q.X
    sample = X[:1000].data if sp.issparse(X) else np.asarray(X[:1000]).ravel()
    if sample.size and not np.allclose(sample, np.round(sample)):
        sys.exit("Query .X must contain raw counts (use --layer to point at a counts layer).")
    q.obs["study"] = args.batch_name if args.batch_key is None else q.obs[args.batch_key].astype(str)
    q.obs["atlas_label"] = "Unknown"
    scvi.model.SCANVI.prepare_query_anndata(q, args.model)
    m = scvi.model.SCANVI.load_query_data(q, args.model)
    m.train(max_epochs=args.epochs, plan_kwargs={"weight_decay": 0.0}, check_val_every_n_epoch=None)
    q.obsm["X_scANVI"] = m.get_latent_representation()
    soft = m.predict(soft=True)
    q.obs["predicted_label"] = soft.idxmax(axis=1).values
    q.obs["prediction_confidence"] = soft.max(axis=1).values
    q.obs["low_confidence"] = q.obs["prediction_confidence"] < args.min_confidence
    q.write_h5ad(args.out, compression="gzip")
    print(q.obs["predicted_label"].value_counts().to_string())
    print(f"Saved {args.out}. {q.obs.low_confidence.mean():.1%} of cells below confidence {args.min_confidence}.")


def main(argv=None) -> None:
    p = argparse.ArgumentParser(prog="atlas")
    sub = p.add_subparsers(dest="cmd", required=True)
    mp = sub.add_parser("map", help="project a query dataset onto the reference")
    mp.add_argument("--query", required=True)
    mp.add_argument("--model", required=True)
    mp.add_argument("--out", required=True)
    mp.add_argument("--layer", default=None, help="layer holding raw counts (default: .X)")
    mp.add_argument("--batch-key", default=None, help="obs column with batch (default: whole file = 1 batch)")
    mp.add_argument("--batch-name", default="query")
    mp.add_argument("--epochs", type=int, default=100)
    mp.add_argument("--min-confidence", type=float, default=0.7)
    sm = sub.add_parser("simulate", help="write the synthetic multi-study test cohort")
    sm.add_argument("--out", default="data/sim")
    sm.add_argument("--seed", type=int, default=0)
    dc = sub.add_parser("discover", help="list candidate Census studies for the configured disease")
    dc.add_argument("--config", default="config/config.yaml")
    dc.add_argument("--out", default="results/census/candidates.csv")
    a = p.parse_args(argv)
    if a.cmd == "map":
        _map(a)
    elif a.cmd == "simulate":
        from .simulate import simulate
        simulate(a.out, seed=a.seed)
    elif a.cmd == "discover":
        from .census import discover
        from .utils import load_yaml
        discover(load_yaml(a.config)["census"], a.out)


if __name__ == "__main__":
    main()
