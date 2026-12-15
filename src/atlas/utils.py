"""Shared helpers: config, logging, IO, plotting style."""
from __future__ import annotations

import json
import logging
import time
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

LOG = logging.getLogger("atlas")
if not LOG.handlers:
    h = logging.StreamHandler()
    h.setFormatter(logging.Formatter("%(asctime)s | %(levelname)s | %(message)s", "%H:%M:%S"))
    LOG.addHandler(h)
    LOG.setLevel(logging.INFO)
    LOG.propagate = False


def load_yaml(path: str | Path) -> dict:
    with open(path) as fh:
        return yaml.safe_load(fh) or {}


def ensure_dir(p: str | Path) -> Path:
    p = Path(p)
    (p if p.suffix == "" else p.parent).mkdir(parents=True, exist_ok=True)
    return p


def write_json(obj, path: str | Path) -> None:
    ensure_dir(path)

    def _default(o):
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        return str(o)

    with open(path, "w") as fh:
        json.dump(obj, fh, indent=2, default=_default)


@contextmanager
def timed(label: str, store: dict | None = None):
    t0 = time.time()
    yield
    dt = time.time() - t0
    LOG.info("%s finished in %.1fs", label, dt)
    if store is not None:
        store[label] = round(dt, 2)


def counts_matrix(adata):
    """Return raw integer counts regardless of where the file keeps them."""
    if "counts" in adata.layers:
        return adata.layers["counts"]
    return adata.X


def set_plot_style():
    import matplotlib as mpl
    mpl.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 200, "savefig.bbox": "tight",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titleweight": "bold", "axes.titlesize": 11, "axes.labelsize": 10,
        "font.size": 9, "legend.frameon": False,
    })


# Colour palettes shared by figures and the explorer
SEVERITY_COLORS = {"healthy": "#3B8EA5", "mild": "#F0A202", "severe": "#C0392B"}
COHORT_COLORS = {"train": "#4C6A92", "heldout": "#D17A22"}


def label_palette(labels) -> dict:
    base = ["#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F", "#EDC948", "#B07AA1",
            "#FF9DA7", "#9C755F", "#BAB0AC", "#2F4B7C", "#A05195", "#D45087", "#665191",
            "#00A6A6", "#F95D6A", "#7A5195", "#8CD17D"]
    labels = sorted(set(map(str, labels)))
    pal = {l: base[i % len(base)] for i, l in enumerate(l for l in labels if l != "Unknown")}
    pal["Unknown"] = "#D9D9D9"
    return pal


def bh_fdr(p) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (NaN-safe)."""
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.sum() == 0:
        return out
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adj = np.empty(n)
    adj[order] = np.clip(ranked, 0, 1)
    out[ok] = adj
    return out


def read_table(path) -> pd.DataFrame:
    path = str(path)
    sep = "\t" if path.endswith((".tsv", ".tsv.gz")) else ","
    return pd.read_csv(path, sep=sep)
