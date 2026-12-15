"""Overview figures: QC waterfall, atlas UMAPs, composition, DE landscape."""
from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from .utils import COHORT_COLORS, SEVERITY_COLORS, ensure_dir, label_palette, set_plot_style


def qc_waterfall(summary_files: list[str], out_png: str, out_csv: str) -> None:
    import matplotlib.pyplot as plt
    set_plot_style()
    df = pd.concat([pd.read_csv(f) for f in summary_files])
    wide = df.pivot_table(index="study", columns="step", values="n_cells", aggfunc="sum")
    steps = [s for s in df.step.unique() if s not in ("input", "final")]
    wide = wide[["input"] + steps + ["final"]]
    wide["pct_removed"] = 100 * (1 - wide["final"] / wide["input"])
    ensure_dir(out_csv)
    wide.to_csv(out_csv)
    fig, ax = plt.subplots(figsize=(8, 0.5 * len(wide) + 1.5))
    left = np.zeros(len(wide))
    cmap = plt.get_cmap("tab10")
    for i, s in enumerate(steps):
        v = wide[s].values / wide["input"].values * 100
        if v.sum() == 0:
            continue                      # keep the legend to steps that removed something
        ax.barh(wide.index, v, left=left, color=cmap(i % 10), label=s.replace("_", " "))
        left += v
    for y, (p, n) in enumerate(zip(wide.pct_removed, wide.final)):
        ax.text(left[y] + 0.2, y, f"{p:.1f}% removed · {int(n):,} kept", va="center", fontsize=7.5)
    ax.set_xlabel("% of input cells removed, by step (each cell counted once)")
    ax.set_xlim(0, max(left) * 1.6 + 1)
    ax.legend(ncol=4, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.18))
    ax.set_title("QC: cells removed per step per study", loc="left")
    fig.tight_layout()
    fig.savefig(out_png)
    plt.close(fig)


def umaps(train_h5ad: str, heldout_h5ad: str, out_png: str) -> None:
    import matplotlib.pyplot as plt
    set_plot_style()
    cols = ["final_label", "study", "severity_group", "cohort"]
    obs = []
    for f in (train_h5ad, heldout_h5ad):
        a = ad.read_h5ad(f, backed="r")
        o = a.obs[cols].copy()
        o[["u1", "u2"]] = np.asarray(a.obsm["X_umap"])
        a.file.close()
        obs.append(o)
    o = pd.concat(obs).sample(frac=1, random_state=0)
    for c in cols:
        o[c] = o[c].astype(str)
    pals = {"final_label": label_palette(o.final_label), "severity_group": SEVERITY_COLORS,
            "cohort": COHORT_COLORS, "study": label_palette(o.study)}
    titles = {"final_label": "Cell type", "study": "Study", "severity_group": "Severity", "cohort": "Cohort"}
    fig, axes = plt.subplots(1, 4, figsize=(20, 5))
    s = max(0.5, min(4, 60000 / len(o)))
    for ax, c in zip(axes, cols):
        ax.scatter(o.u1, o.u2, c=o[c].map(pals[c]).fillna("#999999"), s=s, linewidths=0, rasterized=True)
        ax.set_title(titles[c], loc="left")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        h = [plt.Line2D([], [], marker="o", ls="", color=v, label=k) for k, v in pals[c].items() if k in set(o[c])]
        ax.legend(handles=h, fontsize=6.5, loc="upper left", bbox_to_anchor=(1, 1), markerscale=0.9)
    fig.suptitle(f"Atlas: {len(o):,} cells, shared scANVI space (reference + mapped held-out studies)",
                 x=0.01, ha="left", fontweight="bold")
    fig.tight_layout()
    ensure_dir(out_png)
    fig.savefig(out_png)
    plt.close(fig)


def composition(comp_train: str, comp_heldout: str, out_png: str) -> None:
    import matplotlib.pyplot as plt
    set_plot_style()
    fig, axes = plt.subplots(1, 2, figsize=(11, 5), sharey=True)
    a = pd.read_csv(comp_train, sep="\t")
    order = a[a.contrast == "severe-healthy"].sort_values("logFC").cell_type.tolist()
    for ax, f, t in [(axes[0], comp_train, "Discovery (training studies)"), (axes[1], comp_heldout, "Held-out")]:
        d = pd.read_csv(f, sep="\t")
        piv = d.pivot(index="cell_type", columns="contrast", values="logFC").reindex(order)
        fdr = d.pivot(index="cell_type", columns="contrast", values="FDR").reindex(order)
        cons = [c for c in ["mild-healthy", "severe-healthy", "severe-mild"] if c in piv]
        piv, fdr = piv[cons], fdr[cons]
        im = ax.imshow(piv.values, cmap="RdBu_r", vmin=-2.5, vmax=2.5, aspect="auto")
        for i in range(piv.shape[0]):
            for j in range(piv.shape[1]):
                v, q = piv.values[i, j], fdr.values[i, j]
                if np.isnan(v):
                    continue
                star = "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else ""
                ax.text(j, i, f"{v:.1f}{star}", ha="center", va="center", fontsize=7)
        ax.set_xticks(range(len(cons)))
        ax.set_xticklabels(cons)
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels(order)
        ax.set_title(t, loc="left")
    fig.colorbar(im, ax=axes, fraction=0.025, label="log fold change in proportion (edgeR QL)")
    fig.suptitle("Cell-type composition across severity (* FDR<0.05)", x=0.01, ha="left", fontweight="bold")
    fig.savefig(out_png)
    plt.close(fig)


def de_landscape(de_train: str, out_png: str, alpha: float = 0.05, min_lfc: float = 0.5) -> None:
    import matplotlib.pyplot as plt
    set_plot_style()
    d = pd.read_csv(de_train, sep="\t")
    s = d[(d.FDR < alpha) & (d.logFC.abs() >= min_lfc)]
    up = s[s.logFC > 0].groupby(["cell_type", "contrast"]).size().unstack(fill_value=0)
    dn = s[s.logFC < 0].groupby(["cell_type", "contrast"]).size().unstack(fill_value=0)
    cts = sorted(set(d.cell_type))
    cons = [c for c in ["mild-healthy", "severe-healthy", "severe-mild"] if c in set(d.contrast)]
    fig, axes = plt.subplots(1, len(cons), figsize=(4.2 * len(cons), 0.35 * len(cts) + 1.5), sharey=True)
    for ax, c in zip(np.atleast_1d(axes), cons):
        u = up.reindex(index=cts, columns=[c], fill_value=0)[c] if c in up else pd.Series(0, index=cts)
        v = dn.reindex(index=cts, columns=[c], fill_value=0)[c] if c in dn else pd.Series(0, index=cts)
        ax.barh(cts, u.values, color="#C0392B", label="up")
        ax.barh(cts, -v.values, color="#2E86C1", label="down")
        ax.axvline(0, color="black", lw=0.6)
        ax.set_title(c, loc="left")
        ax.set_xlabel("# DE genes (FDR<0.05, |logFC|≥0.5)")
    np.atleast_1d(axes)[0].legend(fontsize=7)
    fig.suptitle("Pseudobulk DE per cell type (donor = unit)", x=0.01, ha="left", fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_png)
    plt.close(fig)


def programs_plot(programs_csv: str, out_png: str) -> None:
    import matplotlib.pyplot as plt
    set_plot_style()
    d = pd.read_csv(programs_csv).sort_values("coef_train")
    fig, ax = plt.subplots(figsize=(8, 0.28 * len(d) + 1.5))
    y = np.arange(len(d))
    ax.errorbar(d.coef_train, y - 0.15, xerr=1.96 * d.se_train, fmt="o", ms=3.5, color="#4C6A92", label="discovery")
    if "coef_heldout" in d:
        ax.errorbar(d.coef_heldout, y + 0.15, xerr=1.96 * d.se_heldout, fmt="s", ms=3.5, color="#D17A22",
                    label="held-out (projected)")
    ax.axvline(0, color="black", lw=0.6)
    lab = [f"{p}  {'*' if q < 0.05 else ''}  [{', '.join(str(g).split(', ')[:4])}]"
           for p, q, g in zip(d.program, d.fdr_train, d.top_genes)]
    ax.set_yticks(y)
    ax.set_yticklabels(lab, fontsize=6.5)
    ax.set_xlabel("change in programme usage per severity step (95% CI)")
    ax.set_title("NMF programmes vs severity (* discovery FDR<0.05)", loc="left")
    ax.legend(fontsize=7)
    fig.tight_layout()
    ensure_dir(out_png)
    fig.savefig(out_png)
    plt.close(fig)
