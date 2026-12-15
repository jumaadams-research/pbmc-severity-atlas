"""Replication of every severity finding in the held-out cohort.

Pre-specified rules (set in config before looking at held-out results):
  composition  discovery FDR < a      -> replicated if same sign and held-out P < r
  DE gene      discovery FDR < a and |logFC| >= min_lfc
                                      -> replicated if same sign and held-out P < r
  DA (Milo)    cell type with |median nhood logFC| >= min_lfc and >= min_frac
               significant nhoods in the same direction
                                      -> replicated if held-out median logFC has
                                         the same sign and >= min_frac/2 nhoods agree
  programme    discovery FDR < a      -> replicated if same sign and held-out P < r
  CCC          gained/lost call       -> replicated if the same call in held-out
A finding that cannot be tested in the held-out cohort (cell type absent, too
few donors) is "not testable", never counted as a failure or a success.
Non-replicating findings are listed explicitly in REPLICATION.md.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .utils import LOG, ensure_dir, set_plot_style


def pi1(p: np.ndarray, lam: float = 0.5) -> float:
    """Storey's pi1 = 1 - pi0: share of discovery hits with signal in replication p-values."""
    p = np.asarray(p, float)
    p = p[~np.isnan(p)]
    if len(p) < 10:
        return np.nan
    return float(np.clip(1 - np.mean(p > lam) / (1 - lam), 0, 1))


ATTENUATION = 0.25   # held-out effect < 25% of discovery effect = attenuated


def _status(same_sign, p_rep, r, eff_disc=None, eff_rep=None):
    """replicated / attenuated / not replicated / not testable.

    Sign + P alone lets a well-powered held-out cohort "replicate" an effect
    that has shrunk to a fraction of its discovery size, which is exactly what a
    single-study artefact looks like. Effects below ATTENUATION x discovery are
    reported as attenuated."""
    if pd.isna(p_rep):
        return "not testable"
    if not (same_sign and p_rep < r):
        return "not replicated"
    if eff_disc is not None and eff_rep is not None and not pd.isna(eff_rep) and eff_disc != 0:
        if abs(eff_rep) < ATTENUATION * abs(eff_disc):
            return "attenuated"
    return "replicated"


def run(d: dict, out_dir: str, cfg: dict) -> dict:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    a, r = cfg.get("alpha", 0.05), cfg.get("replication_p", 0.05)
    min_lfc = cfg.get("min_lfc", 0.5)
    findings = []

    # ---------- composition
    ct, ch = pd.read_csv(d["comp_train"], sep="\t"), pd.read_csv(d["comp_heldout"], sep="\t")
    m = ct[ct.FDR < a].merge(ch, on=["cell_type", "contrast"], how="left", suffixes=("", "_rep"))
    for _, x in m.iterrows():
        findings.append(dict(type="composition", finding=f"{x.cell_type} abundance", contrast=x.contrast,
                             effect_disc=x.logFC, stat_disc=x.FDR, effect_rep=x.logFC_rep, p_rep=x.PValue_rep,
                             status=_status(np.sign(x.logFC) == np.sign(x.logFC_rep), x.PValue_rep, r,
                                            x.logFC, x.logFC_rep)))

    # ---------- DE (gene level + per cell type summary)
    dt = pd.read_csv(d["de_train"], sep="\t")
    dh = pd.read_csv(d["de_heldout"], sep="\t")
    hits = dt[(dt.FDR < a) & (dt.logFC.abs() >= min_lfc)]
    g = hits.merge(dh[["cell_type", "contrast", "feature", "logFC", "PValue", "FDR"]],
                   on=["cell_type", "contrast", "feature"], how="left", suffixes=("", "_rep"))
    g["status"] = [_status(np.sign(x.logFC) == np.sign(x.logFC_rep), x.PValue_rep, r, x.logFC, x.logFC_rep)
                   for x in g.itertuples()]
    g.to_csv(out / "de_gene_replication.csv", index=False)
    de_summary = []
    for (c, k), x in g.groupby(["cell_type", "contrast"]):
        t = x[x.status != "not testable"]
        de_summary.append(dict(cell_type=c, contrast=k, n_discovery=len(x), n_testable=len(t),
                               n_replicated=int((t.status == "replicated").sum()),
                               n_attenuated=int((t.status == "attenuated").sum()),
                               replication_rate=(t.status == "replicated").mean() if len(t) else np.nan,
                               sign_concordance=(np.sign(t.logFC) == np.sign(t.logFC_rep)).mean() if len(t) else np.nan,
                               pi1=pi1(t.PValue_rep.values),
                               logfc_r=t[["logFC", "logFC_rep"]].corr().iloc[0, 1] if len(t) > 5 else np.nan))
    de_summary = pd.DataFrame(de_summary)
    de_summary.to_csv(out / "de_replication_by_celltype.csv", index=False)
    for x in g.itertuples():
        findings.append(dict(type="DE gene", finding=f"{x.gene_symbol} in {x.cell_type}", contrast=x.contrast,
                             effect_disc=x.logFC, stat_disc=x.FDR, effect_rep=x.logFC_rep, p_rep=x.PValue_rep,
                             status=x.status))

    # ---------- DA (Milo, cell-type level)
    st, sh = pd.read_csv(d["da_train"]), pd.read_csv(d["da_heldout"])
    mf = cfg.get("min_frac_nhoods", 0.2)
    for x in st.itertuples():
        if x.nhood_annotation == "Mixed" or abs(x.median_logFC) < min_lfc:
            continue
        frac = x.frac_sig_up if x.median_logFC > 0 else x.frac_sig_down
        if frac < mf:
            continue
        y = sh[(sh.contrast == x.contrast) & (sh.nhood_annotation == x.nhood_annotation)]
        if y.empty or y.n_nhoods.iloc[0] < 3:
            status, eff, p = "not testable", np.nan, np.nan
        else:
            y = y.iloc[0]
            agree = y.frac_sig_up if x.median_logFC > 0 else y.frac_sig_down
            eff, p = y.median_logFC, agree
            status = "replicated" if (np.sign(y.median_logFC) == np.sign(x.median_logFC) and agree >= mf / 2) \
                else "not replicated"
        findings.append(dict(type="DA neighbourhoods", finding=f"{x.nhood_annotation} states", contrast=x.contrast,
                             effect_disc=x.median_logFC, stat_disc=frac, effect_rep=eff, p_rep=p, status=status))

    # ---------- programmes
    pr = pd.read_csv(d["programs"])
    for x in pr[pr.fdr_train < a].itertuples():
        p_rep = getattr(x, "p_heldout", np.nan)
        findings.append(dict(type="programme", finding=f"{x.program} [{', '.join(x.top_genes.split(', ')[:6])}]",
                             contrast="severity trend", effect_disc=x.coef_train, stat_disc=x.fdr_train,
                             effect_rep=getattr(x, "coef_heldout", np.nan), p_rep=p_rep,
                             status=_status(np.sign(x.coef_train) == np.sign(getattr(x, "coef_heldout", np.nan)),
                                            p_rep, r, x.coef_train, getattr(x, "coef_heldout", np.nan))))

    # ---------- CCC
    key = ["source", "target", "ligand_complex", "receptor_complex", "direction"]
    ctr, cho = pd.read_csv(d["ccc_train"]), pd.read_csv(d["ccc_heldout"])
    ho_types = set(pd.read_csv(d["ccc_heldout_all"], usecols=["source"]).source.unique())
    rep_set = set(map(tuple, cho[key].values))
    for x in ctr.itertuples():
        testable = x.source in ho_types and x.target in ho_types
        status = ("replicated" if tuple(getattr(x, k) for k in key) in rep_set else "not replicated") \
            if testable else "not testable"
        findings.append(dict(type="CCC", finding=f"{x.source}->{x.target} {x.ligand_complex}-{x.receptor_complex}",
                             contrast=x.direction, effect_disc=x.severe, stat_disc=x.healthy, effect_rep=np.nan,
                             p_rep=np.nan, status=status))

    f = pd.DataFrame(findings)
    f.to_csv(out / "findings.csv", index=False)
    summ = (f.groupby("type").status.value_counts().unstack(fill_value=0)
            .reindex(columns=["replicated", "attenuated", "not replicated", "not testable"], fill_value=0))
    tested = summ["replicated"] + summ["attenuated"] + summ["not replicated"]
    summ["replication_rate"] = summ["replicated"] / tested.replace(0, np.nan)
    summ.to_csv(out / "summary.csv")
    info = json.load(open(d["info"]))
    _write_md(f, summ, de_summary, info, out / "REPLICATION.md", cfg)
    _plot(g, summ, out / "replication.png")
    LOG.info("Replication:\n%s", summ.to_string())
    return summ.to_dict("index")


def _write_md(f, summ, de_summary, info, path, cfg):
    L = ["# Replication in held-out cohorts", "",
         f"Held-out studies: {', '.join(info['heldout']['studies'])} "
         f"({info['heldout']['donors']} donors: {info['heldout']['donors_by_group']}). "
         "These studies were never used for training the reference, choosing HVGs, or any discovery test.", "",
         "Rules were fixed before replication: same direction and held-out P < "
         f"{cfg.get('replication_p', 0.05)} (CCC: identical gained/lost call; DA: same direction with at least "
         "half the discovery share of significant neighbourhoods). Findings that pass but whose held-out effect "
         f"is below {ATTENUATION:.0%} of the discovery effect are reported as **attenuated**.", "",
         "## Summary", "", summ.reset_index().round(3).to_markdown(index=False), "",
         "## Differential expression by cell type", "",
         "pi1 = Storey's estimate of the share of discovery hits that carry signal in the held-out p-values "
         "(robust to the held-out cohort's lower power).", "",
         de_summary.round(3).to_markdown(index=False), "", "## Findings that did not replicate, or replicated only attenuated", ""]
    nr = f[f.status.isin(["not replicated", "attenuated"]) & (f.type != "DE gene")]
    L.append(nr.round(4).to_markdown(index=False) if len(nr) else "_None outside DE genes._")
    nrg = f[(f.status == "not replicated") & (f.type == "DE gene")]
    L += ["", f"Non-replicating DE genes: {len(nrg)} (full list in `de_gene_replication.csv`). "
          "Most frequent genes among them:", "",
          ", ".join(nrg.finding.str.split(" in ").str[0].value_counts().head(25).index) or "_none_", "",
          "## Reading this", "",
          "* A non-replicating finding is not proven false: held-out cohorts are smaller. Use pi1 and sign "
          "concordance to separate weak-but-real effects (concordant signs, pi1 > 0) from likely artefacts "
          "(random signs, pi1 near 0).",
          "* Findings driven by a single training study (e.g. dissociation-stress genes such as FOS, JUN, HSPA1A) "
          "are the classic non-replicating class, which is why the replication step exists."]
    Path(path).write_text("\n".join(L) + "\n")


def _plot(g, summ, path):
    import matplotlib.pyplot as plt
    set_plot_style()
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11, 4.4), gridspec_kw={"width_ratios": [1.1, 1]})
    t = g[g.status != "not testable"]
    col = t.status.map({"replicated": "#2E8B57", "attenuated": "#E1A33B", "not replicated": "#C0392B"})
    ax.scatter(t.logFC, t.logFC_rep, s=7, c=col, alpha=0.6, linewidths=0)
    lim = np.nanmax(np.abs(np.r_[t.logFC, t.logFC_rep])) * 1.05 if len(t) else 1
    ax.plot([-lim, lim], [-lim, lim], ls="--", color="grey", lw=0.8)
    ax.axhline(0, color="black", lw=0.5)
    ax.axvline(0, color="black", lw=0.5)
    ax.set_xlabel("discovery logFC (training studies)")
    ax.set_ylabel("held-out logFC")
    rr = summ.loc["DE gene", "replication_rate"] if "DE gene" in summ.index else np.nan
    ax.set_title(f"DE genes: {rr:.0%} replicated (green; amber = attenuated)", loc="left")
    s = summ[["replicated", "attenuated", "not replicated", "not testable"]]
    s.plot.barh(stacked=True, ax=ax2, color=["#2E8B57", "#E1A33B", "#C0392B", "#BDBDBD"], width=0.7)
    ax2.set_xlabel("number of discovery findings")
    ax2.set_ylabel("")
    ax2.set_title("All finding classes", loc="left")
    ax2.set_xscale("symlog")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
