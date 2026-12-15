"""Synthetic multi-study PBMC data for end-to-end pipeline testing.

The simulator reproduces the problems that make real cross-study atlases hard,
so every pipeline step has something real to do:

* each study names its metadata columns differently and uses a different
  severity vocabulary (free text, WHO ordinal scale, hospitalisation status);
* author cell-type labels differ in granularity (Cell Ontology names at
  different depths) and one study leaves part of its cells unannotated;
* study-level batch effects (gene-wise multiplicative), donor effects,
  library-size differences;
* low-quality cells (high mitochondrial fraction), heterotypic doublets and
  ambient RNA contamination (one sample heavily contaminated);
* true severity biology: composition shifts and cell-type-specific DE that is
  shared by all studies;
* one planted, study-specific artefact (a dissociation stress signature that is
  confounded with severity in a single training study). A correct pipeline
  should find it in discovery at most weakly and flag it as non-replicating.

Ground truth is written next to the data so tests can check recovery.
"""
from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

# --------------------------------------------------------------------------
# Biology
# --------------------------------------------------------------------------
CELL_TYPES = {
    # coarse label: (baseline proportion, marker genes)
    "CD4 T": (0.24, ["CD3D", "CD3E", "IL7R", "CD4", "CCR7", "LTB", "TCF7"]),
    "CD8 T": (0.13, ["CD3D", "CD3E", "CD8A", "CD8B", "GZMK", "CCL5"]),
    "Treg": (0.02, ["CD3D", "FOXP3", "IL2RA", "CTLA4", "IKZF2"]),
    "NK": (0.09, ["NKG7", "GNLY", "KLRD1", "PRF1", "FCGR3A", "KLRF1"]),
    "B naive": (0.06, ["MS4A1", "CD79A", "CD79B", "IGHD", "TCL1A", "FCER2"]),
    "B memory": (0.04, ["MS4A1", "CD79A", "CD27", "IGHG1", "AIM2"]),
    "Plasmablast": (0.008, ["JCHAIN", "MZB1", "XBP1", "IGHG1", "PRDM1", "TNFRSF17"]),
    "CD14 Mono": (0.22, ["CD14", "LYZ", "S100A8", "S100A9", "VCAN", "FCN1"]),
    "CD16 Mono": (0.05, ["FCGR3A", "MS4A7", "LST1", "CDKN1C", "AIF1"]),
    "cDC": (0.015, ["FCER1A", "CD1C", "CLEC10A", "HLA-DQA1"]),
    "pDC": (0.008, ["LILRA4", "IL3RA", "CLEC4C", "IRF7", "TCF4"]),
    "Platelet": (0.012, ["PPBP", "PF4", "GP9", "ITGA2B"]),
}

# Author-label vocabularies (Cell Ontology names at different depths)
AUTHOR_NAMES = {
    "CD4 T": [("CD4-positive, alpha-beta T cell", "CL:0000624"),
              ("naive thymus-derived CD4-positive, alpha-beta T cell", "CL:0000895"),
              ("central memory CD4-positive, alpha-beta T cell", "CL:0000904")],
    "CD8 T": [("CD8-positive, alpha-beta T cell", "CL:0000625"),
              ("effector memory CD8-positive, alpha-beta T cell", "CL:0000913")],
    "Treg": [("regulatory T cell", "CL:0000815"),
             ("CD4-positive, CD25-positive, alpha-beta regulatory T cell", "CL:0000792")],
    "NK": [("natural killer cell", "CL:0000623"),
           ("CD16-positive, CD56-dim natural killer cell, human", "CL:0000939")],
    "B naive": [("naive B cell", "CL:0000788"), ("B cell", "CL:0000236")],
    "B memory": [("memory B cell", "CL:0000787"), ("class switched memory B cell", "CL:0000972")],
    "Plasmablast": [("plasmablast", "CL:0000980"), ("plasma cell", "CL:0000786")],
    "CD14 Mono": [("CD14-positive monocyte", "CL:0001054"), ("classical monocyte", "CL:0000860")],
    "CD16 Mono": [("CD14-low, CD16-positive monocyte", "CL:0002396"), ("non-classical monocyte", "CL:0000875")],
    "cDC": [("conventional dendritic cell", "CL:0000990"), ("CD1c-positive myeloid dendritic cell", "CL:0002399")],
    "pDC": [("plasmacytoid dendritic cell", "CL:0000784")],
    "Platelet": [("platelet", "CL:0000233")],
}

IFN_GENES = ["ISG15", "IFI27", "IFI44L", "IFIT1", "IFIT3", "MX1", "OAS1", "RSAD2", "IFI6", "LY6E"]
SEVERE_MONO_UP = ["S100A12", "IL1R2", "CD163", "MCEMP1", "CLU", "ALOX5AP", "VSIG4"]
SEVERE_MONO_DOWN = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "HLA-DQB1"]
SEVERE_LYMPH_UP = ["MKI67", "TOP2A", "CD38", "CD69", "GZMB", "LAG3"]
ARTEFACT_GENES = ["HSPA1A", "HSPA1B", "DNAJB1", "FOS", "JUN", "JUNB", "IER2", "DUSP1"]
MT_GENES = ["MT-ND1", "MT-ND2", "MT-CO1", "MT-CO2", "MT-ATP8", "MT-ATP6", "MT-CO3",
            "MT-ND3", "MT-ND4L", "MT-ND4", "MT-ND5", "MT-ND6", "MT-CYB"]
RIBO_GENES = [f"RPS{i}" for i in range(2, 30)] + [f"RPL{i}" for i in range(3, 40)]
OTHER = ["HBB", "HBA1", "HBA2", "XIST", "RPS4Y1", "DDX3Y", "MALAT1", "ACTB", "B2M", "TMSB4X",
         "HLA-DRB5", "IL1B", "TNF", "CXCL8", "CCL2", "CCL3", "CCL4", "IFNG", "IL10", "TGFB1",
         "CD40LG", "CD40", "SELL", "SELPLG", "ICAM1", "ITGB2", "ITGAL", "CD86", "CD80", "CD28",
         "CTLA4", "PDCD1", "CD274", "TNFSF10", "TNFRSF1A", "TNFRSF1B", "IL6R", "IL1R1", "CSF1R",
         "CSF1", "CCR2", "CX3CR1", "CX3CL1", "CXCR3", "CXCL10", "ANXA1", "FPR1", "C5AR1", "APP"]

SEVERITY_LEVELS = ["healthy", "mild", "moderate", "severe", "critical"]

# multiplicative composition shifts by severity group (truth)
COMP_SHIFT = {
    "mild": {"CD14 Mono": 1.3, "Plasmablast": 2.0, "pDC": 0.7, "CD8 T": 0.9},
    "severe": {"CD14 Mono": 2.0, "Plasmablast": 4.0, "pDC": 0.35, "CD8 T": 0.6, "NK": 0.65, "cDC": 0.5},
}


def _gene_universe(n_background: int, rng) -> list[str]:
    named = []
    for _, (_, markers) in CELL_TYPES.items():
        named += markers
    named += IFN_GENES + SEVERE_MONO_UP + SEVERE_MONO_DOWN + SEVERE_LYMPH_UP + ARTEFACT_GENES
    named += MT_GENES + RIBO_GENES + OTHER
    named = list(dict.fromkeys(named))
    background = [f"SIMG{i:05d}" for i in range(n_background)]
    return named + background


def _severity_group(level: str) -> str:
    return {"healthy": "healthy", "mild": "mild", "moderate": "mild",
            "severe": "severe", "critical": "severe"}[level]


# --------------------------------------------------------------------------
# Study definitions: each study encodes metadata its own way
# --------------------------------------------------------------------------
STUDIES = {
    "S1_newcastle": dict(n_donors=12, label_depth=0, batch_sd=0.30, lib=1.0,
                         sev_col="Status_on_day_collection_summary",
                         sev_fmt={"healthy": "Healthy", "mild": "Mild", "moderate": "Moderate",
                                  "severe": "Severe", "critical": "Critical"},
                         donor_col="patient_id", age_col=("Age", "numeric"), day_col="Days_from_onset"),
    "S2_berlin": dict(n_donors=11, label_depth=1, batch_sd=0.35, lib=1.3,
                      sev_col="who_per_sample",
                      sev_fmt={"healthy": "0", "mild": "2", "moderate": "4", "severe": "5", "critical": "7"},
                      donor_col="donor", age_col=("age_range", "decade"), day_col="days_after_onset",
                      artefact=True),
    "S3_seattle": dict(n_donors=10, label_depth=0, batch_sd=0.30, lib=0.8,
                       sev_col="severity",
                       sev_fmt={"healthy": "HC", "mild": "mild/moderate", "moderate": "mild/moderate",
                                "severe": "severe/critical", "critical": "severe/critical"},
                       donor_col="Donor_ID", age_col=("development_stage", "census"), day_col=None,
                       unannotated_frac=0.25),
    "S4_stanford": dict(n_donors=10, label_depth=1, batch_sd=0.40, lib=1.1,
                        sev_col="disease_status",
                        sev_fmt={"healthy": "control", "mild": "outpatient", "moderate": "hospitalised",
                                 "severe": "ICU", "critical": "ICU"},
                        donor_col="subject", age_col=("Age", "numeric"), day_col="DPO"),
    # held-out cohorts
    "S5_cambridge": dict(n_donors=12, label_depth=0, batch_sd=0.35, lib=0.9,
                         sev_col="Clinical status",
                         sev_fmt={"healthy": "healthy control", "mild": "mild", "moderate": "moderate",
                                  "severe": "severe", "critical": "critical"},
                         donor_col="sample_donor", age_col=("Age", "numeric"),
                         day_col="days_since_symptom_onset", heavy_ambient=True),
    "S6_seoul": dict(n_donors=10, label_depth=1, batch_sd=0.45, lib=1.2,
                     sev_col="WHO_ordinal_scale",
                     sev_fmt={"healthy": "WHO 0", "mild": "WHO 2", "moderate": "WHO 4",
                              "severe": "WHO 6", "critical": "WHO 7"},
                     donor_col="individual", age_col=("development_stage", "census"),
                     day_col="sampling_day"),
}


def _decade(age: float) -> str:
    lo = int(age // 10 * 10)
    return f"{lo}-{lo + 9}"


def simulate(out_dir: str | Path, n_background: int = 1300, cells_per_sample: tuple[int, int] = (300, 480),
             seed: int = 0, studies: dict | None = None) -> dict:
    """Write one raw .h5ad per study into ``out_dir``; return the ground truth."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    studies = studies or STUDIES
    genes = _gene_universe(n_background, rng)
    G = len(genes)
    gidx = {g: i for i, g in enumerate(genes)}
    ct_names = list(CELL_TYPES)

    # baseline log-mean expression per gene, then cell-type profiles
    base = rng.normal(-1.2, 1.3, G)
    for g in MT_GENES:
        base[gidx[g]] = 1.6
    for g in RIBO_GENES:
        base[gidx[g]] = 2.2
    for g in ["MALAT1", "ACTB", "B2M", "TMSB4X"]:
        base[gidx[g]] = 3.0
    for g in ["HBB", "HBA1", "HBA2", "XIST", "RPS4Y1", "DDX3Y"] + ARTEFACT_GENES:
        base[gidx[g]] = -4.0
    profiles = {}
    all_markers = {m for _, ms in CELL_TYPES.values() for m in ms}
    for ct, (_, markers) in CELL_TYPES.items():
        p = base + rng.normal(0, 0.25, G)
        for m in all_markers - set(markers):  # markers are near-silent elsewhere
            p[gidx[m]] = -4.5
        for m in markers:
            p[gidx[m]] = max(p[gidx[m]], 0.5) + 2.6
        if ct in ("CD14 Mono", "CD16 Mono", "cDC", "B naive", "B memory"):
            for m in SEVERE_MONO_DOWN:
                p[gidx[m]] = 1.8
        profiles[ct] = p

    # true DE (log-scale effects)
    def de_effect(ct: str, group: str) -> np.ndarray:
        eff = np.zeros(G)
        if group == "healthy":
            return eff
        strength = 1.0 if group == "mild" else 1.4
        ifn = 1.6 if ct in ("CD14 Mono", "CD16 Mono", "pDC", "cDC") else 0.9
        for g in IFN_GENES:
            eff[gidx[g]] += ifn * strength
        if group == "severe" and ct in ("CD14 Mono", "CD16 Mono"):
            for g in SEVERE_MONO_UP:
                eff[gidx[g]] += 2.2
            for g in SEVERE_MONO_DOWN:
                eff[gidx[g]] -= 1.3
        if group == "severe" and ct in ("CD8 T", "NK", "Plasmablast"):
            for g in SEVERE_LYMPH_UP:
                eff[gidx[g]] += 1.2
        return eff

    truth = {"genes": genes, "comp_shift": COMP_SHIFT,
             "de": {"ifn": IFN_GENES, "severe_mono_up": SEVERE_MONO_UP,
                    "severe_mono_down": SEVERE_MONO_DOWN, "severe_lymph_up": SEVERE_LYMPH_UP},
             "artefact": {"study": [k for k, v in studies.items() if v.get("artefact")],
                          "genes": ARTEFACT_GENES}, "studies": {}}

    for s_i, (study, spec) in enumerate(studies.items()):
        srng = np.random.default_rng(seed * 100 + s_i + 1)
        batch = srng.normal(0, spec["batch_sd"], G)
        batch[[gidx[g] for g in MT_GENES]] *= 0.3
        n_d = spec["n_donors"]
        # ~1/3 healthy; at least 2 donors in each disease group, rest random
        n_h = max(2, n_d // 3)
        rest = n_d - n_h - 4
        levels = (["healthy"] * n_h + ["mild", "moderate", "severe", "critical"] +
                  list(srng.choice(["mild", "moderate", "severe", "critical"], max(rest, 0),
                                   p=[0.25, 0.25, 0.3, 0.2])))
        srng.shuffle(levels)
        obs_rows, blocks = [], []
        for d in range(n_d):
            level = levels[d]
            group = _severity_group(level)
            donor = f"{study.split('_')[0]}-D{d + 1:02d}"
            age = float(np.clip(srng.normal(58 if group == "severe" else 47, 13), 19, 90))
            sex = srng.choice(["female", "male"])
            day = np.nan if group == "healthy" else float(srng.integers(3, 21))
            donor_eff = srng.normal(0, 0.12, G)
            # composition
            props = np.array([CELL_TYPES[c][0] for c in ct_names], float)
            for c, f in COMP_SHIFT.get(group, {}).items():
                props[ct_names.index(c)] *= f
            props = srng.dirichlet(props / props.sum() * 120)
            n_cells = int(srng.integers(*cells_per_sample))
            cts = srng.choice(len(ct_names), n_cells, p=props)
            lib = srng.lognormal(np.log(2600 * spec["lib"]), 0.45, n_cells)
            X = np.zeros((n_cells, G), np.float32)
            for k in np.unique(cts):
                ct = ct_names[k]
                mu = profiles[ct] + batch + donor_eff + de_effect(ct, group)
                if sex == "female":
                    mu[gidx["XIST"]] = 1.5
                else:
                    mu[gidx["RPS4Y1"]] = 1.0
                    mu[gidx["DDX3Y"]] = 0.2
                if spec.get("artefact") and group == "severe":
                    for g in ARTEFACT_GENES:
                        mu[gidx[g]] = 1.6
                w = np.exp(mu)
                w /= w.sum()
                idx = np.where(cts == k)[0]
                means = lib[idx, None] * w[None, :]
                r = 3.0
                X[idx] = srng.negative_binomial(r, r / (r + means)).astype(np.float32)
            labels = [ct_names[k] for k in cts]
            quality = np.array(["good"] * n_cells, dtype=object)
            # low-quality cells: high MT, low library
            lq = srng.random(n_cells) < 0.04
            if lq.any():
                mt = [gidx[g] for g in MT_GENES]
                X[np.ix_(lq, mt)] *= srng.uniform(6, 14, (lq.sum(), 1)).astype(np.float32)
                X[lq] = np.floor(X[lq] * srng.uniform(0.15, 0.45, (lq.sum(), 1))).astype(np.float32)
                quality[lq] = "low_quality"
            # ambient RNA: add soup profile
            soup = X.sum(0) / X.sum()
            contam = 0.15 if (spec.get("heavy_ambient") and d == 0) else srng.uniform(0.01, 0.04)
            amb = srng.poisson(np.outer(X.sum(1) * contam, soup)).astype(np.float32)
            X += amb
            # heterotypic doublets
            n_db = int(0.06 * n_cells)
            a = srng.choice(n_cells, n_db, replace=False)
            b = srng.choice(n_cells, n_db, replace=False)
            dbl = X[a] + X[b]
            X = np.vstack([X, dbl])
            labels = labels + [labels[i] for i in a]
            quality = np.concatenate([quality, np.array(["doublet"] * n_db, dtype=object)])
            n_tot = X.shape[0]
            rows = pd.DataFrame({"true_label": labels, "true_quality": quality})
            rows["donor"] = donor
            rows["level"] = level
            rows["group"] = group
            rows["age"] = age
            rows["sex"] = sex
            rows["day"] = day
            rows["sample"] = f"{donor}-T1"
            rows["ambient_true"] = contam
            obs_rows.append(rows)
            blocks.append(sp.csr_matrix(X))
            truth["studies"].setdefault(study, {})[donor] = {"level": level, "group": group,
                                                             "n_cells": n_tot, "contamination": contam}

        X = sp.vstack(blocks).tocsr()
        obs = pd.concat(obs_rows, ignore_index=True)
        # ---- author-style metadata (deliberately inconsistent across studies)
        meta = pd.DataFrame(index=[f"{study}_c{i}" for i in range(len(obs))])
        meta[spec["donor_col"]] = obs["donor"].values
        meta[spec["sev_col"]] = [spec["sev_fmt"][lv] for lv in obs["level"]]
        kind = spec["age_col"][1]
        if kind == "numeric":
            meta[spec["age_col"][0]] = obs["age"].round().astype(int).values
        elif kind == "decade":
            meta[spec["age_col"][0]] = [_decade(a) for a in obs["age"]]
        if spec.get("day_col"):
            meta[spec["day_col"]] = obs["day"].values
        meta["sample_id"] = obs["sample"].values
        # CELLxGENE-standard columns (present for every Census dataset)
        meta["donor_id"] = obs["donor"].values
        meta["sex"] = obs["sex"].values
        meta["disease"] = np.where(obs["group"] == "healthy", "normal", "COVID-19")
        meta["development_stage"] = [f"{int(round(a))}-year-old human stage" for a in obs["age"]]
        meta["assay"] = "10x 3' v3" if s_i % 2 == 0 else "10x 5' v2"
        meta["tissue"] = "blood"
        meta["dataset_id"] = f"sim-{study.lower()}"
        names, ids = [], []
        for lab in obs["true_label"]:
            opts = AUTHOR_NAMES[lab]
            nm, cid = opts[min(spec["label_depth"], len(opts) - 1)]
            names.append(nm)
            ids.append(cid)
        names, ids = np.array(names, dtype=object), np.array(ids, dtype=object)
        if spec.get("unannotated_frac"):
            m = srng.random(len(names)) < spec["unannotated_frac"]
            names[m], ids[m] = "unknown", "unknown"
        meta["cell_type"] = names
        meta["cell_type_ontology_term_id"] = ids
        # hidden truth columns (prefixed, ignored by the pipeline)
        for c in ["true_label", "true_quality", "group", "ambient_true"]:
            meta[f"_truth_{c}"] = obs[c].values
        var = pd.DataFrame({"feature_name": genes},
                           index=[f"ENSGSIM{i:07d}" for i in range(G)])
        a_ = ad.AnnData(X=X.astype(np.float32), obs=meta, var=var)
        a_.uns["title"] = f"Simulated COVID-19 PBMC study {study}"
        a_.write_h5ad(out_dir / f"{study}.h5ad", compression="gzip")
    with open(out_dir / "ground_truth.json", "w") as fh:
        json.dump(truth, fh, indent=1, default=str)
    return truth


if __name__ == "__main__":  # pragma: no cover
    import sys
    simulate(sys.argv[1] if len(sys.argv) > 1 else "data/sim")
