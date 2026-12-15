"""Metadata harmonisation: map every study onto one donor/sample schema.

Output obs schema (one row per cell):
    study, dataset_id, donor_id, sample_id, age, sex, disease,
    severity_raw, severity, severity_group, severity_ordinal, sampling_day,
    assay, cell_type_author, atlas_label, atlas_parent

Every distinct raw value -> mapped value decision is written to a decisions
table (field, raw_value, mapped_value, rule, n_cells) so the mapping can be
audited and reproduced; `report.py` turns these into docs/mapping_decisions.md.
"""
from __future__ import annotations

import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from .utils import LOG, ensure_dir, load_yaml

CANDIDATE_SEVERITY_COLS = re.compile(r"sever|status|who|ordinal|clinical|outcome|condition|group", re.I)
TRUTH_PREFIX = "_truth_"


# ---------------------------------------------------------------- inspection
def inspect_columns(adata: ad.AnnData, max_values: int = 12) -> pd.DataFrame:
    """Summarise every obs column so a curator can fill metadata_map.yaml."""
    rows = []
    for c in adata.obs.columns:
        if c.startswith(TRUTH_PREFIX):
            continue
        s = adata.obs[c]
        vals = s.astype(str).value_counts()
        rows.append({"column": c, "dtype": str(s.dtype), "n_unique": int(s.nunique()),
                     "n_missing": int(s.isna().sum()),
                     "severity_candidate": bool(CANDIDATE_SEVERITY_COLS.search(c)),
                     "example_values": " | ".join(f"{k} ({v})" for k, v in vals.head(max_values).items())})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- severity
class SeverityMapper:
    def __init__(self, vocab: dict):
        self.vocab = vocab
        self.rules = [(re.compile(r["pattern"], re.I), r["level"]) for r in vocab["rules"]]
        self.groups = vocab["groups"]
        self.ordinal = vocab["ordinal"]

    def map_value(self, raw, explicit: dict | None, who_scale: str | None) -> tuple[str, str]:
        if raw is None or (isinstance(raw, float) and np.isnan(raw)):
            return "unmapped", "missing"
        s = str(raw).strip()
        if explicit:
            for k, v in explicit.items():
                if str(k).strip().lower() == s.lower():
                    return v, "explicit"
        m = re.fullmatch(r"(?:who[\s_-]*(?:score)?[\s_-]*)?(\d{1,2})(?:\.0)?", s, re.I)
        if m:
            if not who_scale:
                return "unmapped", "numeric value but no who_scale declared for study"
            scale = {int(k): v for k, v in self.vocab["who_scales"][who_scale].items()}
            n = int(m.group(1))
            if n in scale:
                return scale[n], f"who_scale:{who_scale}"
        for pat, level in self.rules:
            if pat.search(s):
                return level, f"regex:{pat.pattern}"
        return "unmapped", "no rule matched"


def autodetect_severity_column(obs: pd.DataFrame, mapper: SeverityMapper) -> str | None:
    best, best_frac = None, 0.0
    for c in obs.columns:
        if c.startswith(TRUTH_PREFIX) or not CANDIDATE_SEVERITY_COLS.search(c) or c == "disease":
            continue
        vals = obs[c].astype(str).unique()
        if len(vals) < 2 or len(vals) > 30:
            continue
        mapped = [mapper.map_value(v, None, None)[0] != "unmapped" for v in vals]
        frac = float(np.mean(mapped))
        if frac > best_frac:
            best, best_frac = c, frac
    return best if best_frac >= 0.8 else None


# ---------------------------------------------------------------- age
_WORD_DECADE = {"first": 0, "second": 10, "third": 20, "fourth": 30, "fifth": 40, "sixth": 50,
                "seventh": 60, "eighth": 70, "ninth": 80, "tenth": 90}


def parse_age(v) -> tuple[float, str]:
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return np.nan, "missing"
    s = str(v).strip().lower()
    if re.fullmatch(r"\d+(\.\d+)?", s):
        return float(s), "numeric"
    m = re.match(r"(\d+)-year-old", s)
    if m:
        return float(m.group(1)), "hsapdv year stage"
    m = re.match(r"(\d+)\s*(?:year-old)?\s*(?:and over|\+)", s)
    if m:
        return float(m.group(1)), "open-ended band -> lower bound"
    m = re.fullmatch(r"(\d+)\s*[-–to ]+\s*(\d+)(?:\s*y.*)?", s)
    if m:
        lo, hi = float(m.group(1)), float(m.group(2))
        return (lo + hi) / 2, "band midpoint"
    m = re.match(r"(\w+) decade", s)
    if m and m.group(1) in _WORD_DECADE:
        return _WORD_DECADE[m.group(1)] + 4.5, "hsapdv decade -> midpoint"
    return np.nan, "unparsed"


def parse_sex(v) -> str:
    s = str(v).strip().lower()
    if s in {"f", "female", "woman", "w"}:
        return "female"
    if s in {"m", "male", "man"}:
        return "male"
    return "unknown"


# ---------------------------------------------------------------- cell types
class CellTypeMapper:
    def __init__(self, cfg: dict):
        self.unknown = cfg.get("unknown_label", "Unknown")
        self.rules = [(re.compile(r["pattern"], re.I), r["label"], r.get("parent", r["label"]))
                      for r in cfg["rules"]]

    def map_value(self, raw) -> tuple[str, str, str]:
        s = "" if raw is None else str(raw).strip()
        for pat, label, parent in self.rules:
            if pat.search(s):
                return label, parent, f"regex:{pat.pattern}"
        return self.unknown, "Unknown", "no rule matched"


# ---------------------------------------------------------------- main
def harmonise_study(adata: ad.AnnData, study: str, study_map: dict, defaults: dict,
                    sev_mapper: SeverityMapper, ct_mapper: CellTypeMapper,
                    cohort: str) -> tuple[ad.AnnData, pd.DataFrame]:
    obs = adata.obs
    spec = {**defaults, **(study_map or {})}
    decisions = []

    def col(key):
        c = spec.get(key)
        return c if (c and c in obs.columns) else None

    out = pd.DataFrame(index=obs.index)
    out["study"] = study
    out["cohort"] = cohort
    out["dataset_id"] = obs["dataset_id"].astype(str) if "dataset_id" in obs else adata.uns.get(
        "source_dataset_id", study)
    donor_c = col("donor") or "donor_id"
    out["donor_id"] = study + ":" + obs[donor_c].astype(str)
    decisions.append(("donor_id", donor_c, "column", "source column", len(obs)))

    # severity
    sev_c = col("severity")
    if sev_c is None:
        sev_c = autodetect_severity_column(obs, sev_mapper)
        decisions.append(("severity", "column", str(sev_c), "auto-detected (review!)", len(obs)))
    explicit = spec.get("severity_values")
    who = spec.get("who_scale")
    if sev_c is not None:
        raw = obs[sev_c].astype(object)
    else:  # fall back to disease field: healthy vs unknown-severity disease
        raw = obs["disease"].map(lambda d: "healthy" if str(d) == "normal" else np.nan)
    uniq = pd.Series(raw).astype(str).value_counts()
    lookup = {}
    for v, n in uniq.items():
        level, rule = sev_mapper.map_value(None if v == "nan" else v, explicit, who)
        lookup[v] = level
        decisions.append(("severity", v, level, rule, int(n)))
    out["severity_raw"] = pd.Series(raw, index=obs.index).astype(str).values
    out["severity"] = out["severity_raw"].map(lookup)
    # healthy controls must also be disease == normal; flag contradictions
    if "disease" in obs:
        bad = (out["severity"] == "healthy") != (obs["disease"].astype(str) == "normal")
        if bad.any():
            n_bad = int(bad.sum())
            decisions.append(("severity", "contradiction with disease field", "unmapped",
                              "severity says healthy XOR disease says normal -> excluded", n_bad))
            out.loc[bad, "severity"] = "unmapped"
    out["severity_group"] = out["severity"].map(sev_mapper.groups).fillna("unmapped")
    out["severity_ordinal"] = out["severity"].map(sev_mapper.ordinal).astype(float)

    # sample: explicit column, else donor (+ timepoint if a donor has several)
    s_c = col("sample")
    if s_c:
        out["sample_id"] = study + ":" + obs[s_c].astype(str)
        decisions.append(("sample_id", s_c, "column", "source column", len(obs)))
    else:
        day_c = col("sampling_day")
        key = out["donor_id"] + "|" + out["severity_raw"] + (
            "|" + obs[day_c].astype(str) if day_c else "")
        out["sample_id"] = key
        decisions.append(("sample_id", "derived", "donor|severity|day", "no sample column", len(obs)))

    # age, sex, sampling day
    a_c = col("age") or ("development_stage" if "development_stage" in obs else None)
    if a_c:
        parsed = {v: parse_age(v) for v in obs[a_c].astype(str).unique()}
        out["age"] = obs[a_c].astype(str).map(lambda v: parsed[v][0]).astype(float)
        for rule in sorted({r for _, r in parsed.values()}):
            n = int(obs[a_c].astype(str).map(lambda v: parsed[v][1] == rule).sum())
            decisions.append(("age", a_c, "years", rule, n))
    else:
        out["age"] = np.nan
    sx_c = col("sex") or "sex"
    out["sex"] = obs[sx_c].map(parse_sex) if sx_c in obs else "unknown"
    d_c = col("sampling_day")
    out["sampling_day"] = pd.to_numeric(obs[d_c], errors="coerce") if d_c else np.nan
    decisions.append(("sampling_day", str(d_c), "days from onset",
                      "source column" if d_c else "not recorded -> NaN", len(obs)))
    out["disease"] = obs["disease"].astype(str) if "disease" in obs else "unknown"
    out["assay"] = obs["assay"].astype(str) if "assay" in obs else "unknown"

    # cell types
    ct_c = col("cell_type") or "cell_type"
    out["cell_type_author"] = obs[ct_c].astype(str) if ct_c in obs else "unknown"
    ct_lookup = {}
    for v, n in out["cell_type_author"].value_counts().items():
        lab, par, rule = ct_mapper.map_value(v)
        ct_lookup[v] = (lab, par)
        decisions.append(("cell_type", v, f"{lab} (parent {par})", rule, int(n)))
    out["atlas_label"] = out["cell_type_author"].map(lambda v: ct_lookup[v][0])
    out["atlas_parent"] = out["cell_type_author"].map(lambda v: ct_lookup[v][1])

    for c in obs.columns:  # keep hidden simulation truth for validation only
        if c.startswith(TRUTH_PREFIX):
            out[c] = obs[c].values
    for c in ["study", "cohort", "dataset_id", "donor_id", "sample_id", "severity_raw", "severity",
              "severity_group", "sex", "disease", "assay", "cell_type_author", "atlas_label", "atlas_parent"]:
        out[c] = out[c].astype("category")

    var = pd.DataFrame(index=adata.var_names.astype(str))
    var["gene_symbol"] = adata.var["feature_name"].astype(str).values if "feature_name" in adata.var \
        else adata.var_names.astype(str)
    new = ad.AnnData(X=adata.X, obs=out, var=var)
    new.obs_names = [f"{study}|{i}" for i in adata.obs_names]
    dec = pd.DataFrame(decisions, columns=["field", "raw_value", "mapped_value", "rule", "n_cells"])
    dec.insert(0, "study", study)
    n_unm = int((out["severity"] == "unmapped").sum())
    if n_unm:
        LOG.warning("%s: %d cells with unmapped severity (excluded downstream)", study, n_unm)
    return new, dec


def run(raw_path, out_h5ad, out_decisions, out_columns, study: str, cohort: str,
        metadata_map: str, severity_vocab: str, celltype_map: str) -> None:
    a = ad.read_h5ad(raw_path)
    mm = load_yaml(metadata_map)
    sev = SeverityMapper(load_yaml(severity_vocab))
    ct = CellTypeMapper(load_yaml(celltype_map))
    ensure_dir(out_columns)
    inspect_columns(a).to_csv(out_columns, sep="\t", index=False)
    new, dec = harmonise_study(a, study, (mm.get("studies") or {}).get(study, {}), mm.get("defaults", {}),
                               sev, ct, cohort)
    ensure_dir(out_h5ad)
    new.write_h5ad(out_h5ad, compression="gzip")
    dec.to_csv(out_decisions, sep="\t", index=False)
    LOG.info("%s harmonised: %d cells, %d donors, severity groups %s", study, new.n_obs,
             new.obs.donor_id.nunique(), new.obs.groupby("severity_group", observed=True).donor_id.nunique().to_dict())
