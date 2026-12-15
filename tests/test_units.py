"""Unit tests for the statistical and mapping logic (fast, no model training)."""
import numpy as np
import pandas as pd
import pytest

from atlas.da import spatial_fdr
from atlas.harmonise import CellTypeMapper, SeverityMapper, parse_age, parse_sex
from atlas.qc import mad_bounds
from atlas.replication import pi1
from atlas.utils import bh_fdr, load_yaml


@pytest.fixture(scope="module")
def sev():
    return SeverityMapper(load_yaml("config/severity_vocab.yaml"))


@pytest.fixture(scope="module")
def ct():
    return CellTypeMapper(load_yaml("config/celltype_map.yaml"))


@pytest.mark.parametrize("raw,level", [
    ("Healthy", "healthy"), ("HC", "healthy"), ("healthy control", "healthy"),
    ("Asymptomatic", "asymptomatic"), ("Mild", "mild"), ("outpatient", "mild"),
    ("non-hospitalised", "mild"), ("Moderate", "moderate"), ("hospitalized", "moderate"),
    ("Severe", "severe"), ("Critical", "critical"), ("ICU", "critical"), ("severe/critical", "critical"),
    ("mild/moderate", "moderate"),
])
def test_severity_regex(sev, raw, level):
    assert sev.map_value(raw, None, None)[0] == level


def test_severity_who_and_explicit(sev):
    assert sev.map_value("5", None, "ordinal8")[0] == "severe"
    assert sev.map_value("WHO 7", None, "ordinal8")[0] == "critical"
    assert sev.map_value("6", None, "cps10")[0] == "severe"
    assert sev.map_value("4", None, None)[0] == "unmapped"          # numeric needs a declared scale
    assert sev.map_value("ICU", {"ICU": "severe"}, None) == ("severe", "explicit")
    assert sev.map_value("LPS_90mins", None, None)[0] == "unmapped"
    assert sev.groups["moderate"] == "mild" and sev.groups["critical"] == "severe"


@pytest.mark.parametrize("raw,years", [
    ("45", 45), ("45-year-old human stage", 45), ("50-59", 54.5), ("sixth decade human stage", 54.5),
    ("80 year-old and over human stage", 80),
])
def test_parse_age(raw, years):
    assert parse_age(raw)[0] == pytest.approx(years)


def test_parse_age_unknown():
    assert np.isnan(parse_age("adult")[0])


def test_parse_sex():
    assert parse_sex("F") == "female" and parse_sex("male") == "male" and parse_sex("unknown") == "unknown"


@pytest.mark.parametrize("raw,label,parent", [
    ("CD4-positive, alpha-beta T cell", "CD4 T", "T"),
    ("CD4-positive, CD25-positive, alpha-beta regulatory T cell", "Treg", "T"),
    ("classical monocyte", "CD14 Mono", "Mono"),
    ("non-classical monocyte", "CD16 Mono", "Mono"),
    ("CD14-low, CD16-positive monocyte", "CD16 Mono", "Mono"),
    ("plasmacytoid dendritic cell", "pDC", "DC"),
    ("conventional dendritic cell", "cDC", "DC"),
    ("plasma cell", "Plasmablast", "B"),
    ("B cell", "Unknown", "B"),          # coarser than atlas: unlabelled, parent kept
    ("monocyte", "Unknown", "Mono"),
    ("mucosal invariant T cell", "other T", "T"),
])
def test_celltype_map(ct, raw, label, parent):
    assert ct.map_value(raw)[:2] == (label, parent)


def test_mad_bounds():
    x = np.r_[np.random.default_rng(0).normal(10, 1, 1000), [100]]
    lo, hi = mad_bounds(x, 5)
    assert lo < 10 < hi and hi < 100


def test_bh_matches_statsmodels():
    from statsmodels.stats.multitest import multipletests
    p = np.random.default_rng(1).uniform(size=200) ** 3
    assert np.allclose(bh_fdr(p), multipletests(p, method="fdr_bh")[1])


def test_spatial_fdr_equal_weights_is_bh():
    p = np.random.default_rng(2).uniform(size=300) ** 2
    assert np.allclose(spatial_fdr(p, np.ones_like(p)), bh_fdr(p))


def test_spatial_fdr_reference_impl():
    # direct port of miloR::graphSpatialFDR (k-distance weighting)
    rng = np.random.default_rng(3)
    p, kd = rng.uniform(size=50), rng.uniform(0.5, 2, 50)
    w = 1 / kd
    o = np.argsort(p)
    adj = np.empty(50)
    tmp = w[o].sum() * p[o] / np.cumsum(w[o])
    adj[o] = np.minimum(np.minimum.accumulate(tmp[::-1])[::-1], 1)
    assert np.allclose(spatial_fdr(p, kd), adj)


def test_pi1():
    rng = np.random.default_rng(4)
    null = rng.uniform(size=5000)
    assert pi1(null) < 0.05
    mix = np.r_[rng.uniform(size=2500), rng.beta(0.05, 1, 2500)]
    assert 0.4 < pi1(mix) < 0.6


def test_one_sample_per_donor():
    import anndata as ad
    from atlas.merge import one_sample_per_donor
    obs = pd.DataFrame({"donor_id": ["d1"] * 4 + ["d2"] * 2, "sample_id": ["s1", "s1", "s2", "s2", "s3", "s3"],
                        "sampling_day": [10, 10, 3, 3, np.nan, np.nan]}, index=[f"c{i}" for i in range(6)])
    a, dropped = one_sample_per_donor(ad.AnnData(np.zeros((6, 1)), obs=obs))
    assert set(a.obs.sample_id) == {"s2", "s3"} and dropped == ["s1"]   # earliest day kept
