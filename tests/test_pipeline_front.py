"""Integration test of simulate -> harmonise -> QC against the simulator's ground truth."""
import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from atlas import harmonise, qc
from atlas.simulate import STUDIES, simulate


@pytest.fixture(scope="module")
def sim(tmp_path_factory):
    d = tmp_path_factory.mktemp("sim")
    small = {k: {**v, "n_donors": 6} for k, v in list(STUDIES.items())[:5]}
    small["S5_cambridge"]["n_donors"] = 8
    simulate(d, n_background=300, cells_per_sample=(200, 260), seed=1, studies=small)
    return d, small


def test_harmonise_all_studies(sim, tmp_path):
    d, studies = sim
    for s in studies:
        harmonise.run(d / f"{s}.h5ad", tmp_path / f"{s}.h5ad", tmp_path / f"{s}.tsv", tmp_path / f"{s}_c.tsv", s,
                      "train", "config/metadata_map.sim.yaml", "config/severity_vocab.yaml",
                      "config/celltype_map.yaml")
        a = ad.read_h5ad(tmp_path / f"{s}.h5ad")
        # every cell mapped and the group equals the simulator's truth
        assert (a.obs.severity_group.astype(str) == a.obs._truth_group.astype(str)).all(), s
        known = a.obs.atlas_label != "Unknown"
        assert (a.obs.atlas_label[known].astype(str) == a.obs._truth_true_label[known].astype(str)).all(), s


def test_qc_removes_bad_cells_and_contaminated_sample(sim, tmp_path):
    d, studies = sim
    s = "S5_cambridge"
    harmonise.run(d / f"{s}.h5ad", tmp_path / "h.h5ad", tmp_path / "h.tsv", tmp_path / "c.tsv", s, "heldout",
                  "config/metadata_map.sim.yaml", "config/severity_vocab.yaml", "config/celltype_map.yaml")
    cfg = dict(nmads=5, nmads_mt=3, max_pct_mt=20, min_cells_per_sample=50)
    qc.run(tmp_path / "h.h5ad", tmp_path / "q.h5ad", tmp_path / "s.csv", tmp_path / "t.json", tmp_path / "a.csv", cfg)
    h, q = ad.read_h5ad(tmp_path / "h.h5ad"), ad.read_h5ad(tmp_path / "q.h5ad")
    kept = h.obs_names.isin(q.obs_names)
    tq = h.obs._truth_true_quality.astype(str).values
    assert kept[tq == "low_quality"].mean() < 0.1           # >90% of damaged cells removed
    assert kept[tq == "good"].mean() > 0.85                 # few good cells lost (incl. flagged sample)
    thr = json.load(open(tmp_path / "t.json"))
    assert any("D01" in x for x in thr["ambient_flagged_samples"])   # the 15%-soup sample
    summ = pd.read_csv(tmp_path / "s.csv").set_index("step").n_cells
    assert summ["input"] - summ.drop(["input", "final"]).sum() == summ["final"]   # additive waterfall
