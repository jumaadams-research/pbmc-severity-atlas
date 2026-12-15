"""Single dispatcher for Snakemake `script:` rules: keeps rules declarative and
all logic in the tested `atlas` package."""
import shutil
import sys
from pathlib import Path

ROOT = Path(snakemake.scriptdir).resolve().parents[1]  # noqa: F821
sys.path.insert(0, str(ROOT / "src"))

import atlas  # noqa: E402,F401  (thread settings)

sm = snakemake  # noqa: F821
cfg = sm.config
step = sm.params.step
inp, out = sm.input, sm.output
R = cfg.get("results_dir", "results")


def cohort_of(study):
    return cfg["studies"][study]["cohort"]


if step == "simulate":
    from atlas.simulate import simulate
    simulate(Path(out[0]).parent, seed=cfg["simulate"]["seed"], n_background=cfg["simulate"]["n_background"])

elif step == "download":
    from atlas.census import download_study
    study = sm.wildcards.study
    download_study(cfg["studies"][study]["dataset_id"], out[0], cfg["census"])

elif step == "harmonise":
    from atlas import harmonise
    s = sm.wildcards.study
    harmonise.run(inp[0], out.h5ad, out.decisions, out.columns, s, cohort_of(s), cfg["metadata_map"],
                  cfg["severity_vocab"], cfg["celltype_map"])

elif step == "qc":
    from atlas import qc
    qc.run(inp[0], out.h5ad, out.summary, out.thresholds, out.ambient, cfg["qc"])

elif step == "merge":
    from atlas import merge
    held = [s for s, v in cfg["studies"].items() if v["cohort"] == "heldout"]
    train = [s for s, v in cfg["studies"].items() if v["cohort"] == "train"]
    merge.run(list(inp), train, held, out.train, out.heldout, out.info, cfg["merge"])

elif step == "integrate":
    from atlas import integrate
    m = sm.wildcards.method
    model_dir = f"{R}/models/{m}" if m in ("scvi", "scanvi") else None
    integrate.run_method(m, inp.train, out[0], cfg["integration"], model_dir=model_dir, threads=sm.threads)

elif step == "benchmark":
    from atlas import benchmark
    emb = {Path(f).stem: f for f in inp.emb}
    benchmark.run(inp.train, emb, out.csv, out.choice, out.fig, cfg["benchmark"])

elif step == "map_query":
    from atlas import reference
    reference.map_query(inp.train, inp.heldout, f"{R}/models/scanvi", out.mapped, out.ref_latent,
                        cfg["integration"], threads=sm.threads)

elif step == "evaluate_mapping":
    from atlas import reference
    reference.evaluate(inp[0], cfg["celltype_map"], Path(out.metrics).parent)
    shutil.copy(Path(out.metrics).parent / "label_transfer.png", out.fig)

elif step == "package_model":
    import anndata as ad
    import numpy as np
    import pandas as pd
    from atlas import reference
    dst = Path(out[0]).parent
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(f"{R}/models/scanvi", dst)
    a = ad.read_h5ad(inp.train, backed="r")
    v = np.load(dst / "var_names.npz")["var_names"]
    pd.DataFrame({"gene_id": v, "gene_symbol": a.var.loc[v, "gene_symbol"].values}).to_csv(
        dst / "gene_symbols.csv", index=False)
    a.file.close()
    reference.write_model_card(str(dst), inp.info, inp.metrics, inp.choice,
                               {"model_name": cfg.get("title", "PBMC severity atlas") + " — scANVI reference",
                                "disease_label": cfg.get("census", {}).get("disease", "COVID-19")})

elif step == "annotate":
    from atlas import annotate
    annotate.run(inp.train, inp.mapped, inp.ref_latent, inp.choice, f"{R}/integration", out.train, out.heldout,
                 out.umap, cfg["annotation"])

elif step == "pseudobulk":
    from atlas import annotate
    annotate.pseudobulk(inp[0], out[0], cfg["pseudobulk"])

elif step == "milo":
    from atlas import da
    da.run(inp[0], out.res, out.summary, cfg["milo"])

elif step == "programs":
    from atlas import programs
    programs.run(inp.train, inp.heldout, out.csv, out.usage, cfg["programs"])

elif step == "ccc":
    from atlas import ccc
    ccc.run(inp[0], out.res, out.calls, cfg["ccc"])

elif step == "replication":
    from atlas import replication
    replication.run(dict(inp), Path(out.summary).parent, cfg["replication"])
    shutil.copy(Path(out.summary).parent / "replication.png", out.fig)

elif step == "figures":
    from atlas import da, figures
    figures.qc_waterfall(list(inp.qc), out.qc, out.qc_table)
    figures.umaps(inp.train, inp.heldout, out.umap)
    figures.composition(inp.comp_train, inp.comp_heldout, out.comp)
    figures.de_landscape(inp.de_train, out.de)
    da.plot(inp.milo, out.milo, cfg["milo"].get("spatial_fdr", 0.1))
    figures.programs_plot(inp.programs, out.programs)

elif step == "mapping_decisions":
    from atlas import report
    report.mapping_decisions(list(inp.dec), list(inp.thr), out[0])

elif step == "explorer":
    from atlas import explorer
    explorer.build(inp.train, inp.heldout, inp.de, Path(out.html).parent, cfg["explorer"])

elif step == "report":
    from atlas import report
    report.report(dict(inp), out[0], cfg)

else:
    raise ValueError(f"unknown step {step}")
