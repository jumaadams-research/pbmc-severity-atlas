# pbmc-severity-atlas

**A cross-study immune atlas with a reusable reference model.** How do circulating immune cell states shift across disease severity, and do those shifts replicate in cohorts the model never saw?

One Snakemake pipeline goes from public data to a published reference model. It harmonises several independent PBMC studies from CELLxGENE Census, runs QC at scale, benchmarks integration methods quantitatively, trains a scANVI reference, maps fully held-out studies onto it with scArches, tests severity biology with donor-level statistics, and checks every discovery finding for replication in the held-out cohort.

[![ci](https://github.com/jumaadams-research/pbmc-severity-atlas/actions/workflows/ci.yml/badge.svg)](.github/workflows/ci.yml)
Python · scvi-tools · scArches · scib-metrics · Harmony · Milo · edgeR · LIANA · NMF · Snakemake

---

## What makes it different
| | Typical single-dataset analysis | This atlas |
|---|---|---|
| Data | one study | ≥5 independent studies, one held out entirely |
| Metadata | used as given | 6 severity vocabularies mapped to one schema; every decision logged |
| QC | fixed thresholds | per-study MAD thresholds, per-sample doublets, ambient-RNA estimate, cells removed per step |
| Integration | picked by eye on a UMAP | 4–5 methods scored with 10 scib-metrics; chosen by score |
| Labels | clustering + markers | trained scANVI reference; transfer accuracy measured on unseen studies, with calibration |
| Statistics | cells as replicates | **donor** as the unit: pseudobulk edgeR QL, Milo with spatial FDR |
| Trust | p-values in one cohort | pre-registered replication rules in held-out studies; failures listed by name |

## Pipeline
```
Census discovery ─► download source H5AD ─► 1 harmonise ─► 2 QC ─► merge (1 sample/donor, HVGs on train only)
      ─► 3 integrate {PCA, Harmony, Seurat RPCA, scVI, scANVI} ─► scib-metrics benchmark ─► selection.json
      ─► 4 scANVI reference ─► scArches mapping of held-out studies ─► label-transfer metrics ─► packaged model
      ─► 5 composition · pseudobulk DE (edgeR) · Milo DA · NMF programmes · LIANA CCC     (both cohorts)
      ─► 6 replication (rules fixed in config) ─► 7 figures · explorer · REPORT.md
```
38 jobs. Every step is a function in `src/atlas/`; `workflow/scripts/step.py` only dispatches. Design reasoning for each step is in [docs/METHODS.md](docs/METHODS.md).

## Validated end to end
The full pipeline runs on a simulated six-study cohort (`config/test.yaml`; 7.7 min on 2 CPUs). The simulator plants the problems real atlases have, plus known answers to check against: inconsistent metadata vocabularies, mixed label granularity, study batch effects, damaged cells, doublets, one sample with 15% ambient RNA, known composition shifts and DE. It also plants one trap: a dissociation-stress signature confounded with severity in a single training study.

Results from that run (`results_example/`, full [REPORT](results_example/REPORT.md)):

| Step | Result |
|---|---|
| Harmonisation | 6 vocabularies (free text, WHO ordinal, care setting) mapped; donors' severity groups match ground truth exactly (tested) |
| QC | 5.9–7.4% of cells removed per study (12.3% in S5, which includes the flagged sample); 100% of damaged cells removed; the 15%-contaminated sample flagged (estimate 11%; highest clean sample 3.7%) and excluded. The ambient estimate correlates 0.98 with true contamination |
| Integration | scANVI > scVI > Harmony > PCA (scaled total 0.77 / 0.55 / 0.47 / 0); label-free winner scVI |
| Reference mapping | held-out label transfer: accuracy 0.986, macro-F1 0.982, ECE 0.042; coarse "B cell" labels resolved to the right lineage in 99.6% |
| Composition | recovered every planted shift: CD14 Mono ↑, plasmablasts ↑, CD8 T / NK / pDC / cDC ↓ in severe |
| Pseudobulk DE | 307 hits; top genes are the planted interferon and severe-monocyte genes (IFI6, IFIT3, VSIG4, CLU, MCEMP1); HLA class II ↓ in monocytes |
| Replication | DE 92% (median logFC r = 0.87), DA 69%, composition 60%, programmes 56%, CCC 24% |
| The trap | edgeR with a study covariate never called the stress genes. NMF did find stress "programmes" in discovery; 4 of 6 are flagged as attenuated or not replicated. The other 2 also absorbed genuine activation genes (CD69, TOP2A) and replicate at ~40% of their discovery effect. This is exactly why the replication step exists. |

These are simulated numbers. They show the pipeline recovers known truth; they are not biological claims. Expect lower transfer accuracy and replication rates on real studies.

![atlas](results_example/figures/umap_atlas.png)
![benchmark](results_example/figures/integration_benchmark.png)
![replication](results_example/figures/replication.png)

## Run it on real data (COVID-19 PBMC, CELLxGENE Census)
```bash
conda env create -f environment.yml && conda activate atlas
atlas discover --config config/config.yaml        # ranks eligible Census studies -> results/census/candidates.csv
# put >=4 training + 1-2 held-out dataset_ids in config/config.yaml
snakemake -s workflow/Snakefile -c 8 --until harmonise
# read results/harmonise/*_columns.tsv, complete config/metadata_map.yaml
snakemake -s workflow/Snakefile -c 8
```
GPU is used automatically for scVI/scANVI. A ready-made Kaggle notebook (GPU, internet on) is in [`notebooks/kaggle_full_run.ipynb`](notebooks/kaggle_full_run.ipynb). Lupus or rheumatoid arthritis: change `census.disease` and the study list; nothing else is COVID-specific.

Simulated test: `atlas simulate` is not needed; just run `snakemake -s workflow/Snakefile --configfile config/test.yaml -c 2`.

## Use the reference model
```bash
atlas map --query my_pbmc.h5ad --model results/reference_model --out mapped.h5ad --batch-key sample_id
```
Predicted labels, calibrated confidence and the shared latent space for any PBMC count matrix. Walkthrough: [docs/TUTORIAL_mapping.md](docs/TUTORIAL_mapping.md). Publish: `python workflow/scripts/publish_model.py hf <user>/<repo>` (Hugging Face Hub) or `... zenodo` (DOI bundle). The model ships with a model card holding its validation numbers.

## Explorer
`results/explorer/` is a static, dependency-free UMAP viewer: colour by cell type, severity, study or cohort; search ~50 genes; filter held-out cells by mapping confidence; zoom, pan, hover. Turn on GitHub Pages (`/docs` folder) to publish the example at `docs/explorer/`.

## Repository
```
config/      config.yaml (Census run) · test.yaml (simulation) · severity_vocab · celltype_map · metadata_map
src/atlas/   census harmonise qc merge integrate benchmark reference annotate da programs ccc replication figures explorer report cli simulate
workflow/    Snakefile · scripts/ (step dispatcher, edgeR pseudobulk + Milo QL in R, Seurat RPCA, model publishing)
tests/       41 tests: vocabularies, ontology mapping, MAD/BH/spatial-FDR/pi1 vs reference implementations, harmonise+QC vs ground truth
docs/        METHODS.md · TUTORIAL_mapping.md · explorer/ (GitHub Pages)
results_example/  REPORT, figures, replication tables from the simulated run
```
CI: unit tests and lint on every push, plus the full Snakemake DAG on a small simulated subsample.

## Honest limitations
* Census ships filtered matrices, so ambient RNA is *estimated* (SoupX-style marker method), not removed. Severely contaminated samples are excluded.
* Group-level CCC pools donors. It ranks interactions and does not test donor-level differences, which is why CCC replicates least.
* scANVI's bio-conservation score is optimistic because it trains on labels. The label-free ranking is reported, and `selection_pool: label_free` switches the choice.
* Milo neighbourhoods are cohort-specific, so DA replication is judged at cell-type level.
* The Seurat RPCA arm needs `r-seurat` (in `environment.yml`); it is off in the CPU test config.

## Citation
See `CITATION.cff`. Author: Juma Adams Awiti ([ORCID 0009-0001-4548-2758](https://orcid.org/0009-0001-4548-2758)). MIT licence.
