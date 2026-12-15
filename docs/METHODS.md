# Methods

Design decisions, with the reason for each. Code references point to `src/atlas/`.

## Study selection and data access (`census.py`)
* Candidate studies come from CELLxGENE Census (pinned LTS release): blood/PBMC, `is_primary_data`, 10x assays, the target disease plus `normal` controls. `atlas discover` ranks datasets by donor counts.
* Severity and sampling day are author metadata that Census does not standardise. Each study's original H5AD is therefore downloaded (`download_source_h5ad`) and subset; raw counts are taken from `.raw.X` when `.X` is normalised (CELLxGENE schema). Studies without raw counts are rejected, because scVI and pseudobulk need counts.
* Hold-out rule: 1–2 complete studies, ideally from a different centre or chemistry than the training studies, spanning all severity groups. They are excluded from every training and discovery step, including HVG selection.

## 1. Harmonisation (`harmonise.py`)
* One schema for all studies: donor, sample, age, sex, severity (6 levels), severity group (healthy / mild / severe), sampling day, author cell type, atlas label.
* Severity mapping, in priority order: explicit per-study overrides → WHO scale (ordinal-8 or CPS-10, declared per study, because the two scales disagree on the same number) → shared regex vocabulary → `unmapped`. Unmapped cells are excluded. Contradictions between the severity field and `disease` are excluded and logged.
* Analysis groups pool asymptomatic/mild/moderate and severe/critical. The 6-level scale is used inconsistently across studies (ICU vs WHO 6/7), but the boundary between "no high-flow oxygen" and "high-flow / ventilation" is consistent.
* Age: numeric, bands (midpoint), HsapDv stages (`45-year-old human stage`, `sixth decade` → 54.5), open bands (lower bound).
* Cell types: Cell Ontology names mapped to ~15 atlas labels by ordered regex rules. Labels coarser than the atlas (`B cell`, `monocyte`) become `Unknown` (unlabelled for scANVI) but keep a lineage `parent` so label transfer can still be scored at their resolution.
* Every distinct raw value → mapped value, with the rule used, is written to `docs/mapping_decisions.md`.

## 2. QC (`qc.py`)
Thresholds are computed per study, because chemistries and author pre-filtering differ:
* library size and detected genes: median ± 5 MAD on the log scale, floored at 300 UMIs / 150 genes;
* mitochondrial fraction: median + 3 MAD, capped at 20%;
* doublets: Scrublet per sample (`scanpy.pp.scrublet`, `batch_key=sample_id`);
* ambient RNA: SoupX and CellBender need empty droplets, which Census does not ship. A SoupX-style estimate is computed from filtered data: for marker sets restricted to one population (haemoglobin, platelet, monocyte genes), rho = marker fraction in cells that should not express them ÷ marker fraction in the pooled sample profile. The top 10% of non-source cells by marker fraction are trimmed first, because residual doublets otherwise dominate the estimate (simulation: correlation with true contamination 0.98 trimmed vs 0.44 untrimmed). Samples with rho ≥ 0.10 and ≥ 2× the study median are flagged and, by default, removed;
* samples with fewer than N cells after QC are removed.
Removals are tracked sequentially (each cell counted once, at the first filter it fails), so the per-study waterfall adds up exactly.

## Cohort assembly (`merge.py`)
* **One sample per donor** (earliest sampling day). Longitudinal samples from one donor are not independent, and every test here uses the donor as the unit.
* Optional cap on cells per sample: bounds memory and stops large samples dominating the latent space. Donor-level statistics are unaffected.
* HVGs: Seurat v3 on raw counts, batch-aware by study, **training studies only**.

## 3. Integration benchmark (`integrate.py`, `benchmark.py`)
* Methods: unintegrated PCA (baseline), Harmony, Seurat v5 RPCA, scVI, scANVI.
* **Batch key = study, not sample.** Severity is a donor-level variable, so correcting sample-level variation would remove part of the signal under study.
* scVI/scANVI use the scArches-compatible architecture (layer norm, no batch norm, encoded covariates, 2 layers), so the benchmarked scANVI model *is* the reference model.
* scib-metrics on cells with known labels (stratified subsample): isolated labels, KMeans NMI/ARI, silhouette, cLISI; BRAS, iLISI, kBET, graph connectivity, PCR comparison. Total = 0.6 × bio + 0.4 × batch on min-max-scaled metrics (scIB convention).
* The selection is automatic (`selection.json`). scANVI sees labels, so its bio-conservation is optimistic. The label-free ranking is reported alongside, and `benchmark.selection_pool: label_free` switches the choice.

## 4. Reference model and mapping (`reference.py`)
* Held-out studies are mapped with scArches surgery (`SCANVI.load_query_data`: only the new batch weights train; `weight_decay=0`). **Author labels are hidden from the model** during mapping.
* Metrics against harmonised author labels: accuracy, balanced accuracy, macro/weighted F1, per-class report, confusion matrix, per-study results; parent-level accuracy for coarse author labels; calibration curve and expected calibration error; a kNN-on-latent baseline.
* The packaged model ships with `var_names.npz`, `gene_symbols.csv` and a model card with the validation numbers. `atlas map` projects any count matrix; `workflow/scripts/publish_model.py` pushes to the Hugging Face Hub or builds a Zenodo bundle.

## 5. Biology (`annotate.py`, `da.py`, `edger_pseudobulk.R`, `programs.py`, `ccc.py`)
* Final labels: training = author label, or scANVI prediction where the author label is missing/coarse. Held-out = the reference-mapped label, which is what a new user of the atlas gets (`heldout_label_source: author` for a sensitivity analysis).
* **Composition:** cell counts per (donor, cell type), with total cells as library size; edgeR quasi-likelihood GLM `~ 0 + severity_group + study + sex (+ age)`.
* **Differential abundance:** Milo. Neighbourhoods are built and counted with pertpy; testing reproduces `miloR::testNhoods` exactly (edgeR QL, TMM, k-distance-weighted spatial FDR), via Rscript, so there is no rpy2/R ABI coupling. Milo detects state shifts as well as abundance changes: a cell type can have significant neighbourhoods in both directions when severity moves cells into new states (e.g. interferon-high).
* **Pseudobulk DE:** counts summed per (donor, cell type), ≥ 10 cells; `filterByExpr`, TMM, `glmQLFit(robust=TRUE)`, same design; contrasts mild−healthy, severe−healthy, severe−mild. **The donor is the unit of replication, never the cell.**
* **Programmes:** cNMF-style NMF per cell type (log-normalised, unit-variance-scaled HVGs, no centring); k = the largest k whose components stay reproducible across random starts (Hungarian-matched cosine ≥ 0.9). Per-donor mean usage is regressed on a severity score (0/1/2) with study as a covariate; BH across programmes.
* **Cell–cell communication:** LIANA rank aggregate (consensus resource) per severity group; interactions specific in severe (rank < 0.05) and not in healthy (rank > 0.2) are "gained", and the reverse "lost". This is group-level and pools donors. It ranks interactions and does not test donor-level differences.

## 6. Replication (`replication.py`)
Rules are fixed in config before held-out results are seen. A finding replicates if the held-out effect has the same sign and P < 0.05 (CCC: same call; Milo: same direction with ≥ half the discovery share of significant neighbourhoods). Untestable findings (cell type absent, too few donors) are reported separately, never counted as failures. For DE, Storey's π1 on held-out p-values and the logFC correlation separate weak-but-real effects from artefacts. Every non-replicating finding is listed in `REPLICATION.md`.

## Validation on simulated data
`atlas.simulate` produces six studies with study-specific metadata vocabularies, label granularity, batch effects, damaged cells, doublets, ambient RNA (one sample at 15%), known composition shifts and DE. It also plants one artefact: a dissociation-stress signature confounded with severity in a single training study. Tests check that harmonisation recovers the true groups and labels, that QC removes damaged cells and the contaminated sample, and that the statistics match reference implementations (BH vs statsmodels, spatial FDR vs miloR, π1). The end-to-end run shows that the planted artefact is called by discovery NMF and then fails replication.
