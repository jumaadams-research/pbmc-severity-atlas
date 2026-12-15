# Simulated PBMC severity atlas (pipeline test): results report

_Run: `simulated_6_studies`. Generated automatically by the Snakemake pipeline (simulated test cohort); every number below is read from pipeline outputs._

## Cohorts

* **Training (discovery):** 16,502 cells, 43 donors, 4 studies (S1_newcastle, S2_berlin, S3_seattle, S4_stanford); donors by group {'mild': 17, 'healthy': 13, 'severe': 13}.
* **Held-out (replication):** 8,165 cells, 21 donors, studies S5_cambridge, S6_seoul; donors by group {'mild': 8, 'healthy': 7, 'severe': 6}.
* Genes: 1,521 shared; 1,000 HVGs chosen on training studies only.

## 1-2. Harmonisation and QC

All metadata mappings: [`mapping_decisions.md`](mapping_decisions.md).

| study        |   input |   final |   pct_removed |
|:-------------|--------:|--------:|--------------:|
| S1_newcastle |    5108 |    4800 |           6   |
| S2_berlin    |    4399 |    4134 |           6   |
| S3_seattle   |    3974 |    3741 |           5.9 |
| S4_stanford  |    4081 |    3827 |           6.2 |
| S5_cambridge |    4982 |    4368 |          12.3 |
| S6_seoul     |    4100 |    3797 |           7.4 |

![QC](figures/qc_waterfall.png)

## 3. Integration benchmark

Selected: **scanvi** (selection pool: all). Ranking (all): scanvi > scvi > harmony > pca. Ranking (label-free): scvi > harmony > pca.

|         |   Bio conservation |   Batch correction |   Total |   total_scaled |
|:--------|-------------------:|-------------------:|--------:|---------------:|
| scanvi  |              0.88  |              0.7   |   0.808 |          0.771 |
| scvi    |              0.777 |              0.703 |   0.748 |          0.548 |
| harmony |              0.748 |              0.775 |   0.759 |          0.469 |
| pca     |              0.698 |              0.288 |   0.534 |          0     |

![benchmark](figures/integration_benchmark.png)

## 4. Reference model and mapping of unseen studies

Label transfer to held-out studies (7,927 cells with author labels): accuracy **0.986**, balanced accuracy 0.986, macro-F1 0.982 (kNN-on-latent baseline: accuracy 0.986, macro-F1 0.980). Expected calibration error 0.041.
Author labels coarser than the atlas (B cell; 238 cells) were assigned to the correct lineage in 99.6% of cells.

![label transfer](figures/label_transfer.png)

![atlas](figures/umap_atlas.png)

## 5. Biology (discovery cohort)

### Composition (edgeR QL on cell counts, donor = unit)

| cell_type   | contrast       |   logFC |    FDR |
|:------------|:---------------|--------:|-------:|
| CD14 Mono   | mild-healthy   |  0.3577 | 0.0085 |
| CD14 Mono   | severe-healthy |  0.8834 | 0      |
| CD8 T       | severe-healthy | -1.1309 | 0      |
| NK          | severe-healthy | -0.9992 | 0.0009 |
| Plasmablast | severe-healthy |  1.9893 | 0.0014 |
| cDC         | severe-healthy | -1.8539 | 0.0078 |
| pDC         | severe-healthy | -1.8295 | 0.0087 |
| CD14 Mono   | severe-mild    |  0.5257 | 0      |
| NK          | severe-mild    | -1.1189 | 0.0002 |
| CD8 T       | severe-mild    | -0.7179 | 0.0015 |
| cDC         | severe-mild    | -1.6215 | 0.0255 |

![composition](figures/composition.png)

### Pseudobulk DE

307 gene x cell-type x contrast hits (FDR<0.05, |logFC|>=0.5). Top severe-vs-healthy genes per cell type:

| cell_type   | top genes                        |
|:------------|:---------------------------------|
| B memory    | IFIT3, IFI6, LY6E, OAS1, IFI27   |
| B naive     | IFIT3, IFI6, LY6E, OAS1, MX1     |
| CD14 Mono   | LY6E, IFIT3, IFI6, VSIG4, CLU    |
| CD16 Mono   | IFI6, IFIT3, VSIG4, LY6E, MCEMP1 |
| CD4 T       | IFIT3, LY6E, IFI6, MX1, OAS1     |
| CD8 T       | LY6E, IFIT3, IFI6, GZMB, OAS1    |
| NK          | LY6E, IFI6, IFIT3, OAS1, GZMB    |
| Treg        | IFI6, IFIT3, LY6E, MX1, HLA-DRB1 |

![DE](figures/de_landscape.png)

### Differential abundance (Milo)

![Milo](figures/milo_da.png)

### Severity-associated programmes (NMF)

| program     |   coef_train |   fdr_train |   coef_heldout |   p_heldout | top_genes                                                                                                                                                           |
|:------------|-------------:|------------:|---------------:|------------:|:--------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| CD14Mono_P1 |       0.0407 |      0      |         0.0423 |      0      | SIMG00017, IFIT1, IFI6, LY6E, IFI27, RSAD2, CLU, VSIG4, SIMG00026, ISG15, MX1, SIMG00236, SIMG01166, RPL38, SIMG00049                                               |
| CD14Mono_P2 |       0.0133 |      0.0027 |         0.0064 |      0      | NKG7, KLRD1, IGHD, SIMG00917, SIMG00988, SIMG00905, HLA-DQA1, SIMG01261, SIMG00594, SIMG00628, SIMG00806, SIMG00607, SIMG00623, SIMG00749, SIMG01189                |
| CD14Mono_P3 |       0.0237 |      0.0046 |         0.0025 |      0      | JUN, HSPA1B, HSPA1A, JUNB, IER2, FOS, DNAJB1, DUSP1, SIMG00404, SIMG00713, LILRA4, GP9, CCR7, SIMG01147, SIMG00377                                                  |
| CD14Mono_P4 |       0.0395 |      0      |         0.041  |      0      | SIMG00639, SIMG00228, SIMG01282, SIMG00768, SIMG00544, SIMG00883, SIMG00361, SIMG00149, SIMG00620, SIMG00958, SIMG00118, SIMG01223, SIMG00052, SIMG00291, SIMG00649 |
| CD14Mono_P5 |       0.0379 |      0      |         0.0532 |      0      | SIMG00339, GZMK, CD3D, SIMG00357, AIM2, CD1C, SIMG00474, SIMG00056, SIMG00892, SIMG00247, SIMG00978, SIMG01195, SIMG00881, SIMG00272, SIMG00653                     |
| CD14Mono_P6 |      -0.1543 |      0      |        -0.1804 |      0      | SIMG01041, HLA-DQA1, HLA-DRB1, HLA-DRA, NKG7, DUSP1, IER2, FOS, JUN, JUNB, HSPA1A, DNAJB1, HSPA1B, SIMG00017, KLRD1                                                 |
| CD4T_P5     |       0.1166 |      0.0003 |         0.0515 |      0      | JUN, JUNB, IER2, HSPA1A, DNAJB1, HSPA1B, FOS, DUSP1, SIMG00010, SIMG00754, SIMG00658, XBP1, SIMG00063, GP9, SIMG00651                                               |
| CD4T_P6     |      -0.0896 |      0.0013 |        -0.0089 |      0.4235 | SIMG00754, SIMG00010, SIMG00658, FCER1A, SIMG00713, IL3RA, SIMG00989, SIMG00925, TCF4, CLEC10A, SIMG00448, IRF7, GNLY, SIMG01147, SIMG00651                         |
| CD8T_P3     |      -0.0298 |      0.0012 |        -0.0051 |      0.0081 | CLEC10A, SIMG00713, IL3RA, SIMG01125, SIMG00754, HBA1, SIMG00119, CCR7, SIMG00658, SIMG00180, SIMG00926, SIMG00157, SIMG01092, SIMG00172, SIMG00448                 |
| CD8T_P6     |       0.1219 |      0.0002 |         0.0457 |      0      | FOS, JUN, DUSP1, IER2, JUNB, DNAJB1, HSPA1A, HSPA1B, GP9, XBP1, TOP2A, SIMG00172, CD69, SIMG00754, HBA1                                                             |
| NK_P2       |       0.0499 |      0.0024 |         0.0103 |      0      | DUSP1, HSPA1A, FOS, HSPA1B, DNAJB1, JUN, IER2, JUNB, SIMG00208, SIMG00754, SIMG01202, CD69, SIMG00609, SIMG00374, SIMG00658                                         |
| NK_P5       |      -0.021  |      0.0119 |        -0.0096 |      0.0725 | CD27, CD79A, TCL1A, CD8B, CD8A, CCL5, CD3E, AIM2, SIMG01110, LTB, S100A9, IRF7, HLA-DRA, MS4A1, CD79B                                                               |
| NK_P6       |      -0.0867 |      0      |        -0.047  |      0      | IL3RA, LILRA4, SIMG00754, IRF7, SIMG00658, TCF4, SIMG01179, IKZF2, SIMG00208, SIMG00921, MS4A7, SIMG01142, SIMG01150, SIMG00926, SIMG00743                          |
| NK_P7       |       0.0512 |      0      |         0.0333 |      0      | AIF1, SIMG01129, LST1, SIMG00139, SIMG00164, SIMG01159, SIMG00674, IKZF2, SIMG00241, SIMG00635, CDKN1C, SIMG00855, SIMG00492, SIMG00560, SIMG00921                  |
| Bnaive_P2   |       0.0108 |      0.0058 |         0.0005 |      0.0005 | JUNB, DNAJB1, FOS, HSPA1B, IER2, HSPA1A, JUN, DUSP1, TNFRSF17, SIMG00552, SIMG00249, SIMG01135, SIMG00210, MX1, SIMG01033                                           |
| Bnaive_P5   |      -0.0234 |      0      |        -0.0076 |      0.0715 | SIMG00853, MZB1, SIMG00285, KLRF1, IKZF2, SIMG00690, SIMG00053, GNLY, DDX3Y, AIF1, SIMG00925, SIMG00100, CD27, FOXP3, SIMG00041                                     |
| Bnaive_P6   |      -0.0312 |      0.0417 |        -0.0173 |      0.1659 | SIMG00853, JUN, HSPA1A, HSPA1B, JUNB, IER2, DNAJB1, FOS, DUSP1, SIMG00652, HBB, JCHAIN, SIMG00519, SIMG01118, SIMG00811                                             |
| Bnaive_P7   |       0.0517 |      0.0001 |         0.0263 |      0.0015 | SIMG00041, SIMG00065, SIMG00697, DDX3Y, SIMG00628, SIMG01080, GNLY, IL2RA, SIMG01277, SIMG00015, CD27, SIMG00519, MZB1, SIMG01245, SIMG00603                        |

![programmes](figures/programs.png)

## 6. Replication in held-out studies

| type              |   replicated |   attenuated |   not replicated |   not testable |   replication_rate |
|:------------------|-------------:|-------------:|-----------------:|---------------:|-------------------:|
| CCC               |           88 |            0 |              280 |              0 |              0.239 |
| DA neighbourhoods |           18 |            0 |                8 |              3 |              0.692 |
| DE gene           |          255 |            0 |               21 |             31 |              0.924 |
| composition       |            6 |            0 |                4 |              1 |              0.6   |
| programme         |           10 |            4 |                4 |              0 |              0.556 |

Full detail and every non-replicating finding: [`results/replication/REPLICATION.md`](replication/REPLICATION.md).

![replication](figures/replication.png)

