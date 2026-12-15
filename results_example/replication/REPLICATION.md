# Replication in held-out cohorts

Held-out studies: S5_cambridge, S6_seoul (21 donors: {'mild': 8, 'healthy': 7, 'severe': 6}). These studies were never used for training the reference, choosing HVGs, or any discovery test.

Rules were fixed before replication: same direction and held-out P < 0.05 (CCC: identical gained/lost call; DA: same direction with at least half the discovery share of significant neighbourhoods). Findings that pass but whose held-out effect is below 25% of the discovery effect are reported as **attenuated**.

## Summary

| type              |   replicated |   attenuated |   not replicated |   not testable |   replication_rate |
|:------------------|-------------:|-------------:|-----------------:|---------------:|-------------------:|
| CCC               |           88 |            0 |              280 |              0 |              0.239 |
| DA neighbourhoods |           18 |            0 |                8 |              3 |              0.692 |
| DE gene           |          255 |            0 |               21 |             31 |              0.924 |
| composition       |            6 |            0 |                4 |              1 |              0.6   |
| programme         |           10 |            4 |                4 |              0 |              0.556 |

## Differential expression by cell type

pi1 = Storey's estimate of the share of discovery hits that carry signal in the held-out p-values (robust to the held-out cohort's lower power).

| cell_type   | contrast       |   n_discovery |   n_testable |   n_replicated |   n_attenuated |   replication_rate |   sign_concordance |     pi1 |   logfc_r |
|:------------|:---------------|--------------:|-------------:|---------------:|---------------:|-------------------:|-------------------:|--------:|----------:|
| B memory    | mild-healthy   |             9 |            9 |              9 |              0 |              1     |              1     | nan     |    -0.127 |
| B memory    | severe-healthy |            11 |           11 |             10 |              0 |              0.909 |              1     |   1     |     0.88  |
| B memory    | severe-mild    |             2 |            2 |              1 |              0 |              0.5   |              1     | nan     |   nan     |
| B naive     | mild-healthy   |            10 |           10 |              8 |              0 |              0.8   |              1     |   0.8   |     0.879 |
| B naive     | severe-healthy |             9 |            9 |              9 |              0 |              1     |              1     | nan     |     0.569 |
| B naive     | severe-mild    |             4 |            4 |              3 |              0 |              0.75  |              1     | nan     |   nan     |
| CD14 Mono   | mild-healthy   |            10 |           10 |             10 |              0 |              1     |              1     |   1     |     0.268 |
| CD14 Mono   | severe-healthy |            27 |           27 |             23 |              0 |              0.852 |              1     |   1     |     0.973 |
| CD14 Mono   | severe-mild    |            23 |           23 |             23 |              0 |              1     |              1     |   1     |     0.997 |
| CD16 Mono   | mild-healthy   |            11 |           11 |             10 |              0 |              0.909 |              0.909 |   0.818 |     0.866 |
| CD16 Mono   | severe-healthy |            23 |           23 |             22 |              0 |              0.957 |              0.957 |   0.913 |     0.991 |
| CD16 Mono   | severe-mild    |            22 |           21 |             21 |              0 |              1     |              1     |   1     |     0.992 |
| CD4 T       | mild-healthy   |            10 |           10 |             10 |              0 |              1     |              1     |   1     |    -0.148 |
| CD4 T       | severe-healthy |            13 |           13 |             12 |              0 |              0.923 |              1     |   1     |     0.993 |
| CD4 T       | severe-mild    |             8 |            8 |              8 |              0 |              1     |              1     | nan     |     0.26  |
| CD8 T       | mild-healthy   |             9 |            9 |              9 |              0 |              1     |              1     | nan     |     0.089 |
| CD8 T       | severe-healthy |            15 |           14 |             13 |              0 |              0.929 |              0.929 |   1     |     0.897 |
| CD8 T       | severe-mild    |             9 |            8 |              7 |              0 |              0.875 |              1     | nan     |     0.965 |
| NK          | mild-healthy   |            10 |           10 |              9 |              0 |              0.9   |              1     |   1     |     0.899 |
| NK          | severe-healthy |            14 |           14 |             13 |              0 |              0.929 |              0.929 |   1     |     0.867 |
| NK          | severe-mild    |             8 |            8 |              8 |              0 |              1     |              1     | nan     |     0.895 |
| Plasmablast | severe-mild    |             7 |            7 |              6 |              0 |              0.857 |              1     | nan     |     0.753 |
| Platelet    | severe-mild    |            17 |            0 |              0 |              0 |            nan     |            nan     | nan     |   nan     |
| Treg        | mild-healthy   |             9 |            7 |              4 |              0 |              0.571 |              0.714 | nan     |    -0.25  |
| Treg        | severe-healthy |             9 |            8 |              7 |              0 |              0.875 |              1     | nan     |     0.698 |
| cDC         | mild-healthy   |             8 |            0 |              0 |              0 |            nan     |            nan     | nan     |   nan     |

## Findings that did not replicate, or replicated only attenuated

| type              | finding                                                             | contrast         |   effect_disc |   stat_disc |   effect_rep |    p_rep | status         |
|:------------------|:--------------------------------------------------------------------|:-----------------|--------------:|------------:|-------------:|---------:|:---------------|
| composition       | CD14 Mono abundance                                                 | mild-healthy     |        0.3577 |      0.0085 |       0.2921 |   0.0747 | not replicated |
| composition       | Plasmablast abundance                                               | severe-healthy   |        1.9893 |      0.0014 |       1.2242 |   0.0607 | not replicated |
| composition       | cDC abundance                                                       | severe-healthy   |       -1.8539 |      0.0078 |      -1.3807 |   0.0876 | not replicated |
| composition       | cDC abundance                                                       | severe-mild      |       -1.6215 |      0.0255 |      -1.1424 |   0.122  | not replicated |
| DA neighbourhoods | B naive states                                                      | mild-healthy     |        1.5569 |      0.4805 |      -0.1547 |   0.381  | not replicated |
| DA neighbourhoods | B memory states                                                     | severe-healthy   |       -2.2187 |      0.5472 |       1.6291 |   0.25   | not replicated |
| DA neighbourhoods | B naive states                                                      | severe-healthy   |        0.9594 |      0.4545 |      -2.0771 |   0.2619 | not replicated |
| DA neighbourhoods | CD4 T states                                                        | severe-healthy   |       -0.5381 |      0.4219 |       0.3698 |   0.4044 | not replicated |
| DA neighbourhoods | Platelet states                                                     | severe-healthy   |       -1.2095 |      0.4348 |       1.7062 |   0.1429 | not replicated |
| DA neighbourhoods | Treg states                                                         | severe-healthy   |       -3.4475 |      0.6957 |       1.082  |   0.3571 | not replicated |
| DA neighbourhoods | cDC states                                                          | severe-healthy   |       -1.0559 |      0.5    |       1.7655 |   0.4444 | not replicated |
| DA neighbourhoods | Plasmablast states                                                  | severe-mild      |        0.582  |      0.3824 |       0.3    |   0.0909 | not replicated |
| programme         | CD14Mono_P3 [JUN, HSPA1B, HSPA1A, JUNB, IER2, FOS]                  | severity trend   |        0.0237 |      0.0046 |       0.0025 |   0      | attenuated     |
| programme         | CD4T_P6 [SIMG00754, SIMG00010, SIMG00658, FCER1A, SIMG00713, IL3RA] | severity trend   |       -0.0896 |      0.0013 |      -0.0089 |   0.4235 | not replicated |
| programme         | CD8T_P3 [CLEC10A, SIMG00713, IL3RA, SIMG01125, SIMG00754, HBA1]     | severity trend   |       -0.0298 |      0.0012 |      -0.0051 |   0.0081 | attenuated     |
| programme         | NK_P2 [DUSP1, HSPA1A, FOS, HSPA1B, DNAJB1, JUN]                     | severity trend   |        0.0499 |      0.0024 |       0.0103 |   0      | attenuated     |
| programme         | NK_P5 [CD27, CD79A, TCL1A, CD8B, CD8A, CCL5]                        | severity trend   |       -0.021  |      0.0119 |      -0.0096 |   0.0725 | not replicated |
| programme         | Bnaive_P2 [JUNB, DNAJB1, FOS, HSPA1B, IER2, HSPA1A]                 | severity trend   |        0.0108 |      0.0058 |       0.0005 |   0.0005 | attenuated     |
| programme         | Bnaive_P5 [SIMG00853, MZB1, SIMG00285, KLRF1, IKZF2, SIMG00690]     | severity trend   |       -0.0234 |      0      |      -0.0076 |   0.0715 | not replicated |
| programme         | Bnaive_P6 [SIMG00853, JUN, HSPA1A, HSPA1B, JUNB, IER2]              | severity trend   |       -0.0312 |      0.0417 |      -0.0173 |   0.1659 | not replicated |
| CCC               | B memory->NK CCL2-CCR2                                              | gained_in_severe |        0.0467 |      0.2054 |     nan      | nan      | not replicated |
| CCC               | B memory->Plasmablast HLA-DRB5-LAG3                                 | gained_in_severe |        0.0021 |      0.369  |     nan      | nan      | not replicated |
| CCC               | B naive->B memory APP-CD74                                          | gained_in_severe |        0.0344 |      0.369  |     nan      | nan      | not replicated |
| CCC               | B naive->B memory TNF-TNFRSF1B                                      | gained_in_severe |        0.0053 |    nan      |     nan      | nan      | not replicated |
| CCC               | B naive->B naive APP-CD74                                           | gained_in_severe |        0.0279 |      0.2249 |     nan      | nan      | not replicated |
| CCC               | B naive->CD16 Mono TNF-TNFRSF1B                                     | gained_in_severe |        0.0033 |    nan      |     nan      | nan      | not replicated |
| CCC               | B naive->Plasmablast HLA-DRB5-LAG3                                  | gained_in_severe |        0.0021 |      0.2441 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->CD4 T CD40LG-CD40                                        | gained_in_severe |        0.0462 |      0.2629 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->CD8 T ANXA1-FPR1                                         | gained_in_severe |        0.025  |      0.2295 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->CD8 T APP-CD74                                           | gained_in_severe |        0.0056 |      0.3028 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->Plasmablast HLA-DRB5-LAG3                                | gained_in_severe |        0.0021 |      0.3543 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->B memory APP-CD74                                        | gained_in_severe |        0.0358 |      0.2629 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->B memory IL10-CD27                                       | gained_in_severe |        0.0004 |    nan      |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->B memory TNF-TNFRSF1B                                    | gained_in_severe |        0.0179 |    nan      |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->CD16 Mono TNF-TNFRSF1B                                   | gained_in_severe |        0.0079 |    nan      |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->CD4 T CD28-CD80                                          | gained_in_severe |        0.0466 |    nan      |     nan      | nan      | not replicated |
| CCC               | CD4 T->B memory APP-CD74                                            | gained_in_severe |        0.0223 |      0.369  |     nan      | nan      | not replicated |
| CCC               | CD4 T->B memory TNF-TNFRSF1B                                        | gained_in_severe |        0.0147 |    nan      |     nan      | nan      | not replicated |
| CCC               | CD4 T->B naive APP-CD74                                             | gained_in_severe |        0.0165 |      0.2207 |     nan      | nan      | not replicated |
| CCC               | CD4 T->CD16 Mono CD80-CD28                                          | gained_in_severe |        0.0466 |    nan      |     nan      | nan      | not replicated |
| CCC               | CD4 T->CD16 Mono TNF-TNFRSF1B                                       | gained_in_severe |        0.0071 |    nan      |     nan      | nan      | not replicated |
| CCC               | CD4 T->CD8 T APP-CD74                                               | gained_in_severe |        0.0353 |      1      |     nan      | nan      | not replicated |
| CCC               | CD4 T->Treg CD274-CD80                                              | gained_in_severe |        0.0389 |      0.2346 |     nan      | nan      | not replicated |
| CCC               | CD8 T->B memory APP-CD74                                            | gained_in_severe |        0.0367 |      0.9145 |     nan      | nan      | not replicated |
| CCC               | CD8 T->B memory IL10-CD27                                           | gained_in_severe |        0.0003 |    nan      |     nan      | nan      | not replicated |
| CCC               | CD8 T->B memory SELPLG-ITGB2                                        | gained_in_severe |        0.0065 |    nan      |     nan      | nan      | not replicated |
| CCC               | CD8 T->B memory TNF-TNFRSF1B                                        | gained_in_severe |        0.0295 |    nan      |     nan      | nan      | not replicated |
| CCC               | CD8 T->B naive ANXA1-FPR1                                           | gained_in_severe |        0.0139 |      0.4103 |     nan      | nan      | not replicated |
| CCC               | CD8 T->CD16 Mono ANXA1-FPR1                                         | gained_in_severe |        0.0466 |      0.3611 |     nan      | nan      | not replicated |
| CCC               | CD8 T->CD16 Mono TNF-TNFRSF1B                                       | gained_in_severe |        0.011  |    nan      |     nan      | nan      | not replicated |
| CCC               | CD8 T->CD8 T HLA-DRB5-LAG3                                          | gained_in_severe |        0.0021 |      0.5857 |     nan      | nan      | not replicated |
| CCC               | CD8 T->NK HLA-DRB5-LAG3                                             | gained_in_severe |        0.0022 |      0.2547 |     nan      | nan      | not replicated |
| CCC               | CD8 T->Plasmablast HLA-DRB5-LAG3                                    | gained_in_severe |        0.0021 |      0.2716 |     nan      | nan      | not replicated |
| CCC               | CD8 T->Platelet APP-CD74                                            | gained_in_severe |        0.0492 |      0.3815 |     nan      | nan      | not replicated |
| CCC               | CD8 T->Treg APP-CD74                                                | gained_in_severe |        0.041  |      0.3626 |     nan      | nan      | not replicated |
| CCC               | NK->B memory IL10-CD27                                              | gained_in_severe |        0.0004 |    nan      |     nan      | nan      | not replicated |
| CCC               | NK->CD4 T ANXA1-FPR1                                                | gained_in_severe |        0.0169 |      0.4866 |     nan      | nan      | not replicated |
| CCC               | NK->CD8 T ANXA1-FPR1                                                | gained_in_severe |        0.0098 |      0.2547 |     nan      | nan      | not replicated |
| CCC               | NK->CD8 T APP-CD74                                                  | gained_in_severe |        0.0066 |      0.2963 |     nan      | nan      | not replicated |
| CCC               | NK->CD8 T HLA-DRB5-LAG3                                             | gained_in_severe |        0.0021 |      0.5328 |     nan      | nan      | not replicated |
| CCC               | NK->NK APP-CD74                                                     | gained_in_severe |        0.0334 |      1      |     nan      | nan      | not replicated |
| CCC               | NK->NK HLA-DRB5-LAG3                                                | gained_in_severe |        0.0024 |      0.2873 |     nan      | nan      | not replicated |
| CCC               | NK->Plasmablast APP-CD74                                            | gained_in_severe |        0.0389 |      0.7958 |     nan      | nan      | not replicated |
| CCC               | NK->Plasmablast HLA-DRB5-LAG3                                       | gained_in_severe |        0.0021 |      0.2873 |     nan      | nan      | not replicated |
| CCC               | Plasmablast->CD8 T ANXA1-FPR1                                       | gained_in_severe |        0.0466 |      0.2547 |     nan      | nan      | not replicated |
| CCC               | Plasmablast->Plasmablast HLA-DPA1-LAG3                              | gained_in_severe |        0.0351 |      1      |     nan      | nan      | not replicated |
| CCC               | Plasmablast->Plasmablast HLA-DRB5-LAG3                              | gained_in_severe |        0.0021 |      0.4103 |     nan      | nan      | not replicated |
| CCC               | Platelet->B memory APP-CD74                                         | gained_in_severe |        0.0171 |      0.369  |     nan      | nan      | not replicated |
| CCC               | Platelet->B memory TNF-TNFRSF1B                                     | gained_in_severe |        0.0055 |    nan      |     nan      | nan      | not replicated |
| CCC               | Platelet->B naive APP-CD74                                          | gained_in_severe |        0.0129 |      0.2916 |     nan      | nan      | not replicated |
| CCC               | Platelet->CD16 Mono TNF-TNFRSF1B                                    | gained_in_severe |        0.0034 |    nan      |     nan      | nan      | not replicated |
| CCC               | Platelet->CD4 T APP-CD74                                            | gained_in_severe |        0.0293 |      0.2295 |     nan      | nan      | not replicated |
| CCC               | Platelet->CD8 T APP-CD74                                            | gained_in_severe |        0.0292 |      0.7321 |     nan      | nan      | not replicated |
| CCC               | Platelet->CD8 T HLA-DPA1-LAG3                                       | gained_in_severe |        0.0142 |      1      |     nan      | nan      | not replicated |
| CCC               | Platelet->CD8 T HLA-DRB5-LAG3                                       | gained_in_severe |        0.0096 |      1      |     nan      | nan      | not replicated |
| CCC               | Platelet->NK HLA-DPA1-LAG3                                          | gained_in_severe |        0.0389 |      1      |     nan      | nan      | not replicated |
| CCC               | Platelet->NK HLA-DRB5-LAG3                                          | gained_in_severe |        0.0164 |      1      |     nan      | nan      | not replicated |
| CCC               | Platelet->Plasmablast HLA-DPA1-LAG3                                 | gained_in_severe |        0.0073 |      1      |     nan      | nan      | not replicated |
| CCC               | Platelet->Plasmablast HLA-DRB5-LAG3                                 | gained_in_severe |        0.005  |      1      |     nan      | nan      | not replicated |
| CCC               | Treg->B memory SELPLG-ITGB2                                         | gained_in_severe |        0.0051 |    nan      |     nan      | nan      | not replicated |
| CCC               | Treg->B memory SELPLG-SELL                                          | gained_in_severe |        0.0249 |    nan      |     nan      | nan      | not replicated |
| CCC               | Treg->B memory TNF-TNFRSF1B                                         | gained_in_severe |        0.0466 |    nan      |     nan      | nan      | not replicated |
| CCC               | Treg->CD14 Mono CD40LG-CD40                                         | gained_in_severe |        0.0107 |      0.2295 |     nan      | nan      | not replicated |
| CCC               | Treg->CD16 Mono TNF-TNFRSF1B                                        | gained_in_severe |        0.0389 |    nan      |     nan      | nan      | not replicated |
| CCC               | Treg->CD8 T APP-CD74                                                | gained_in_severe |        0.0112 |      0.2158 |     nan      | nan      | not replicated |
| CCC               | Treg->CD8 T HLA-DRB5-LAG3                                           | gained_in_severe |        0.0021 |      0.4616 |     nan      | nan      | not replicated |
| CCC               | Treg->CD8 T SELPLG-SELL                                             | gained_in_severe |        0.0173 |    nan      |     nan      | nan      | not replicated |
| CCC               | Treg->NK HLA-DRB5-LAG3                                              | gained_in_severe |        0.0021 |      0.3232 |     nan      | nan      | not replicated |
| CCC               | Treg->Plasmablast HLA-DRB5-LAG3                                     | gained_in_severe |        0.0021 |      0.2873 |     nan      | nan      | not replicated |
| CCC               | cDC->NK APP-CD74                                                    | gained_in_severe |        0.0466 |      1      |     nan      | nan      | not replicated |
| CCC               | cDC->Plasmablast APP-CD74                                           | gained_in_severe |        0.0466 |      0.6439 |     nan      | nan      | not replicated |
| CCC               | B memory->B memory CD274-PDCD1                                      | lost_in_severe   |        0.2847 |      0.03   |     nan      | nan      | not replicated |
| CCC               | B memory->B memory SELPLG-ITGB2                                     | lost_in_severe   |      nan      |      0.0094 |     nan      | nan      | not replicated |
| CCC               | B memory->CD14 Mono RPS19-C5AR1                                     | lost_in_severe   |        0.8173 |      0.0262 |     nan      | nan      | not replicated |
| CCC               | B memory->CD16 Mono HLA-DRB5-LAG3                                   | lost_in_severe   |        0.3455 |      0.0126 |     nan      | nan      | not replicated |
| CCC               | B memory->NK ANXA1-FPR1                                             | lost_in_severe   |        0.2082 |      0.0177 |     nan      | nan      | not replicated |
| CCC               | B memory->Plasmablast CCL2-CCR2                                     | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | B memory->Platelet HLA-DRA-CD4                                      | lost_in_severe   |        0.4496 |      0.0412 |     nan      | nan      | not replicated |
| CCC               | B memory->Platelet HLA-DRB1-CD4                                     | lost_in_severe   |        0.4496 |      0.0412 |     nan      | nan      | not replicated |
| CCC               | B memory->cDC ANXA1-FPR1                                            | lost_in_severe   |        0.2275 |      0.0028 |     nan      | nan      | not replicated |
| CCC               | B memory->pDC ANXA1-FPR1                                            | lost_in_severe   |      nan      |      0.0486 |     nan      | nan      | not replicated |
| CCC               | B memory->pDC HLA-DPA1-LAG3                                         | lost_in_severe   |      nan      |      0.0043 |     nan      | nan      | not replicated |
| CCC               | B memory->pDC HLA-DPB1-LAG3                                         | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | B memory->pDC HLA-DQB1-LAG3                                         | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | B memory->pDC HLA-DRA-LAG3                                          | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | B memory->pDC HLA-DRB1-LAG3                                         | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | B memory->pDC SELPLG-SELL                                           | lost_in_severe   |      nan      |      0.0249 |     nan      | nan      | not replicated |
| CCC               | B naive->B naive CD28-CD80                                          | lost_in_severe   |      nan      |      0.0126 |     nan      | nan      | not replicated |
| CCC               | B naive->B naive CD80-CD28                                          | lost_in_severe   |      nan      |      0.0126 |     nan      | nan      | not replicated |
| CCC               | B naive->B naive SELPLG-SELL                                        | lost_in_severe   |        0.2149 |      0.0138 |     nan      | nan      | not replicated |
| CCC               | B naive->CD14 Mono CD28-CD86                                        | lost_in_severe   |      nan      |      0.03   |     nan      | nan      | not replicated |
| CCC               | B naive->CD16 Mono APP-CD74                                         | lost_in_severe   |        1      |      0.0354 |     nan      | nan      | not replicated |
| CCC               | B naive->CD16 Mono CD28-CD86                                        | lost_in_severe   |      nan      |      0.0157 |     nan      | nan      | not replicated |
| CCC               | B naive->CD16 Mono HLA-DRB5-LAG3                                    | lost_in_severe   |        0.2573 |      0.004  |     nan      | nan      | not replicated |
| CCC               | B naive->CD4 T CD28-CD80                                            | lost_in_severe   |      nan      |      0.0162 |     nan      | nan      | not replicated |
| CCC               | B naive->CD4 T CD28-CD86                                            | lost_in_severe   |      nan      |      0.03   |     nan      | nan      | not replicated |
| CCC               | B naive->CD8 T TNF-TNFRSF1B                                         | lost_in_severe   |      nan      |      0.0018 |     nan      | nan      | not replicated |
| CCC               | B naive->NK CD28-CD86                                               | lost_in_severe   |      nan      |      0.0486 |     nan      | nan      | not replicated |
| CCC               | B naive->NK TNF-TNFRSF1B                                            | lost_in_severe   |      nan      |      0.0026 |     nan      | nan      | not replicated |
| CCC               | B naive->Plasmablast ANXA1-FPR1                                     | lost_in_severe   |        0.4231 |      0.0374 |     nan      | nan      | not replicated |
| CCC               | B naive->Plasmablast TNF-TNFRSF1B                                   | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | B naive->Platelet HLA-DRA-CD4                                       | lost_in_severe   |        0.4496 |      0.0412 |     nan      | nan      | not replicated |
| CCC               | B naive->Platelet HLA-DRB1-CD4                                      | lost_in_severe   |        0.4496 |      0.0412 |     nan      | nan      | not replicated |
| CCC               | B naive->Treg CD28-CD86                                             | lost_in_severe   |      nan      |      0.0374 |     nan      | nan      | not replicated |
| CCC               | B naive->Treg CD80-CD28                                             | lost_in_severe   |      nan      |      0.0102 |     nan      | nan      | not replicated |
| CCC               | B naive->Treg CXCL10-CXCR3                                          | lost_in_severe   |        0.2913 |      0.0128 |     nan      | nan      | not replicated |
| CCC               | B naive->Treg TNF-TNFRSF1B                                          | lost_in_severe   |      nan      |      0.0017 |     nan      | nan      | not replicated |
| CCC               | B naive->cDC ANXA1-FPR1                                             | lost_in_severe   |        0.3736 |      0.0486 |     nan      | nan      | not replicated |
| CCC               | B naive->pDC HLA-DPA1-LAG3                                          | lost_in_severe   |      nan      |      0.0055 |     nan      | nan      | not replicated |
| CCC               | B naive->pDC HLA-DPB1-LAG3                                          | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | B naive->pDC HLA-DQB1-LAG3                                          | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | B naive->pDC HLA-DRA-LAG3                                           | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | B naive->pDC HLA-DRB1-LAG3                                          | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | B naive->pDC SELPLG-SELL                                            | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | B naive->pDC TNF-TNFRSF1A                                           | lost_in_severe   |      nan      |      0.0032 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->B memory HLA-DRB1-LAG3                                   | lost_in_severe   |        0.2475 |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->B memory IL10-CD27                                       | lost_in_severe   |      nan      |      0.0001 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->B memory S100A8-CD69                                     | lost_in_severe   |      nan      |      0.0007 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->B naive CD86-CD28                                        | lost_in_severe   |      nan      |      0.03   |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->B naive HLA-DPB1-LAG3                                    | lost_in_severe   |        0.2832 |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->B naive HLA-DQB1-LAG3                                    | lost_in_severe   |        0.3274 |      0.0017 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->B naive RPS19-C5AR1                                      | lost_in_severe   |        0.5767 |      0.0383 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->B naive SELPLG-SELL                                      | lost_in_severe   |        0.3039 |      0.0318 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->CD14 Mono CD274-CD80                                     | lost_in_severe   |        0.234  |      0.0482 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->CD14 Mono HLA-DPB1-LAG3                                  | lost_in_severe   |        0.2317 |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->CD16 Mono HLA-DRB5-LAG3                                  | lost_in_severe   |        0.4845 |      0.0104 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->Plasmablast CCL2-CCR2                                    | lost_in_severe   |      nan      |      0.0017 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->Plasmablast CD274-CD80                                   | lost_in_severe   |        0.2197 |      0.0133 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->Platelet HLA-DPA1-LAG3                                   | lost_in_severe   |        0.3822 |      0.0113 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->Platelet HLA-DRA-CD4                                     | lost_in_severe   |        1      |      0.0412 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->Platelet HLA-DRB1-CD4                                    | lost_in_severe   |        1      |      0.0412 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->Platelet RPS19-C5AR1                                     | lost_in_severe   |        0.2232 |      0.0156 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->Treg CXCL10-CXCR3                                        | lost_in_severe   |        0.4508 |      0.0374 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->cDC CD274-PDCD1                                          | lost_in_severe   |        0.4508 |      0.03   |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->cDC S100A8-CD69                                          | lost_in_severe   |      nan      |      0.0005 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->pDC APP-CD74                                             | lost_in_severe   |      nan      |      0.0437 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->pDC CD14-ITGB2                                           | lost_in_severe   |      nan      |      0.001  |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->pDC HLA-DPA1-LAG3                                        | lost_in_severe   |      nan      |      0.0052 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->pDC HLA-DPB1-LAG3                                        | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->pDC HLA-DQB1-LAG3                                        | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->pDC HLA-DRA-LAG3                                         | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->pDC HLA-DRB1-LAG3                                        | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->pDC S100A8-CD69                                          | lost_in_severe   |      nan      |      0.0009 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->pDC S100A8-ITGB2                                         | lost_in_severe   |      nan      |      0.0011 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->pDC S100A9-ITGB2                                         | lost_in_severe   |      nan      |      0.001  |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->pDC SELPLG-SELL                                          | lost_in_severe   |      nan      |      0.0054 |     nan      | nan      | not replicated |
| CCC               | CD14 Mono->pDC VCAN-SELL                                            | lost_in_severe   |      nan      |      0.0005 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->B memory RPS19-C5AR1                                     | lost_in_severe   |        0.3455 |      0.0291 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->B naive CD86-CD28                                        | lost_in_severe   |      nan      |      0.0157 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->B naive HLA-DPB1-LAG3                                    | lost_in_severe   |        0.2746 |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->B naive HLA-DQB1-LAG3                                    | lost_in_severe   |        0.3786 |      0.0018 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->B naive HLA-DRB1-LAG3                                    | lost_in_severe   |        0.2203 |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->CD14 Mono CD274-PDCD1                                    | lost_in_severe   |        0.234  |      0.0374 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->CD14 Mono HLA-DRA-LAG3                                   | lost_in_severe   |        0.236  |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->CD14 Mono RPS19-C5AR1                                    | lost_in_severe   |        0.6328 |      0.0189 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->CD16 Mono APP-CD74                                       | lost_in_severe   |        1      |      0.0167 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->CD16 Mono RPS19-C5AR1                                    | lost_in_severe   |        1      |      0.0261 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->CD16 Mono SELPLG-SELL                                    | lost_in_severe   |      nan      |      0.0175 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->CD4 T HLA-DQB1-LAG3                                      | lost_in_severe   |        0.2221 |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->CD8 T TNF-TNFRSF1B                                       | lost_in_severe   |      nan      |      0.0223 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->NK TNF-TNFRSF1B                                          | lost_in_severe   |      nan      |      0.0374 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->Plasmablast CCL2-CCR2                                    | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->Plasmablast CD274-CD80                                   | lost_in_severe   |        0.2419 |      0.0374 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->Plasmablast TNF-TNFRSF1B                                 | lost_in_severe   |      nan      |      0.0374 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->Platelet CCL2-CCR2                                       | lost_in_severe   |      nan      |      0.0432 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->Platelet HLA-DRA-CD4                                     | lost_in_severe   |        1      |      0.0412 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->Platelet HLA-DRB1-CD4                                    | lost_in_severe   |        1      |      0.0412 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->Treg CD86-CD28                                           | lost_in_severe   |      nan      |      0.0125 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->Treg TNF-TNFRSF1B                                        | lost_in_severe   |      nan      |      0.0207 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->cDC CD274-PDCD1                                          | lost_in_severe   |        0.3736 |      0.0437 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->pDC HLA-DPA1-LAG3                                        | lost_in_severe   |      nan      |      0.0035 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->pDC HLA-DPB1-LAG3                                        | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->pDC HLA-DQB1-LAG3                                        | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->pDC HLA-DRA-LAG3                                         | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->pDC HLA-DRB1-LAG3                                        | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD16 Mono->pDC SELPLG-SELL                                          | lost_in_severe   |      nan      |      0.0053 |     nan      | nan      | not replicated |
| CCC               | CD4 T->B naive CD80-CD28                                            | lost_in_severe   |      nan      |      0.0162 |     nan      | nan      | not replicated |
| CCC               | CD4 T->B naive CD86-CD28                                            | lost_in_severe   |      nan      |      0.03   |     nan      | nan      | not replicated |
| CCC               | CD4 T->CD16 Mono APP-CD74                                           | lost_in_severe   |        1      |      0.0351 |     nan      | nan      | not replicated |
| CCC               | CD4 T->CD16 Mono SELPLG-SELL                                        | lost_in_severe   |        0.2149 |      0.0475 |     nan      | nan      | not replicated |
| CCC               | CD4 T->CD8 T TNF-TNFRSF1B                                           | lost_in_severe   |      nan      |      0.0108 |     nan      | nan      | not replicated |
| CCC               | CD4 T->NK TNF-TNFRSF1B                                              | lost_in_severe   |      nan      |      0.0144 |     nan      | nan      | not replicated |
| CCC               | CD4 T->Plasmablast TNF-TNFRSF1B                                     | lost_in_severe   |      nan      |      0.0045 |     nan      | nan      | not replicated |
| CCC               | CD4 T->Treg CD80-CD28                                               | lost_in_severe   |      nan      |      0.013  |     nan      | nan      | not replicated |
| CCC               | CD4 T->Treg TNF-TNFRSF1B                                            | lost_in_severe   |      nan      |      0.01   |     nan      | nan      | not replicated |
| CCC               | CD4 T->pDC LTB-CD40                                                 | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | CD4 T->pDC LTB-TNFRSF1A                                             | lost_in_severe   |      nan      |      0.0011 |     nan      | nan      | not replicated |
| CCC               | CD4 T->pDC SELPLG-SELL                                              | lost_in_severe   |      nan      |      0.0136 |     nan      | nan      | not replicated |
| CCC               | CD4 T->pDC TNF-TNFRSF1A                                             | lost_in_severe   |      nan      |      0.03   |     nan      | nan      | not replicated |
| CCC               | CD8 T->B memory CD274-PDCD1                                         | lost_in_severe   |        0.2913 |      0.0118 |     nan      | nan      | not replicated |
| CCC               | CD8 T->CD8 T TNF-TNFRSF1B                                           | lost_in_severe   |      nan      |      0.033  |     nan      | nan      | not replicated |
| CCC               | CD8 T->NK TNF-TNFRSF1B                                              | lost_in_severe   |      nan      |      0.045  |     nan      | nan      | not replicated |
| CCC               | CD8 T->Treg CXCL10-CXCR3                                            | lost_in_severe   |        0.4508 |      0.03   |     nan      | nan      | not replicated |
| CCC               | CD8 T->Treg TNF-TNFRSF1B                                            | lost_in_severe   |      nan      |      0.0374 |     nan      | nan      | not replicated |
| CCC               | CD8 T->pDC CCL5-CXCR3                                               | lost_in_severe   |      nan      |      0.0004 |     nan      | nan      | not replicated |
| CCC               | NK->B memory CD274-PDCD1                                            | lost_in_severe   |        0.3736 |      0.0094 |     nan      | nan      | not replicated |
| CCC               | NK->B naive CD86-CD28                                               | lost_in_severe   |      nan      |      0.0486 |     nan      | nan      | not replicated |
| CCC               | NK->B naive SELPLG-SELL                                             | lost_in_severe   |        0.2711 |      0.0374 |     nan      | nan      | not replicated |
| CCC               | NK->CD16 Mono HLA-DRB5-LAG3                                         | lost_in_severe   |        0.2456 |      0.005  |     nan      | nan      | not replicated |
| CCC               | NK->Plasmablast CCL2-CCR2                                           | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | NK->pDC APP-CD74                                                    | lost_in_severe   |      nan      |      0.0486 |     nan      | nan      | not replicated |
| CCC               | NK->pDC SELPLG-SELL                                                 | lost_in_severe   |      nan      |      0.0028 |     nan      | nan      | not replicated |
| CCC               | Plasmablast->CD16 Mono SELPLG-SELL                                  | lost_in_severe   |      nan      |      0.03   |     nan      | nan      | not replicated |
| CCC               | Plasmablast->pDC SELPLG-SELL                                        | lost_in_severe   |      nan      |      0.0034 |     nan      | nan      | not replicated |
| CCC               | Platelet->Plasmablast CCL2-CCR2                                     | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | Platelet->Platelet CCL2-CCR2                                        | lost_in_severe   |      nan      |      0.0185 |     nan      | nan      | not replicated |
| CCC               | Platelet->Treg CCL2-CCR2                                            | lost_in_severe   |        0.2158 |      0.0023 |     nan      | nan      | not replicated |
| CCC               | Platelet->pDC CD274-CD80                                            | lost_in_severe   |      nan      |      0.0346 |     nan      | nan      | not replicated |
| CCC               | Platelet->pDC CX3CL1-CX3CR1                                         | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | Platelet->pDC PF4-CXCR3                                             | lost_in_severe   |      nan      |      0      |     nan      | nan      | not replicated |
| CCC               | Treg->B memory CD274-PDCD1                                          | lost_in_severe   |        0.234  |      0.0437 |     nan      | nan      | not replicated |
| CCC               | Treg->B naive CD28-CD80                                             | lost_in_severe   |      nan      |      0.0102 |     nan      | nan      | not replicated |
| CCC               | Treg->B naive CD86-CD28                                             | lost_in_severe   |      nan      |      0.0374 |     nan      | nan      | not replicated |
| CCC               | Treg->CD16 Mono CD28-CD86                                           | lost_in_severe   |      nan      |      0.0125 |     nan      | nan      | not replicated |
| CCC               | Treg->CD4 T CD28-CD80                                               | lost_in_severe   |      nan      |      0.013  |     nan      | nan      | not replicated |
| CCC               | Treg->NK TNF-TNFRSF1B                                               | lost_in_severe   |      nan      |      0.0094 |     nan      | nan      | not replicated |
| CCC               | Treg->Plasmablast CCL2-CCR2                                         | lost_in_severe   |      nan      |      0.0437 |     nan      | nan      | not replicated |
| CCC               | Treg->Plasmablast TNF-TNFRSF1B                                      | lost_in_severe   |      nan      |      0.0029 |     nan      | nan      | not replicated |
| CCC               | Treg->Platelet RPS19-C5AR1                                          | lost_in_severe   |        0.7702 |      0.0437 |     nan      | nan      | not replicated |
| CCC               | Treg->Treg CCL2-CCR2                                                | lost_in_severe   |        0.2913 |      0.0486 |     nan      | nan      | not replicated |
| CCC               | Treg->Treg CD28-CD86                                                | lost_in_severe   |      nan      |      0.0437 |     nan      | nan      | not replicated |
| CCC               | Treg->Treg CD86-CD28                                                | lost_in_severe   |      nan      |      0.0437 |     nan      | nan      | not replicated |
| CCC               | Treg->Treg RPS19-C5AR1                                              | lost_in_severe   |        0.3039 |      0.0186 |     nan      | nan      | not replicated |
| CCC               | Treg->Treg TNF-TNFRSF1B                                             | lost_in_severe   |      nan      |      0.0069 |     nan      | nan      | not replicated |
| CCC               | Treg->pDC TNF-TNFRSF1A                                              | lost_in_severe   |      nan      |      0.0374 |     nan      | nan      | not replicated |
| CCC               | cDC->B memory CD274-PDCD1                                           | lost_in_severe   |        0.3553 |      0.0437 |     nan      | nan      | not replicated |
| CCC               | cDC->B memory CX3CL1-CX3CR1                                         | lost_in_severe   |        0.83   |      0.0038 |     nan      | nan      | not replicated |
| CCC               | cDC->CD14 Mono CX3CL1-CX3CR1                                        | lost_in_severe   |        0.997  |      0.0077 |     nan      | nan      | not replicated |
| CCC               | cDC->CD16 Mono HLA-DRB5-LAG3                                        | lost_in_severe   |        0.5426 |      0.0016 |     nan      | nan      | not replicated |
| CCC               | cDC->CD4 T HLA-DRB5-LAG3                                            | lost_in_severe   |        0.7525 |      0.0374 |     nan      | nan      | not replicated |
| CCC               | cDC->NK CX3CL1-CX3CR1                                               | lost_in_severe   |        0.6043 |      0.0078 |     nan      | nan      | not replicated |
| CCC               | cDC->Platelet HLA-DQB1-CD4                                          | lost_in_severe   |        0.4496 |      0.0412 |     nan      | nan      | not replicated |
| CCC               | cDC->Platelet HLA-DRA-CD4                                           | lost_in_severe   |        0.4496 |      0.0412 |     nan      | nan      | not replicated |
| CCC               | cDC->Treg CX3CL1-CX3CR1                                             | lost_in_severe   |        0.6179 |      0.002  |     nan      | nan      | not replicated |
| CCC               | cDC->cDC HLA-DRB5-LAG3                                              | lost_in_severe   |        1      |      0.0437 |     nan      | nan      | not replicated |
| CCC               | cDC->cDC SELPLG-ITGB2                                               | lost_in_severe   |        0.3652 |      0.0374 |     nan      | nan      | not replicated |
| CCC               | cDC->pDC APP-CD74                                                   | lost_in_severe   |      nan      |      0.0374 |     nan      | nan      | not replicated |
| CCC               | cDC->pDC HLA-DPA1-LAG3                                              | lost_in_severe   |      nan      |      0.0031 |     nan      | nan      | not replicated |
| CCC               | cDC->pDC HLA-DPB1-LAG3                                              | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | cDC->pDC HLA-DQA1-LAG3                                              | lost_in_severe   |      nan      |      0.0001 |     nan      | nan      | not replicated |
| CCC               | cDC->pDC HLA-DQB1-LAG3                                              | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | cDC->pDC HLA-DRA-LAG3                                               | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | cDC->pDC HLA-DRB1-LAG3                                              | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | cDC->pDC SELPLG-SELL                                                | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | pDC->B memory CCL2-CCR2                                             | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | pDC->B memory CX3CL1-CX3CR1                                         | lost_in_severe   |      nan      |      0.0374 |     nan      | nan      | not replicated |
| CCC               | pDC->B memory CXCL8-CD79A                                           | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | pDC->B memory HLA-DRB5-LAG3                                         | lost_in_severe   |      nan      |      0.0051 |     nan      | nan      | not replicated |
| CCC               | pDC->B memory IL10-CD27                                             | lost_in_severe   |      nan      |      0.0001 |     nan      | nan      | not replicated |
| CCC               | pDC->B naive CCL2-CCR2                                              | lost_in_severe   |      nan      |      0.0437 |     nan      | nan      | not replicated |
| CCC               | pDC->B naive CXCL8-CD79A                                            | lost_in_severe   |      nan      |      0.0014 |     nan      | nan      | not replicated |
| CCC               | pDC->B naive HLA-DRB5-LAG3                                          | lost_in_severe   |      nan      |      0.0017 |     nan      | nan      | not replicated |
| CCC               | pDC->CD14 Mono HLA-DRB5-LAG3                                        | lost_in_severe   |      nan      |      0.0017 |     nan      | nan      | not replicated |
| CCC               | pDC->CD16 Mono APP-CD74                                             | lost_in_severe   |      nan      |      0.0104 |     nan      | nan      | not replicated |
| CCC               | pDC->CD16 Mono HLA-DRB5-LAG3                                        | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | pDC->CD4 T HLA-DPA1-CD4                                             | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | pDC->CD4 T HLA-DPB1-CD4                                             | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | pDC->CD4 T HLA-DQB1-CD4                                             | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | pDC->CD4 T HLA-DRA-CD4                                              | lost_in_severe   |      nan      |      0.0412 |     nan      | nan      | not replicated |
| CCC               | pDC->CD4 T HLA-DRB1-CD4                                             | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | pDC->CD4 T HLA-DRB5-CD4                                             | lost_in_severe   |      nan      |      0.0005 |     nan      | nan      | not replicated |
| CCC               | pDC->CD4 T HLA-DRB5-LAG3                                            | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | pDC->CD8 T CCL2-CCR2                                                | lost_in_severe   |      nan      |      0.0437 |     nan      | nan      | not replicated |
| CCC               | pDC->CD8 T CXCL10-CXCR3                                             | lost_in_severe   |      nan      |      0.03   |     nan      | nan      | not replicated |
| CCC               | pDC->CD8 T HLA-DRB5-LAG3                                            | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | pDC->NK B2M-KLRD1                                                   | lost_in_severe   |      nan      |      0.0001 |     nan      | nan      | not replicated |
| CCC               | pDC->NK HLA-DRB5-LAG3                                               | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | pDC->Plasmablast CCL2-CCR2                                          | lost_in_severe   |      nan      |      0.03   |     nan      | nan      | not replicated |
| CCC               | pDC->Plasmablast HLA-DRB5-LAG3                                      | lost_in_severe   |      nan      |      0.0022 |     nan      | nan      | not replicated |
| CCC               | pDC->Platelet HLA-DRB5-LAG3                                         | lost_in_severe   |      nan      |      0.03   |     nan      | nan      | not replicated |
| CCC               | pDC->Treg CCL2-CCR2                                                 | lost_in_severe   |      nan      |      0.0437 |     nan      | nan      | not replicated |
| CCC               | pDC->Treg CD80-CTLA4                                                | lost_in_severe   |      nan      |      0.0003 |     nan      | nan      | not replicated |
| CCC               | pDC->Treg CD86-CTLA4                                                | lost_in_severe   |      nan      |      0.0005 |     nan      | nan      | not replicated |
| CCC               | pDC->Treg CX3CL1-CX3CR1                                             | lost_in_severe   |      nan      |      0.03   |     nan      | nan      | not replicated |
| CCC               | pDC->Treg HLA-DRB5-LAG3                                             | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | pDC->Treg ICAM1-IL2RA                                               | lost_in_severe   |      nan      |      0.0012 |     nan      | nan      | not replicated |
| CCC               | pDC->cDC APP-CD74                                                   | lost_in_severe   |      nan      |      0.0374 |     nan      | nan      | not replicated |
| CCC               | pDC->cDC B2M-CD1C                                                   | lost_in_severe   |      nan      |      0      |     nan      | nan      | not replicated |
| CCC               | pDC->cDC HLA-DRB5-LAG3                                              | lost_in_severe   |      nan      |      0.0016 |     nan      | nan      | not replicated |
| CCC               | pDC->pDC HLA-DRB5-LAG3                                              | lost_in_severe   |      nan      |      0.0036 |     nan      | nan      | not replicated |

Non-replicating DE genes: 21 (full list in `de_gene_replication.csv`). Most frequent genes among them:

VSIG4, IFIT1, SIMG00552, SIMG00253, NKG7, RSAD2, GNLY, PRF1, KLRF1, KLRD1, SIMG00907, SIMG00451, SIMG00891, CD38, S100A8, S100A9, IFI44L, SIMG00091

## Reading this

* A non-replicating finding is not proven false: held-out cohorts are smaller. Use pi1 and sign concordance to separate weak-but-real effects (concordant signs, pi1 > 0) from likely artefacts (random signs, pi1 near 0).
* Findings driven by a single training study (e.g. dissociation-stress genes such as FOS, JUN, HSPA1A) are the classic non-replicating class, which is why the replication step exists.
