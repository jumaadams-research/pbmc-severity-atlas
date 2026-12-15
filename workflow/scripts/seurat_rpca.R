#!/usr/bin/env Rscript
# Seurat v5 reciprocal-PCA integration. Called by atlas.integrate._seurat_rpca.
# args: <tmp_dir> <batch_key> <n_pcs>
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})
args <- commandArgs(trailingOnly = TRUE)
tmp <- args[1]; bk <- args[2]; npcs <- as.integer(args[3])

counts <- as(readMM(file.path(tmp, "counts.mtx")), "CsparseMatrix")
genes <- readLines(file.path(tmp, "genes.txt"))
obs <- read.csv(file.path(tmp, "obs.csv"), row.names = 1, check.names = FALSE)
rownames(counts) <- make.unique(genes)
colnames(counts) <- rownames(obs)

so <- CreateSeuratObject(counts = counts, meta.data = obs)
so[["RNA"]] <- split(so[["RNA"]], f = so@meta.data[[bk]])
so <- NormalizeData(so, verbose = FALSE)
VariableFeatures(so) <- rownames(so)          # HVGs already chosen upstream
so <- ScaleData(so, verbose = FALSE)
so <- RunPCA(so, npcs = npcs, verbose = FALSE)
so <- IntegrateLayers(so, method = RPCAIntegration, orig.reduction = "pca",
                      new.reduction = "integrated.rpca", dims = 1:npcs, verbose = FALSE)
emb <- Embeddings(so, "integrated.rpca")
write.csv(emb, file.path(tmp, "embedding.csv"))
