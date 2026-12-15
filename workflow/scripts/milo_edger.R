#!/usr/bin/env Rscript
# Milo neighbourhood testing exactly as miloR::testNhoods does it:
# edgeR quasi-likelihood GLM on neighbourhood x sample counts, TMM normalisation,
# library size = total cells per sample over all neighbourhoods.
# Spatial FDR is applied afterwards in Python (atlas.da.spatial_fdr).
# usage: milo_edger.R <counts.csv> <samples.csv> <out.csv> <covariates comma-sep>
suppressPackageStartupMessages({ library(edgeR); library(limma) })
a <- commandArgs(trailingOnly = TRUE)
counts <- as.matrix(read.csv(a[1], row.names = 1, check.names = FALSE))   # nhoods x samples
meta <- read.csv(a[2], row.names = 1, check.names = FALSE)[colnames(counts), , drop = FALSE]
covars <- if (length(a) >= 4 && nzchar(a[4])) strsplit(a[4], ",")[[1]] else character(0)

meta$severity_group <- droplevels(factor(meta$severity_group, levels = c("healthy", "mild", "severe")))
terms <- "0 + severity_group"
for (cv in covars) if (cv %in% colnames(meta) && length(unique(meta[[cv]])) > 1) terms <- paste(terms, "+", cv)
X <- model.matrix(as.formula(paste("~", terms)), data = meta)
colnames(X) <- make.names(colnames(X))
ne <- nonEstimable(X); if (!is.null(ne)) X <- X[, !colnames(X) %in% ne, drop = FALSE]

y <- DGEList(counts, lib.size = colSums(counts))
y <- calcNormFactors(y, method = "TMM")
y <- estimateDisp(y, X)
fit <- glmQLFit(y, X, robust = TRUE)
n_by <- table(meta$severity_group)
out <- list()
for (ct in c("severe-healthy", "mild-healthy", "severe-mild")) {
  g <- strsplit(ct, "-")[[1]]
  cols <- paste0("severity_group", g)
  if (any(!cols %in% colnames(X)) || any(n_by[g] < 3)) next
  con <- setNames(rep(0, ncol(X)), colnames(X)); con[cols] <- c(1, -1)
  tt <- topTags(glmQLFTest(fit, contrast = con), n = Inf, sort.by = "none")$table
  out[[ct]] <- data.frame(nhood = rownames(tt), logFC = tt$logFC, logCPM = tt$logCPM, F = tt$F,
                          PValue = tt$PValue, contrast = ct, design = terms)
}
write.csv(do.call(rbind, out), a[3], row.names = FALSE)
