#!/usr/bin/env Rscript
# Pseudobulk differential expression and cell-type composition with edgeR.
#
# Unit of replication = donor (one sample per donor upstream), never the cell.
#   DE:          per cell type, quasi-likelihood GLM  ~ 0 + severity_group + covariates
#   Composition: cell counts per (sample, cell type) with total cells per sample as
#                library size; same QL framework (as in OSCA, "differential abundance
#                by cell type"), so both analyses share one statistical model.
#
# usage: edger_pseudobulk.R <pseudobulk_dir> <out_de.tsv.gz> <out_composition.tsv> \
#                           <covariates comma-sep> <min_samples_per_group>
suppressPackageStartupMessages({ library(edgeR); library(limma) })

args <- commandArgs(trailingOnly = TRUE)
pb_dir <- args[1]; out_de <- args[2]; out_comp <- args[3]
covars <- if (length(args) >= 4 && nzchar(args[4])) strsplit(args[4], ",")[[1]] else character(0)
min_n <- if (length(args) >= 5) as.integer(args[5]) else 3L

samples <- read.csv(file.path(pb_dir, "samples.csv"), row.names = 1, check.names = FALSE)
genes <- read.csv(file.path(pb_dir, "genes.csv"))
manifest <- read.csv(file.path(pb_dir, "manifest.csv"))
contrasts <- c("mild-healthy", "severe-healthy", "severe-mild")

make_design <- function(meta) {
  meta$severity_group <- factor(meta$severity_group, levels = c("healthy", "mild", "severe"))
  meta$severity_group <- droplevels(meta$severity_group)
  terms <- "0 + severity_group"
  for (cv in covars) {
    if (!cv %in% colnames(meta)) next
    v <- meta[[cv]]
    if (is.numeric(v)) {
      if (any(is.na(v)) || sd(v) == 0) next
      meta[[cv]] <- as.numeric(scale(v))
    } else {
      v <- factor(v); if (nlevels(v) < 2) next
      meta[[cv]] <- v
    }
    terms <- paste(terms, "+", cv)
  }
  X <- model.matrix(as.formula(paste("~", terms)), data = meta)
  colnames(X) <- make.names(colnames(X))
  ne <- nonEstimable(X)
  if (!is.null(ne)) X <- X[, !colnames(X) %in% ne, drop = FALSE]
  list(X = X, formula = terms, meta = meta)
}

run_contrasts <- function(fit, X, meta, label) {
  out <- list()
  n_by <- table(meta$severity_group)
  for (ct in contrasts) {
    g <- strsplit(ct, "-")[[1]]
    if (any(!g %in% names(n_by)) || any(n_by[g] < min_n)) next
    cols <- paste0("severity_group", g)
    if (any(!cols %in% colnames(X))) next
    con <- setNames(rep(0, ncol(X)), colnames(X)); con[cols] <- c(1, -1)
    tt <- topTags(glmQLFTest(fit, contrast = con), n = Inf, sort.by = "none")$table
    tt$contrast <- ct; tt$n_group1 <- as.integer(n_by[g[1]]); tt$n_group2 <- as.integer(n_by[g[2]])
    tt$feature <- rownames(tt)
    out[[ct]] <- tt
  }
  if (length(out)) do.call(rbind, out) else NULL
}

# ---------------- DE per cell type
de_all <- list()
for (i in seq_len(nrow(manifest))) {
  ct <- manifest$cell_type[i]
  counts <- read.csv(gzfile(file.path(pb_dir, manifest$file[i])), row.names = 1, check.names = FALSE)
  meta <- samples[colnames(counts), , drop = FALSE]
  d <- make_design(meta)
  if (ncol(d$X) <= nlevels(d$meta$severity_group) && nrow(meta) - ncol(d$X) < 2) next
  y <- DGEList(counts, group = d$meta$severity_group)
  keep <- filterByExpr(y, group = d$meta$severity_group, min.count = 10)
  y <- y[keep, , keep.lib.sizes = FALSE]
  if (nrow(y) < 50) next
  y <- normLibSizes(y)
  y <- estimateDisp(y, d$X)
  fit <- glmQLFit(y, d$X, robust = TRUE)
  res <- run_contrasts(fit, d$X, d$meta, ct)
  if (is.null(res)) next
  res$cell_type <- ct; res$design <- d$formula; res$n_genes_tested <- nrow(y)
  de_all[[ct]] <- res
  message(sprintf("DE %-12s samples=%d genes=%d", ct, ncol(counts), nrow(y)))
}
de <- do.call(rbind, de_all)
de$gene_symbol <- genes$gene_symbol[match(de$feature, genes$gene_id)]
de <- de[, c("cell_type", "contrast", "feature", "gene_symbol", "logFC", "logCPM", "F", "PValue", "FDR",
             "n_group1", "n_group2", "n_genes_tested", "design")]
dir.create(dirname(out_de), showWarnings = FALSE, recursive = TRUE)
write.table(de, gzfile(out_de), sep = "\t", quote = FALSE, row.names = FALSE)

# ---------------- composition
comp <- read.csv(file.path(pb_dir, "composition_counts.csv"), row.names = 1, check.names = FALSE)
comp <- comp[, colnames(comp) != "Unknown", drop = FALSE]
meta <- samples[rownames(comp), , drop = FALSE]
d <- make_design(meta)
y <- DGEList(t(as.matrix(comp)), lib.size = rowSums(comp))
y <- y[rowSums(y$counts >= 5) >= min_n, , keep.lib.sizes = TRUE]
y <- estimateDisp(y, d$X, trend = "none")
fit <- glmQLFit(y, d$X, robust = TRUE, abundance.trend = FALSE)
res <- run_contrasts(fit, d$X, d$meta, "composition")
res$cell_type <- res$feature
props <- sweep(as.matrix(comp), 1, rowSums(comp), "/")
res$mean_prop_healthy <- sapply(res$cell_type, function(ct) mean(props[d$meta$severity_group == "healthy", ct]))
res$design <- d$formula
write.table(res[, c("cell_type", "contrast", "logFC", "logCPM", "F", "PValue", "FDR", "n_group1", "n_group2",
                    "mean_prop_healthy", "design")], out_comp, sep = "\t", quote = FALSE, row.names = FALSE)
message("done")
