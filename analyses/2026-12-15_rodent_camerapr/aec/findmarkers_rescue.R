# Seurat FindMarkers per cell type, HO vs RA and AZI vs RA, as in the authors' rescue tables
# (gcap rescue gene.xlsx etc.: columns avg_log2FC_HO, p_val_adj_HO, avg_log2FC_AZI, p_val_adj_AZI).
# Full output (no thresholds) so that the authors' filters can be applied and checked afterwards.
# usage: Rscript findmarkers_rescue.R <counts dir from export_counts.py> <out dir> <norm: RNA|SCT> <fc: v4|v5>
# fc v4: Seurat 4 fold change, log2(mean(expm1(x)) + 1); v5: the installed Seurat default.
suppressMessages({ library(Matrix); library(Seurat) })
a <- commandArgs(TRUE); cdir <- a[1]; out <- a[2]; norm <- ifelse(length(a) >= 3, a[3], "RNA"); fc <- ifelse(length(a) >= 4, a[4], "v5")
mean_v4 <- function(x) log(rowMeans(expm1(x)) + 1, base = 2)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
# norm "none": data.mtx from export_model_cells.py is already log1p(CPM10k) and goes to the data layer as is
X <- as(readMM(file.path(cdir, ifelse(norm == "none", "data.mtx", "counts.mtx"))), "CsparseMatrix")
genes <- read.csv(file.path(cdir, "genes.csv"), header = FALSE)[[1]]
obs <- read.csv(file.path(cdir, "obs.csv"), row.names = 1, check.names = FALSE)
dimnames(X) <- list(genes, rownames(obs))
so <- CreateSeuratObject(X, meta.data = obs)
cat("Seurat", as.character(packageVersion("Seurat")), "| cells", ncol(so), "| genes", nrow(so), "| norm", norm, "| fc", fc, "\n")
if (norm == "RNA") so <- NormalizeData(so, verbose = FALSE)
if (norm == "none") so <- SetAssayData(so, layer = "data", new.data = X)
Idents(so) <- "orig.ident"
for (ct in c("AEC")) {
  s <- subset(so, subset = cell_type_lab_fine == ct)
  if (norm == "SCT") s <- SCTransform(s, verbose = FALSE)
  for (arm in c("HO", "AZI")) {
    m <- FindMarkers(s, ident.1 = arm, ident.2 = "RA", logfc.threshold = 0, min.pct = 0, verbose = FALSE,
                     mean.fxn = if (fc == "v4") mean_v4 else NULL)
    m$gene <- rownames(m)
    write.csv(m, file.path(out, sprintf("%s_%s_vs_RA.csv", ct, arm)), row.names = FALSE)
    cat(ct, arm, "cells", sum(Idents(s) == arm), "vs", sum(Idents(s) == "RA"), "genes", nrow(m), "\n")
  }
}
