# ============================================================
# CHECK: which GEO dataset was the pneumonia TRAINING set, and does it
# overlap with the pneumonia VALIDATION set (GSE40012)?
# Run: Session > Set Working Directory > Choose Directory (any empty folder), then Source.
# Needs internet. Send me the full console output.
# ============================================================
for (p in c("GEOquery", "pROC")) if (!requireNamespace(p, quietly = TRUE)) {
  if (p == "GEOquery") { if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager"); BiocManager::install("GEOquery") } else install.packages(p) }
library(GEOquery); library(pROC)
options(timeout = 900); dir.create("data", showWarnings = FALSE)

load_gse <- function(id) { g <- getGEO(id, GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = "data/"); g[[1]] }

# ---------- GSE40012 (pneumonia VALIDATION in the manuscript) ----------
g40 <- load_gse("GSE40012")
src40 <- pData(g40)$source_name_ch1
cat("\n===== GSE40012: all source_name_ch1 labels =====\n"); print(table(src40))
ok_all  <- grepl("bacterial pneumonia|influenza A pneumonia|healthy control", src40, ignore.case = TRUE) & !grepl("mixed", src40, ignore.case = TRUE)
ok_day1 <- ok_all & grepl("Day_1", src40, ignore.case = TRUE)
cat("\nSamples used as TRAINING in astama.R (all time points):", sum(ok_all), "\n")
cat("Samples used as VALIDATION in astama.R (Day_1 only)    :", sum(ok_day1), "\n")
cat("Validation samples that are ALSO in the training set    :", sum(ok_day1 & ok_all), "\n")

# gene AUCs for the three pneumonia hub genes, both sample sets
ft <- fData(g40); symcol <- intersect(c("Symbol", "Gene Symbol", "GENE_SYMBOL", "ILMN_Gene"), colnames(ft))[1]
cat("\nSymbol column:", symcol, "\n")
e <- exprs(g40); if (max(e, na.rm = TRUE) > 30) e <- log2(e + 1)
auc_gene <- function(gene, keep) {
  p <- which(ft[[symcol]] == gene); if (!length(p)) return(NA)
  x <- colMeans(e[p, keep, drop = FALSE]); y <- factor(ifelse(grepl("healthy", src40[keep], ignore.case = TRUE), "C", "D"))
  round(as.numeric(auc(roc(y, x, quiet = TRUE, direction = "auto"))), 3) }
for (g in c("IL2RB", "CD96", "S100A12"))
  cat(g, " AUC (all time points):", auc_gene(g, ok_all), "| AUC (Day_1 only):", auc_gene(g, ok_day1), "\n")

# ---------- GSE65682 (pneumonia TRAINING in the manuscript) ----------
g65 <- load_gse("GSE65682")
cat("\n===== GSE65682: samples =", ncol(exprs(g65)), "=====\n")
cat("pData columns:\n"); print(colnames(pData(g65)))
cat("\nsource_name_ch1:\n"); print(table(pData(g65)$source_name_ch1))
for (cn in grep("characteristics", colnames(pData(g65)), value = TRUE)) { cat("\n", cn, "\n"); print(head(sort(table(pData(g65)[[cn]]), decreasing = TRUE), 12)) }
cat("\nDone. Please copy the whole console output.\n")
