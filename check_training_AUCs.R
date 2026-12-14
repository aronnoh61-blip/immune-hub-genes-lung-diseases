# ============================================================
# FIDELITY CHECK: do the rebuilt training datasets reproduce Table 1 training AUCs?
# Quick (2-3 minutes). Run: Session > Set Working Directory > Choose Directory (folder with data/), then Source.
# Send me the console output.
# ============================================================
for (p in c("limma", "pROC")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({library(GEOquery); library(limma); library(pROC)})
options(timeout = 900)
prep <- function(id, symcol, group_fun) {
  g <- getGEO(id, GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = "data/")[[1]]
  e <- exprs(g); if (max(e, na.rm = TRUE) > 30) e <- log2(e + 1); e <- normalizeBetweenArrays(e, method = "quantile")
  sym <- trimws(gsub("\\s*///.*", "", as.character(fData(g)[[symcol]]))); ok <- !is.na(sym) & sym != ""
  e <- e[ok, ]; rownames(e) <- sym[ok]; e <- e[!duplicated(rownames(e)), ]
  list(E = e, y = factor(group_fun(pData(g)), levels = c("Control", "Disease")), pd = pData(g)) }
LC <- prep("GSE19804", "Gene Symbol", function(pd) ifelse(grepl("tumor", pd$source_name_ch1, ignore.case = TRUE), "Disease", "Control"))
AS <- prep("GSE74986", "GENE_SYMBOL", function(pd) ifelse(pd[["tissue diagnosis:ch1"]] == "Asthma", "Disease", "Control"))
cat("\nGSE19804 source_name_ch1 values:\n"); print(table(LC$pd$source_name_ch1))
tab1 <- list(
  LC = c(HAVCR2 = 0.942, CCL13 = 0.941, RELB = 0.935, CXCL12 = 0.927, C5 = 0.922, IFNG = 0.930, SELE = 0.891, IGHA1 = 0.876, CD8A = 0.860),
  AS = c(CASP1 = 0.940, MCL1 = 0.937, JAK2 = 0.910, HAVCR2 = 0.917, IL13RA1 = 0.893))
chk <- function(D, tab, name) {
  cat("\n=====", name, ": rebuilt AUC vs Table 1 training AUC =====\n")
  out <- do.call(rbind, lapply(names(tab), function(g) {
    a <- if (g %in% rownames(D$E)) round(as.numeric(auc(roc(D$y, as.numeric(D$E[g, ]), levels = c("Control", "Disease"), direction = "auto", quiet = TRUE))), 3) else NA
    data.frame(Gene = g, Rebuilt = a, Table1 = tab[[g]], Diff = round(a - tab[[g]], 3)) }))
  print(out, row.names = FALSE); cat("Mean absolute difference:", round(mean(abs(out$Diff), na.rm = TRUE), 3), "\n") }
chk(LC, tab1$LC, "Lung cancer GSE19804"); chk(AS, tab1$AS, "Asthma GSE74986")
cat("\nDone. Please copy the whole console output.\n")
