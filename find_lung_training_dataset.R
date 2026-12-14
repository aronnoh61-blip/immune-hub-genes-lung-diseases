# ============================================================
# WHICH lung cancer dataset reproduces the training AUCs in Table 1?
# Tests candidate GEO lung datasets with the SAME preprocessing as astama.R and compares the
# 9 hub-gene AUCs with Table 1. The true training set will have a very small difference.
# Run: Session > Set Working Directory > Choose Directory (folder with data/), then Source.
# Downloads several files: 15-40 minutes. Send me the final table (and the group counts).
# ============================================================
for (p in c("limma", "pROC")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({library(GEOquery); library(limma); library(pROC)})
options(timeout = 1800)
tab1 <- c(HAVCR2 = 0.942, CCL13 = 0.941, RELB = 0.935, CXCL12 = 0.927, C5 = 0.922, IFNG = 0.930, SELE = 0.891, IGHA1 = 0.876, CD8A = 0.860)
cands <- c("GSE19804", "GSE19188", "GSE18842", "GSE33532", "GSE31210", "GSE40791", "GSE10072", "GSE43458", "GSE7670")
symcols <- c("Gene Symbol", "GENE_SYMBOL", "Symbol", "gene_symbol", "Gene symbol", "ILMN_Gene")
res <- list()
for (id in cands) {
  cat("\n==========", id, "==========\n")
  g <- tryCatch(getGEO(id, GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = "data/")[[1]], error = function(e) NULL)
  if (is.null(g)) { cat("download failed\n"); next }
  pd <- pData(g); txt <- apply(pd[, grep("source_name|characteristics|title", colnames(pd))], 1, paste, collapse = " | ")
  dis <- grepl("tumou?r|cancer|carcinoma|adenocarcinoma|squamous|nsclc", txt, ignore.case = TRUE) & !grepl("normal|non-tumo|non-cancer|adjacent|control|benign", txt, ignore.case = TRUE)
  con <- grepl("normal|adjacent|non-tumo|non-cancer|control|healthy", txt, ignore.case = TRUE) & !dis
  keep <- dis | con; cat("samples:", ncol(g), " disease:", sum(dis), " control:", sum(con), " platform:", annotation(g), "\n")
  sc <- intersect(symcols, colnames(fData(g))); if (!length(sc) || sum(dis) < 10 || sum(con) < 10) { cat("skipped (no symbol column or too few samples)\n"); next }
  e <- exprs(g)[, keep]; if (max(e, na.rm = TRUE) > 30) e <- log2(e + 1); e <- normalizeBetweenArrays(e, method = "quantile")
  sym <- trimws(gsub("\\s*///.*", "", as.character(fData(g)[[sc[1]]]))); ok <- !is.na(sym) & sym != ""
  e <- e[ok, ]; rownames(e) <- sym[ok]; e <- e[!duplicated(rownames(e)), ]
  y <- factor(ifelse(dis[keep], "Disease", "Control"), levels = c("Control", "Disease"))
  a <- sapply(names(tab1), function(gn) if (gn %in% rownames(e)) round(as.numeric(auc(roc(y, as.numeric(e[gn, ]), levels = c("Control", "Disease"), direction = "auto", quiet = TRUE))), 3) else NA)
  res[[id]] <- data.frame(Dataset = id, n_disease = sum(dis), n_control = sum(con), MeanAbsDiff = round(mean(abs(a - tab1), na.rm = TRUE), 3),
                          Correlation = round(suppressWarnings(cor(a, tab1, use = "complete.obs")), 2), t(a))
  print(res[[id]], row.names = FALSE)
}
cat("\n================ SUMMARY (smallest MeanAbsDiff = best match to Table 1) ================\n")
out <- do.call(rbind, res); print(out[order(out$MeanAbsDiff), ], row.names = FALSE)
cat("\nTable 1 values:", paste(names(tab1), tab1, collapse = ", "), "\nDone. Please copy the whole console output.\n")
