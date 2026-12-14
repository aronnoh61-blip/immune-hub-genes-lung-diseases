# ============================================================
# SENSITIVITY ANALYSIS: pneumonia hub genes using ONE sample per person (Day 1 only)
# GSE40012 contains repeated samples (Day 1 to Day 5) from the same 42 individuals.
# Here: Day 1 only (18 healthy + 24 pneumonia), same selection logic as astama.R:
# limma DEG -> immune genes -> LASSO + Random Forest + SVM-RFE -> consensus (>= 2 of 3).
# Run: Session > Set Working Directory > Choose Directory (folder that has data/), then Source.
# Needs internet only if GSE40012 is not already in data/. About 10-25 minutes. Send me the console output.
# ============================================================
pk <- c("glmnet","randomForest","caret","pROC","limma","e1071","kernlab")
for (p in pk) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({library(GEOquery); for (p in pk) library(p, character.only = TRUE)})
options(timeout = 900); dir.create("data", showWarnings = FALSE); set.seed(2026)
B <- 50   # subsamples for stability (use 100 for the final run)

immune_genes <- c(
  "IL1A", "IL1B", "IL1R1", "IL1R2", "IL2", "IL2RA", "IL2RB", "IL2RG",
  "IL4", "IL4R", "IL5", "IL5RA", "IL6", "IL6R", "IL6ST", "IL7",
  "IL7R", "IL8", "IL9", "IL10", "IL10RA", "IL10RB", "IL11", "IL12A",
  "IL12B", "IL12RB1", "IL12RB2", "IL13", "IL13RA1", "IL15", "IL15RA", "IL17A",
  "IL17B", "IL17C", "IL17D", "IL17F", "IL17RA", "IL18", "IL18R1", "IL19",
  "IL20", "IL21", "IL21R", "IL22", "IL23A", "IL23R", "IL24", "IL25",
  "IL26", "IL27", "IL28A", "IL28B", "IL29", "IL31", "IL33", "IL34",
  "IL36A", "IL36B", "IL36G", "IL37", "IL38", "IFNA1", "IFNA2", "IFNB1",
  "IFNG", "IFNGR1", "IFNGR2", "IFNAR1", "IFNAR2", "IFNL1", "IFNL2", "IFNL3",
  "TNF", "TNFRSF1A", "TNFRSF1B", "TNFSF10", "TNFSF13B", "TNFSF4", "TNFSF14", "TNFRSF4",
  "TNFRSF9", "TNFRSF14", "FASL", "FAS", "TRAIL", "TWEAK", "CSF1", "CSF1R",
  "CSF2", "CSF2RA", "CSF2RB", "CSF3", "CSF3R", "CCL1", "CCL2", "CCL3",
  "CCL4", "CCL5", "CCL6", "CCL7", "CCL8", "CCL11", "CCL13", "CCL14",
  "CCL15", "CCL16", "CCL17", "CCL18", "CCL19", "CCL20", "CCL21", "CCL22",
  "CCL23", "CCL24", "CCL25", "CCL26", "CCL27", "CCL28", "CCR1", "CCR2",
  "CCR3", "CCR4", "CCR5", "CCR6", "CCR7", "CCR8", "CXCL1", "CXCL2",
  "CXCL3", "CXCL4", "CXCL5", "CXCL6", "CXCL7", "CXCL8", "CXCL9", "CXCL10",
  "CXCL11", "CXCL12", "CXCL13", "CXCL14", "CXCL16", "CXCL17", "CXCR1", "CXCR2",
  "CXCR3", "CXCR4", "CXCR5", "CXCR6", "CD3D", "CD3E", "CD3G", "CD4",
  "CD8A", "CD8B", "CD28", "CD69", "ICOS", "FOXP3", "GATA3", "TBX21",
  "RORC", "BCL6", "PDCD1", "CTLA4", "LAG3", "TIGIT", "HAVCR2", "BTLA",
  "CD96", "GZMB", "GZMK", "GZMA", "GZMH", "GZMM", "PRF1", "CD19",
  "MS4A1", "CD79A", "CD79B", "PAX5", "BLNK", "CD22", "CD38", "CD138",
  "SDC1", "IGHM", "IGHG1", "IGHA1", "NCAM1", "NKG7", "GNLY", "KLRD1",
  "KLRB1", "KLRC1", "KLRC2", "KLRC3", "KLRC4", "KLRK1", "KIR2DL1", "KIR2DL2",
  "KIR2DL3", "CD14", "CD68", "MRC1", "MSR1", "MARCO", "CD80", "CD86",
  "ARG1", "NOS2", "ITGAM", "FCGR1A", "FCGR2A", "FCGR2B", "FCGR3A", "FCGR3B",
  "TLR1", "TLR2", "TLR3", "TLR4", "TLR5", "TLR6", "TLR7", "TLR8",
  "TLR9", "CD163", "TGFB1", "TGFB2", "TGFB3", "VEGFA", "ITGAX", "CLEC9A",
  "XCR1", "SIGLEC6", "CD1C", "FCER1A", "CLEC10A", "BDCA2", "PDCA1", "BST2",
  "LILRA4", "S100A8", "S100A9", "S100A12", "MPO", "ELANE", "PRTN3", "AZU1",
  "CAMP", "DEFA1", "DEFA3", "KIT", "MS4A2", "CPA3", "TPSAB1", "HDC",
  "C1QA", "C1QB", "C1QC", "C2", "C3", "C3AR1", "C4A", "C4B",
  "C5", "C5AR1", "C6", "C7", "C8A", "CFB", "CFD", "CFH",
  "CFI", "HLA-A", "HLA-B", "HLA-C", "HLA-DRA", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1",
  "HLA-DPA1", "HLA-DPB1", "HLA-E", "HLA-F", "HLA-G", "B2M", "TAP1", "TAP2",
  "TAPBP", "JAK1", "JAK2", "JAK3", "TYK2", "STAT1", "STAT2", "STAT3",
  "STAT4", "STAT5A", "STAT5B", "STAT6", "NFKB1", "NFKB2", "RELA", "RELB",
  "REL", "IKBKA", "IKBKB", "IKBKG", "IRF1", "IRF2", "IRF3", "IRF4",
  "IRF5", "IRF7", "IRF8", "IRF9", "MYD88", "TRIF", "TICAM1", "TICAM2",
  "TRAF3", "TRAF6", "NLRP3", "NLRP1", "NLRC4", "AIM2", "CASP1", "CASP4",
  "CASP5", "PYCARD", "STING1", "CGAS", "DDX58", "IFIH1", "DHX58", "CD40",
  "CD40LG", "CD27", "CD70", "CD137L", "OX40", "OX40L", "ICOSL", "CD274",
  "PDCD1LG2", "GITR", "GITRL", "BCL2", "BCL2L1", "BAX", "BAK1", "MCL1",
  "BCL2L11", "PTPRC", "SELL", "PECAM1", "ICAM1", "ICAM2", "VCAM1", "SELE",
  "SELP", "ITGAL", "ITGB2", "ITGA4", "MIF", "HMGB1", "S100B", "CALR")

g  <- getGEO("GSE40012", GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = "data/")[[1]]
src <- pData(g)$source_name_ch1
keep <- grepl("bacterial pneumonia|influenza A pneumonia|healthy control", src, ignore.case = TRUE) &
        !grepl("mixed", src, ignore.case = TRUE) & grepl("Day_1", src, ignore.case = TRUE)
e <- exprs(g)[, keep]; if (max(e, na.rm = TRUE) > 30) e <- log2(e + 1)
e <- normalizeBetweenArrays(e, method = "quantile")
y <- factor(ifelse(grepl("healthy", src[keep], ignore.case = TRUE), "Control", "Disease"), levels = c("Control", "Disease"))
cat("Samples:", table(y), "(Control, Disease)\n")

# probes -> genes (probe with the highest mean expression per gene)
ft <- fData(g); sym <- as.character(ft[["Symbol"]]); names(sym) <- rownames(ft)
okp <- rownames(e)[!is.na(sym[rownames(e)]) & sym[rownames(e)] != ""]
df <- data.frame(p = okp, s = sym[okp], m = rowMeans(e[okp, ]))
df <- df[order(-df$m), ]; df <- df[!duplicated(df$s), ]
E <- e[df$p, ]; rownames(E) <- df$s

# limma (microarray workflow: lmFit + eBayes with trend)
fit <- eBayes(lmFit(E, model.matrix(~ y)), trend = TRUE)
tt <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
for (thr in c(0.5, 1)) cat("DEGs (adj.P < 0.05, |log2FC| >", thr, "):", sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) > thr), "\n")
deg <- rownames(tt)[tt$adj.P.Val < 0.05 & abs(tt$logFC) > 0.5]
cand <- intersect(deg, immune_genes); cat("Immune DEGs (candidates):", length(cand), "\n")
cat("Are S100A12, IL2RB, CD96 among the candidates?\n"); print(c("S100A12","IL2RB","CD96") %in% cand)
X <- t(E[cand, ])

select_genes <- function(X, y) {
  yb <- as.numeric(y == "Disease")
  cv <- cv.glmnet(X, yb, alpha = 1, family = "binomial", nfolds = 5, type.measure = "auc")
  co <- as.matrix(coef(cv, s = "lambda.min")); las <- setdiff(rownames(co)[co[, 1] != 0], "(Intercept)")
  rf <- randomForest(x = X, y = y, ntree = 500, importance = TRUE)
  imp <- importance(rf)[, "MeanDecreaseAccuracy"]; rfg <- names(sort(imp, decreasing = TRUE))[seq_len(min(10, length(imp)))]
  sizes <- c(3, 5, 8, 10); sizes <- sizes[sizes <= ncol(X)]
  rr <- rfe(x = as.data.frame(X), y = y, sizes = sizes,
            rfeControl = rfeControl(functions = caretFuncs, method = "cv", number = 5, verbose = FALSE), method = "svmLinear")
  svg <- predictors(rr)
  list(lasso = las, rf = rfg, svm = svg, consensus = names(which(table(c(las, rfg, svg)) >= 2)))
}
res <- select_genes(X, y)
cat("\nLASSO:", res$lasso, "\nRF top 10:", res$rf, "\nSVM-RFE:", res$svm, "\n")
cat("\n==== CONSENSUS (>= 2 of 3) on Day-1 samples ====\n"); print(res$consensus)
cat("Original three genes recovered:", intersect(c("S100A12","IL2RB","CD96"), res$consensus), "\n")

# stability across 80% stratified subsamples
subs <- lapply(seq_len(B), function(b) { set.seed(1000 + b)
  idx <- unlist(lapply(split(seq_along(y), y), function(i) sample(i, ceiling(0.8 * length(i)))))
  tryCatch(select_genes(X[idx, , drop = FALSE], y[idx])$consensus, error = function(e) NULL) })
subs <- Filter(Negate(is.null), subs)
gs <- sort(unique(unlist(subs))); fr <- sapply(gs, function(g) mean(sapply(subs, function(s) g %in% s)))
cat("\n==== Selection frequency over", length(subs), "subsamples ====\n"); print(head(sort(fr, decreasing = TRUE), 20))

# apparent AUC of the three original genes, Day 1, with DeLong CI
for (gn in c("S100A12", "IL2RB", "CD96")) if (gn %in% rownames(E)) {
  r <- roc(y, as.numeric(E[gn, ]), levels = c("Control", "Disease"), direction = "auto", quiet = TRUE)
  ci <- ci.auc(r, method = "delong"); cat(gn, "AUC =", round(as.numeric(auc(r)), 3), "(", round(ci[1], 3), "-", round(ci[3], 3), ")\n") }
cat("\nDone. Please copy the whole console output.\n")
