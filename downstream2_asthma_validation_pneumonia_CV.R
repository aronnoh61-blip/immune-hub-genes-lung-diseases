# ============================================================
# DOWNSTREAM 2: (a) asthma external validation with DeLong CIs, direction fixed from training;
# (b) pneumonia nested CV that keeps all samples of one person in the same fold
# Rebuilds the discovery data from GEO with the SAME steps as astama.R
# (log2 check -> quantile normalisation -> first probe per gene symbol -> limma -> immune DEGs
#  -> LASSO + Random Forest + SVM-RFE -> consensus >= 2 of 3).
# Candidate pool = union of immune DEGs of the three diseases (as in the final astama.R run).
# Run: Session > Set Working Directory > Choose Directory (folder that has data/), then Source.
# About 20-40 minutes (pneumonia nested CV is the slow part). Send me the console output.
# ============================================================
QUICK <- FALSE   # final setting (more subsamples and repeats; slower)
B <- if (QUICK) 20 else 100        # subsamples for stability
K <- 5; R <- if (QUICK) 1 else 3   # outer folds and repeats for nested CV
LFC <- 0.5                         # |log2FC| threshold used in the Methods

pk <- c("limma","writexl","glmnet","randomForest","caret","pROC","e1071","kernlab")
for (p in pk) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({library(GEOquery); for (p in pk) library(p, character.only = TRUE)})
library(parallel); options(timeout = 900); dir.create("data", showWarnings = FALSE); dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
set.seed(2026)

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


# ---- data preparation, mirroring astama.R ----
prep <- function(id, symcol, keep_fun, group_fun) {
  g <- getGEO(id, GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = "data/")[[1]]
  pd <- pData(g); keep <- keep_fun(pd); e <- exprs(g)[, keep]
  if (max(e, na.rm = TRUE) > 30) e <- log2(e + 1)
  e <- normalizeBetweenArrays(e, method = "quantile")
  sym <- trimws(gsub("\\s*///.*", "", as.character(fData(g)[[symcol]])))
  ok <- !is.na(sym) & sym != ""; e <- e[ok, ]; rownames(e) <- sym[ok]; e <- e[!duplicated(rownames(e)), ]
  y <- factor(group_fun(pd[keep, ]), levels = c("Control", "Disease"))
  cat(id, ": genes =", nrow(e), " samples =", ncol(e), " (Control/Disease =", paste(table(y), collapse = "/"), ")\n")
  list(E = e, y = y)
}
D <- list(
  LungCancer = prep("GSE19804", "Gene Symbol", function(pd) rep(TRUE, nrow(pd)),
                    function(pd) ifelse(grepl("tumor", pd$source_name_ch1, ignore.case = TRUE), "Disease", "Control")),
  Asthma     = prep("GSE74986", "GENE_SYMBOL", function(pd) rep(TRUE, nrow(pd)),
                    function(pd) ifelse(pd[["tissue diagnosis:ch1"]] == "Asthma", "Disease", "Control")),
  Pneumonia  = prep("GSE40012", "Symbol",
                    function(pd) { s <- pd$source_name_ch1; grepl("bacterial pneumonia|influenza A pneumonia|healthy control", s, ignore.case = TRUE) & !grepl("mixed", s, ignore.case = TRUE) },
                    function(pd) ifelse(grepl("healthy", pd$source_name_ch1, ignore.case = TRUE), "Control", "Disease")))

# ---- limma DEGs and immune DEGs per disease ----
immdeg <- list()
for (d in names(D)) {
  fit <- eBayes(lmFit(D[[d]]$E, model.matrix(~ D[[d]]$y)), trend = TRUE)
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
  for (thr in c(0.5, 1)) cat(d, " total DEGs (adj.P<0.05, |log2FC|>", thr, "):", sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) > thr), "\n")
  immdeg[[d]] <- intersect(rownames(tt)[tt$adj.P.Val < 0.05 & abs(tt$logFC) > LFC], immune_genes)
  cat(d, " immune DEGs:", length(immdeg[[d]]), "\n")
}
pool <- unique(unlist(immdeg)); cat("\nCandidate pool (union of immune DEGs):", length(pool), "\n")



# ---------- helper: prepare a validation dataset, auto-detecting the gene-symbol column ----------
prep2 <- function(id, group_fun, keep_fun = function(pd) rep(TRUE, nrow(pd))) {
  g <- getGEO(id, GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = "data/")[[1]]; pd <- pData(g); keep <- keep_fun(pd)
  sc <- intersect(c("Gene Symbol", "GENE_SYMBOL", "Symbol", "gene_symbol", "Gene symbol"), colnames(fData(g)))[1]
  if (is.na(sc)) stop(id, ": no gene-symbol column. Columns: ", paste(colnames(fData(g)), collapse = ", "))
  e <- exprs(g)[, keep]; if (max(e, na.rm = TRUE) > 30) e <- log2(e + 1); e <- normalizeBetweenArrays(e, method = "quantile")
  sym <- trimws(gsub("\\s*///.*", "", as.character(fData(g)[[sc]]))); ok <- !is.na(sym) & sym != ""
  e <- e[ok, ]; rownames(e) <- sym[ok]; e <- e[!duplicated(rownames(e)), ]
  list(E = e, y = factor(group_fun(pd[keep, ]), levels = c("Control", "Disease")), pd = pd[keep, ]) }
auc_ci <- function(y, x, dir = "auto") { r <- roc(y, x, levels = c("Control", "Disease"), direction = dir, quiet = TRUE); ci <- ci.auc(r, method = "delong")
  c(AUC = round(as.numeric(auc(r)), 3), CI_low = round(ci[1], 3), CI_high = round(ci[3], 3)) }

# ================= (a) ASTHMA: validation in GSE41861 (nasal and bronchial) and GSE69683 (blood) =================
hubs_as <- c("CASP1", "MCL1", "JAK2", "HAVCR2", "IL13RA1")
Etr <- D$Asthma$E; ytr <- D$Asthma$y
dirs <- sapply(hubs_as, function(gn) if (median(Etr[gn, ytr == "Disease"]) > median(Etr[gn, ytr == "Control"])) "<" else ">")
cat("\nDirection in training (GSE74986, '<' = higher in asthma):\n"); print(dirs)
V1 <- prep2("GSE41861", function(pd) ifelse(pd[["disease:ch1"]] == "Asthma", "Disease", "Control"))
tissue <- ifelse(grepl("^NS", V1$pd$title) | grepl("^NS", V1$pd$source_name_ch1), "Nasal", "Bronchial")
cat("\nGSE41861 sample title prefixes:\n"); print(table(substr(V1$pd$title, 1, 3)))
cat("Tissue assignment (NS... = nasal):\n"); print(table(tissue, V1$y))
V2 <- prep2("GSE69683", function(pd) ifelse(grepl("Healthy", pd[["cohort:ch1"]], ignore.case = TRUE), "Control", "Disease"))
cat("\nGSE69683 groups (Control/Disease):", table(V2$y), "\n")
val_one <- function(V, idx, label) do.call(rbind, lapply(hubs_as, function(gn)
  if (gn %in% rownames(V$E)) data.frame(Cohort = label, Gene = gn, n_control = sum(V$y[idx] == "Control"), n_disease = sum(V$y[idx] == "Disease"), t(auc_ci(V$y[idx], as.numeric(V$E[gn, idx]), dirs[gn]))) else NULL))
val_as <- rbind(val_one(V1, which(tissue == "Nasal"), "GSE41861 nasal"), val_one(V1, which(tissue == "Bronchial"), "GSE41861 bronchial"), val_one(V2, seq_along(V2$y), "GSE69683 blood"))
cat("\nASTHMA external validation (AUC, DeLong 95% CI; direction fixed from training):\n"); print(val_as, row.names = FALSE)

# ================= (b) PNEUMONIA: nested CV with subject-grouped folds (GSE40012, all 136 samples) =================
g40 <- getGEO("GSE40012", GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = "data/")[[1]]; s40 <- pData(g40)$source_name_ch1
k40 <- grepl("bacterial pneumonia|influenza A pneumonia|healthy control", s40, ignore.case = TRUE) & !grepl("mixed", s40, ignore.case = TRUE)
subj <- sub(".*ID=", "", s40[k40]); cat("\nPneumonia: samples =", sum(k40), " individuals =", length(unique(subj)), "\n")
yp <- D$Pneumonia$y; stopifnot(length(yp) == length(subj))
gp <- intersect(pool, rownames(D$Pneumonia$E)); Xp <- t(D$Pneumonia$E[gp, ]); hub_pn <- c("IL2RB", "CD96", "S100A12")
select_genes <- function(X, y) {
  yb <- as.numeric(y == "Disease")
  cv <- cv.glmnet(X, yb, alpha = 1, family = "binomial", nfolds = 5, type.measure = "auc")
  co <- as.matrix(coef(cv, s = "lambda.min")); las <- setdiff(rownames(co)[co[, 1] != 0], "(Intercept)")
  rf <- randomForest(x = X, y = y, ntree = 500, importance = TRUE)
  imp <- importance(rf)[, "MeanDecreaseAccuracy"]; rfg <- names(sort(imp, decreasing = TRUE))[seq_len(min(10, length(imp)))]
  sizes <- c(3, 5, 8, 10); sizes <- sizes[sizes <= ncol(X)]
  rr <- rfe(x = as.data.frame(X), y = y, sizes = sizes, rfeControl = rfeControl(functions = caretFuncs, method = "cv", number = 5, verbose = FALSE), method = "svmLinear")
  list(consensus = names(which(table(c(las, rfg, predictors(rr))) >= 2))) }
fit_predict <- function(Xtr, ytr, Xte, sel) {
  if (length(sel) == 1) { m <- glm(y ~ g, data = data.frame(y = as.numeric(ytr == "Disease"), g = Xtr[, sel]), family = binomial)
    return(as.numeric(predict(m, data.frame(g = Xte[, sel]), type = "response"))) }
  f <- cv.glmnet(Xtr[, sel, drop = FALSE], as.numeric(ytr == "Disease"), alpha = 0, family = "binomial", nfolds = 5)
  as.numeric(predict(f, Xte[, sel, drop = FALSE], s = "lambda.min", type = "response")) }
auc_of <- function(y, p) { ok <- !is.na(p); as.numeric(auc(roc(y[ok], p[ok], levels = c("Control", "Disease"), direction = "<", quiet = TRUE))) }
us <- unique(subj); ulab <- factor(sapply(us, function(u) as.character(yp[subj == u][1])), levels = c("Control", "Disease"))
R2 <- if (QUICK) 1 else 3
aucs <- sapply(seq_len(R2), function(r) { set.seed(700 + r); fo <- createFolds(ulab, k = 5); pred <- rep(NA_real_, length(yp)); selected <- list()
  for (f in fo) { te_sub <- us[f]; te <- which(subj %in% te_sub); tr <- setdiff(seq_along(yp), te)
    sel <- tryCatch(select_genes(Xp[tr, , drop = FALSE], yp[tr])$consensus, error = function(e) character(0)); selected[[length(selected) + 1]] <- sel
    if (length(sel) > 0) pred[te] <- fit_predict(Xp[tr, , drop = FALSE], yp[tr], Xp[te, , drop = FALSE], sel) }
  cat("repeat", r, "- genes selected in each outer fold include the 3 original genes:", sapply(selected, function(s) sum(hub_pn %in% s)), "of 3\n"); auc_of(yp, pred) })
app <- auc_of(yp, fit_predict(Xp, yp, Xp, hub_pn))
cat("\nPNEUMONIA panel (IL2RB, CD96, S100A12): apparent AUC =", round(app, 3), " | subject-grouped nested CV AUC =", round(mean(aucs), 3), "\n")
write_xlsx(list(Asthma_validation = val_as), "results/tables/Asthma_validation_DeLong.xlsx")
cat("\nDone. Please copy the whole console output.\n")
