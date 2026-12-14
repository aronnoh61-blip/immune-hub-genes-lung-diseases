# ============================================================
# TRUE external validation of the 3 pneumonia hub genes in GSE65682,
# plus a specificity test (pneumonia vs other ICU sepsis).
# Run: Session > Set Working Directory > Choose Directory (same folder as before), then Source.
# Send me the full console output.
# ============================================================
for (p in c("GEOquery", "pROC")) if (!requireNamespace(p, quietly = TRUE)) stop("install ", p)
library(GEOquery); library(pROC)
options(timeout = 900); dir.create("data", showWarnings = FALSE)

g  <- getGEO("GSE65682", GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = "data/")[[1]]
pd <- pData(g); ft <- fData(g); e <- exprs(g)
if (max(e, na.rm = TRUE) > 30) e <- log2(e + 1)
cat("Feature-data columns:\n"); print(colnames(ft))
symcol <- intersect(c("Gene Symbol", "GENE_SYMBOL", "Symbol", "gene_symbol", "Gene symbol"), colnames(ft))[1]
if (is.na(symcol)) stop("No gene-symbol column found - send me the column list above")
cat("Using symbol column:", symcol, "\n")

grp <- rep(NA_character_, ncol(e))
hv <- pd[["icu_acquired_infection:ch1"]]; pn <- pd[["pneumonia diagnoses:ch1"]]; ab <- pd[["abdominal_sepsis_and_controls:ch1"]]
grp[hv %in% "healthy"] <- "Healthy"
grp[pn %in% "cap"]     <- "CAP"
grp[pn %in% "hap"]     <- "HAP"
grp[pn %in% "no-cap"]  <- "ICU_noCAP"
grp[ab %in% "abdo_s"]  <- "Abdominal_sepsis"
cat("\nGroup sizes:\n"); print(table(grp, useNA = "ifany"))

probes <- function(gene) which(sapply(strsplit(as.character(ft[[symcol]]), " */// *"), function(s) gene %in% trimws(s)))
genes  <- c("IL2RB", "CD96", "S100A12")
cmp <- list(c("Healthy", "CAP"), c("Healthy", "HAP"), c("ICU_noCAP", "CAP"), c("Abdominal_sepsis", "CAP"))

out <- do.call(rbind, lapply(genes, function(gn) {
  p <- probes(gn); if (!length(p)) return(data.frame(Gene = gn, Comparison = "no probe found"))
  x <- colMeans(e[p, , drop = FALSE])
  do.call(rbind, lapply(cmp, function(cc) {
    keep <- grp %in% cc
    r  <- roc(factor(grp[keep], levels = cc), x[keep], direction = "auto", quiet = TRUE)
    ci <- ci.auc(r, method = "delong")
    data.frame(Gene = gn, Comparison = paste(cc[1], "vs", cc[2]), n_control = sum(grp[keep] == cc[1]), n_case = sum(grp[keep] == cc[2]),
               AUC = round(as.numeric(auc(r)), 3), CI_low = round(ci[1], 3), CI_high = round(ci[3], 3),
               median_control = round(median(x[keep][grp[keep] == cc[1]]), 2), median_case = round(median(x[keep][grp[keep] == cc[2]]), 2))
  })) }))
print(out, row.names = FALSE)
write.csv(out, "GSE65682_validation_AUCs.csv", row.names = FALSE)
cat("\nDone. Please copy the whole console output.\n")
