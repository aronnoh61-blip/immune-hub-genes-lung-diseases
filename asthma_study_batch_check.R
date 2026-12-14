# ============================================================
# Is the asthma signal confounded by study? In GSE74986 healthy and MODERATE asthma come from the MAST study,
# SEVERE asthma from the BOBCAT study. This compares the 5 asthma hub genes in three contrasts.
# Quick (2-3 minutes). Run: Session > Set Working Directory > Choose Directory (folder with data/), then Source.
# ============================================================
for (p in c("limma", "pROC")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({library(GEOquery); library(limma); library(pROC)})
g <- getGEO("GSE74986", GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = "data/")[[1]]; pd <- pData(g)
e <- exprs(g); if (max(e, na.rm = TRUE) > 30) e <- log2(e + 1); e <- normalizeBetweenArrays(e, method = "quantile")
sym <- trimws(gsub("\\s*///.*", "", as.character(fData(g)[["GENE_SYMBOL"]]))); ok <- !is.na(sym) & sym != ""
e <- e[ok, ]; rownames(e) <- sym[ok]; e <- e[!duplicated(rownames(e)), ]
s <- toupper(pd$source_name_ch1); grp <- ifelse(grepl("HEALTHY", s), "Healthy", ifelse(grepl("SEVERE", s), "Severe", ifelse(grepl("MODERATE", s), "Moderate", NA)))
cat("Groups:\n"); print(table(grp, useNA = "ifany"))
hubs <- c("CASP1", "MCL1", "JAK2", "HAVCR2", "IL13RA1")
one <- function(a, b, gn) { k <- grp %in% c(a, b); r <- roc(factor(grp[k], levels = c(a, b)), as.numeric(e[gn, k]), direction = "auto", quiet = TRUE); round(as.numeric(auc(r)), 3) }
out <- data.frame(Gene = hubs,
  Moderate_vs_Healthy_MAST = sapply(hubs, function(gn) one("Healthy", "Moderate", gn)),
  Severe_vs_Healthy_BOBCAT_vs_MAST = sapply(hubs, function(gn) one("Healthy", "Severe", gn)),
  Severe_vs_Moderate_asthma_only = sapply(hubs, function(gn) one("Moderate", "Severe", gn)))
print(out, row.names = FALSE)
cat("\nIf 'Severe vs Moderate' AUCs are high, severe and moderate samples differ strongly (study batch or severity), so the pooled asthma-versus-healthy result may be study-confounded.\nDone. Please copy the whole console output.\n")
