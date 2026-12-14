# ============================================================
# DOWNSTREAM 4: ssGSEA with a PUBLISHED marker set (MCP-counter, Becht et al. Genome Biol 2016), group tests with BH correction,
# hub-gene vs cell-score correlations (hub gene removed from its own signature), neutrophil adjustment for the pneumonia genes
# Rebuilds the discovery data from GEO with the SAME steps as astama.R
# (log2 check -> quantile normalisation -> first probe per gene symbol -> limma -> immune DEGs
#  -> LASSO + Random Forest + SVM-RFE -> consensus >= 2 of 3).
# Candidate pool = union of immune DEGs of the three diseases (as in the final astama.R run).
# Run: Session > Set Working Directory > Choose Directory (folder that has data/), then Source.
# Needs internet (GitHub for the marker file) and the GSVA package. About 10-20 minutes. Send me the console output.
# ============================================================
QUICK <- FALSE   # final setting (more subsamples and repeats; slower)
B <- if (QUICK) 20 else 100        # subsamples for stability
K <- 5; R <- if (QUICK) 1 else 3   # outer folds and repeats for nested CV
LFC <- 0.5                         # |log2FC| threshold used in the Methods

pk <- c("limma","writexl","pROC")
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



if (!requireNamespace("GSVA", quietly = TRUE)) BiocManager::install("GSVA")
suppressPackageStartupMessages(library(GSVA)); dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

# ---------- 1. marker genes: MCP-counter (Becht et al. 2016), downloaded from the authors' GitHub ----------
u <- "https://raw.githubusercontent.com/ebecht/MCPcounter/master/Signatures/genes.txt"
mk <- tryCatch(read.table(u, sep = "\t", header = TRUE, stringsAsFactors = FALSE, colClasses = "character", check.names = FALSE, quote = "", comment.char = ""), error = function(e) NULL)
if (is.null(mk)) stop("Could not download the MCP-counter marker file. Check the internet and try again.")
mk[] <- lapply(mk, function(x) trimws(gsub("[\"']", "", x))); colnames(mk) <- gsub("[\"']", "", colnames(mk))   # the file contains quote characters; remove them
gcol <- grep("HUGO", colnames(mk), value = TRUE)[1]; pcol <- grep("population|Denomination", colnames(mk), value = TRUE, ignore.case = TRUE)[1]
sets_all <- split(mk[[gcol]], mk[[pcol]]); sets_all <- lapply(sets_all, function(x) unique(x[x != ""]))
cat("Marker sets (cell populations and number of genes):\n"); print(sapply(sets_all, length))
write.csv(data.frame(Population = rep(names(sets_all), sapply(sets_all, length)), Gene = unlist(sets_all), Source = "MCP-counter, Becht et al. Genome Biology 2016;17:218"), "results/tables/Marker_sets_used_MCPcounter.csv", row.names = FALSE)

ssg <- function(E, sets, minsize = 3) {
  sets <- lapply(sets, function(s) intersect(s, rownames(E))); sets <- sets[sapply(sets, length) >= minsize]
  if (length(sets) == 0) return(NULL)
  M <- as.matrix(E)
  if ("ssgseaParam" %in% getNamespaceExports("GSVA")) gsva(ssgseaParam(M, sets), verbose = FALSE) else gsva(M, sets, method = "ssgsea", verbose = FALSE) }

hubs <- list(LungCancer = readRDS("data/hub_lc_CORRECT.rds"), Asthma = readRDS("data/hub_as_CORRECT.rds"), Pneumonia = c("IL2RB", "CD96", "S100A12"))
cat("\nMarker genes found in each dataset per population (populations with < 3 genes are not scored):\n")
print(sapply(D, function(d) sapply(sets_all, function(x) length(intersect(x, rownames(d$E))))))
scores <- lapply(D, function(d) ssg(d$E, sets_all))
if (any(sapply(scores, is.null))) stop("No marker set has 3 or more genes in the data - send me the first lines of this output (marker sets and sizes).")

# ---------- 2. case-versus-control tests per cell population (Wilcoxon, BH within each disease) ----------
tests <- do.call(rbind, lapply(names(D), function(d) { S <- scores[[d]]; y <- D[[d]]$y
  r <- do.call(rbind, lapply(rownames(S), function(cp) data.frame(Disease = d, Population = cp, Median_control = round(median(S[cp, y == "Control"]), 3), Median_disease = round(median(S[cp, y == "Disease"]), 3),
        p = wilcox.test(S[cp, y == "Disease"], S[cp, y == "Control"])$p.value)))
  r$p_BH <- p.adjust(r$p, method = "BH"); r$p <- signif(r$p, 3); r$p_BH <- signif(r$p_BH, 3); r }))
cat("\nSS-GSEA scores, disease versus control (Wilcoxon; BH-adjusted p):\n"); print(tests, row.names = FALSE)

# ---------- 3. hub gene versus cell score, hub removed from its own signature (no circularity) ----------
cors <- do.call(rbind, lapply(names(D), function(d) { E <- D[[d]]$E; S <- scores[[d]]
  do.call(rbind, lapply(intersect(hubs[[d]], rownames(E)), function(g) { x <- as.numeric(E[g, ])
    do.call(rbind, lapply(rownames(S), function(cp) { s <- S[cp, ]
      if (g %in% sets_all[[cp]]) { sc <- ssg(E, setNames(list(setdiff(sets_all[[cp]], g)), cp), minsize = 2)
        if (is.null(sc)) return(data.frame(Disease = d, Hub = g, Population = cp, rho = NA, p = NA, hub_was_in_signature = TRUE)); s <- sc[1, ] }
      ct <- suppressWarnings(cor.test(x, as.numeric(s), method = "spearman", exact = FALSE))
      data.frame(Disease = d, Hub = g, Population = cp, rho = round(unname(ct$estimate), 2), p = ct$p.value, hub_was_in_signature = g %in% sets_all[[cp]]) })) })) }))
cors$p_BH <- signif(ave(cors$p, cors$Disease, FUN = function(p) { q <- rep(NA_real_, length(p)); k <- !is.na(p); q[k] <- p.adjust(p[k], "BH"); q }), 3); cors$p <- signif(cors$p, 3)
cat("\nHub gene versus cell-score correlations (Spearman; hub gene removed from its own signature). Strongest 25 by |rho|:\n")
print(head(cors[order(-abs(cors$rho)), ], 25), row.names = FALSE, na.print = "NA")
cat("\nHub genes that were part of a marker signature:\n"); print(unique(cors[cors$hub_was_in_signature, c("Disease", "Hub", "Population")]), row.names = FALSE)

# ---------- 4. pneumonia genes: are they just neutrophil abundance? (GSE40012, Day 1 only: one sample per person) ----------
g40 <- getGEO("GSE40012", GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = "data/")[[1]]; p40 <- pData(g40); s40 <- p40$source_name_ch1
k40 <- grepl("bacterial pneumonia|influenza A pneumonia|healthy control", s40, ignore.case = TRUE) & !grepl("mixed", s40, ignore.case = TRUE)
d1 <- which(grepl("Day_1", s40[k40])); Ep <- D$Pneumonia$E[, d1]; yp <- D$Pneumonia$y[d1]; sex <- factor(p40[k40, ][["gender:ch1"]][d1])
if (!"Neutrophils" %in% rownames(scores$Pneumonia)) stop("The Neutrophils marker set has fewer than 3 genes in this dataset - send me the marker-set sizes printed above.")
Sp <- scores$Pneumonia[, d1]; neu <- as.numeric(Sp["Neutrophils", ]); cat("\nDay-1 samples:", table(yp), " | sexes:", table(sex), "\n")
cat("Neutrophil score: AUC for disease =", round(as.numeric(auc(roc(yp, neu, levels = c("Control", "Disease"), direction = "auto", quiet = TRUE))), 3), "\n")
adj <- do.call(rbind, lapply(hubs$Pneumonia, function(g) { x <- as.numeric(Ep[g, ]); res <- resid(lm(x ~ neu + sex))
  m <- glm(I(yp == "Disease") ~ x + neu + sex, family = binomial)
  data.frame(Gene = g, AUC_gene = round(as.numeric(auc(roc(yp, x, levels = c("Control", "Disease"), direction = "auto", quiet = TRUE))), 3),
             AUC_after_removing_neutrophil_and_sex = round(as.numeric(auc(roc(yp, res, levels = c("Control", "Disease"), direction = "auto", quiet = TRUE))), 3),
             rho_with_neutrophil_score = round(cor(x, neu, method = "spearman"), 2), P_gene_in_logistic_model_with_neutrophil = signif(summary(m)$coefficients["x", 4], 3)) }))
cat("\nPneumonia hub genes adjusted for neutrophil score (and sex), Day 1 only:\n"); print(adj, row.names = FALSE)
write_xlsx(list(Group_tests = tests, Hub_cell_correlations = cors, Neutrophil_adjustment = adj, Marker_sets = data.frame(Population = rep(names(sets_all), sapply(sets_all, length)), Gene = unlist(sets_all))), "results/tables/ssGSEA_and_neutrophil_CORRECT.xlsx")
cat("\nDone. Please copy the whole console output.\n")
