# ============================================================
# FIGURES C: Fig 6 (GSEA top terms), Fig 7 (ssGSEA boxplots), S1-S3 Figs (GSEA enrichment plots)
# (based on: DOWNSTREAM 4: ssGSEA with a PUBLISHED marker set (MCP-counter, Becht et al. Genome Biol 2016), group tests with BH correction,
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

pk <- c("limma","writexl","pROC","ggplot2","patchwork","readxl")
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
suppressPackageStartupMessages({library(GSVA); library(clusterProfiler); library(org.Hs.eg.db); library(enrichplot)})
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
save_fig <- function(p, name, w, h) { ggsave(sprintf("results/figures/%s.tiff", name), p, width = w, height = h, dpi = 300, compression = "lzw"); ggsave(sprintf("results/figures/%s.pdf", name), p, width = w, height = h) }
ttl <- c(LungCancer = "(a) Lung cancer (GSE19804)", Asthma = "(b) Asthma (GSE74986)", Pneumonia = "(c) Pneumonia (GSE40012)")

# ---------- Fig 7: ssGSEA scores (MCP-counter marker sets from results/tables/Marker_sets_used_MCPcounter.csv) ----------
mk <- read.csv("results/tables/Marker_sets_used_MCPcounter.csv", stringsAsFactors = FALSE); sets_all <- split(mk$Gene, mk$Population)
ssg <- function(E, sets, minsize = 3) { sets <- lapply(sets, function(s) intersect(s, rownames(E))); sets <- sets[sapply(sets, length) >= minsize]; M <- as.matrix(E)
  if ("ssgseaParam" %in% getNamespaceExports("GSVA")) gsva(ssgseaParam(M, sets), verbose = FALSE) else gsva(M, sets, method = "ssgsea", verbose = FALSE) }
tests <- as.data.frame(read_excel("results/tables/ssGSEA_and_neutrophil_CORRECT.xlsx", sheet = "Group_tests"))
box <- function(d) { S <- ssg(D[[d]]$E, sets_all); y <- D[[d]]$y
  df <- data.frame(Score = as.vector(S), Population = rep(rownames(S), ncol(S)), Group = rep(y, each = nrow(S)))
  tt <- tests[tests$Disease == d, ]; lab <- setNames(sprintf("%s\n%s", tt$Population, ifelse(tt$p_BH < 0.001, "***", ifelse(tt$p_BH < 0.01, "**", ifelse(tt$p_BH < 0.05, "*", "ns")))), tt$Population)
  df$Lab <- lab[df$Population]
  ggplot(df, aes(Lab, Score, fill = Group)) + geom_boxplot(outlier.size = 0.6, width = 0.7) + scale_fill_manual(values = c(Control = "#378ADD", Disease = "#E24B4A")) +
    labs(title = ttl[d], x = NULL, y = "ssGSEA score (MCP-counter)") + theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom") }
save_fig(box("LungCancer") + box("Asthma") + box("Pneumonia"), "Fig7_ssGSEA_boxplots_CORRECT", 16, 5.5)

# ---------- GSEA on the complete ranked lists: Fig 6 (top terms) and S1-S3 Figs (enrichment plots) ----------
gsea <- list()
for (d in names(D)) {
  tt <- read.csv(sprintf("results/tables/DEG_%s_CORRECT.csv", d), stringsAsFactors = FALSE); gl <- sort(setNames(tt$t, tt$Gene), decreasing = TRUE); gl <- gl[!duplicated(names(gl))]
  set.seed(2026); gsea[[d]] <- gseGO(geneList = gl, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP", minGSSize = 10, maxGSSize = 500, pvalueCutoff = 0.05, pAdjustMethod = "BH", verbose = FALSE)
  cat(d, ": significant terms =", nrow(as.data.frame(gsea[[d]])), "\n") }
top <- function(d) { r <- as.data.frame(gsea[[d]]); r <- r[order(-abs(r$NES)), ][1:12, ]; r$Description <- factor(r$Description, levels = rev(r$Description))
  ggplot(r, aes(NES, Description, fill = NES > 0)) + geom_col() + scale_fill_manual(values = c("TRUE" = "#E24B4A", "FALSE" = "#378ADD"), guide = "none") +
    labs(title = ttl[d], x = "Normalised enrichment score", y = NULL) + theme_bw(base_size = 9) }
save_fig(top("LungCancer") / top("Asthma") / top("Pneumonia"), "Fig6_GSEA_top_terms_CORRECT", 9, 12)
for (i in seq_along(names(D))) { d <- names(D)[i]; r <- as.data.frame(gsea[[d]]); ids <- r$ID[order(r$p.adjust)][1:3]
  p <- gseaplot2(gsea[[d]], geneSetID = ids, title = sprintf("%s: top three GO Biological Process sets", ttl[d]), pvalue_table = FALSE)
  save_fig(p, sprintf("S%dFig_GSEA_%s_CORRECT", i, d), 9, 7) }
cat("\nDone. Fig 6, Fig 7 and S1-S3 Figs are in results/figures/\n")
