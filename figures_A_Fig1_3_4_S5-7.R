# ============================================================
# FIGURES A: Fig 1 (volcano), Fig 3 (heatmaps), Fig 4 (ROC), S5-S7 Figs (consensus gene vs immune-cell correlation)
# Rebuilds the discovery data from GEO with the SAME steps as astama.R
# (log2 check -> quantile normalisation -> first probe per gene symbol -> limma -> immune DEGs
#  -> LASSO + Random Forest + SVM-RFE -> consensus >= 2 of 3).
# Candidate pool = union of immune DEGs of the three diseases (as in the final astama.R run).
# Run: Session > Set Working Directory > Choose Directory (folder that has data/), then Source.
# Needs the tables written by downstream1 and downstream4 (results/tables/DEG_*_CORRECT.csv, ssGSEA_and_neutrophil_CORRECT.xlsx).
# Output: results/figures/*.tiff (300 dpi) and *.pdf. About 5 minutes.
# ============================================================
QUICK <- FALSE   # final setting (more subsamples and repeats; slower)
B <- if (QUICK) 20 else 100        # subsamples for stability
K <- 5; R <- if (QUICK) 1 else 3   # outer folds and repeats for nested CV
LFC <- 0.5                         # |log2FC| threshold used in the Methods

pk <- c("limma","writexl","pROC","ggplot2","ggrepel","pheatmap","patchwork","readxl","gridExtra")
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



dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
save_fig <- function(p, name, w, h) { ggsave(sprintf("results/figures/%s.tiff", name), p, width = w, height = h, dpi = 300, compression = "lzw"); ggsave(sprintf("results/figures/%s.pdf", name), p, width = w, height = h) }
hubs <- list(LungCancer = readRDS("data/hub_lc_CORRECT.rds"), Asthma = readRDS("data/hub_as_CORRECT.rds"), Pneumonia = c("IL2RB", "CD96", "S100A12"))
allhub <- unlist(hubs)
ttl <- c(LungCancer = "(a) Lung cancer (GSE19804)", Asthma = "(b) Asthma (GSE74986)", Pneumonia = "(c) Pneumonia (GSE40012)")

# ================= Fig 1: volcano plots =================
volc <- function(d) {
  t <- read.csv(sprintf("results/tables/DEG_%s_CORRECT.csv", d), stringsAsFactors = FALSE); t$nlp <- -log10(pmax(t$adj.P.Val, 1e-300))
  t$lab_top <- ifelse(t$Gene %in% head(t$Gene[order(t$adj.P.Val)], 10) & !(t$Gene %in% hubs[[d]]), t$Gene, NA); t$lab_hub <- ifelse(t$Gene %in% hubs[[d]], t$Gene, NA); t$isc <- t$Gene %in% hubs[[d]]
  ggplot(t, aes(logFC, nlp, color = Status)) + geom_point(size = 0.8, alpha = 0.6) + geom_point(data = t[t$isc, ], shape = 21, size = 3, stroke = 1, fill = NA, color = "black") +
    geom_text_repel(aes(label = lab_top), size = 2.6, max.overlaps = 40, color = "grey30", na.rm = TRUE) +
    geom_text_repel(aes(label = lab_hub), size = 3.4, fontface = "bold", max.overlaps = Inf, color = "black", box.padding = 0.9, point.padding = 0.4, min.segment.length = 0, force = 3, na.rm = TRUE) +
    scale_color_manual(values = c(Up = "#E24B4A", Down = "#378ADD", NS = "grey75")) +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey50") + geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
    labs(title = sprintf("%s: %d up, %d down", ttl[d], sum(t$Status == "Up"), sum(t$Status == "Down")), x = expression(log[2]~"fold change"), y = expression(-log[10]~"adjusted p")) + theme_bw(base_size = 11) + theme(legend.position = "none") }
save_fig(volc("LungCancer") + volc("Asthma") + volc("Pneumonia"), "Fig1_volcano_CORRECT", 15, 5)

# ================= Fig 3: expression heatmaps of the consensus genes =================
hm <- function(d, title) {
  E <- D[[d]]$E[hubs[[d]], , drop = FALSE]; y <- D[[d]]$y; ann <- data.frame(Group = y, row.names = colnames(E))
  ord <- order(y); E <- E[, ord]; ann <- ann[ord, , drop = FALSE]
  p <- pheatmap(E, scale = "row", cluster_cols = FALSE, cluster_rows = TRUE, clustering_method = "ward.D2", annotation_col = ann, show_colnames = FALSE, main = title, silent = TRUE,
                annotation_colors = list(Group = c(Control = "#378ADD", Disease = "#E24B4A")), fontsize = 9, border_color = NA)
  patchwork::wrap_elements(p$gtable) }
save_fig(hm("LungCancer", ttl["LungCancer"]) + hm("Asthma", ttl["Asthma"]) + hm("Pneumonia", ttl["Pneumonia"]), "Fig3_heatmaps_CORRECT", 15, 4.5)

# ================= Fig 4: ROC curves and training versus validation AUC =================
roc_panel <- function(d, title) {
  E <- D[[d]]$E; y <- D[[d]]$y; cur <- list()
  for (g in hubs[[d]]) { r <- roc(y, as.numeric(E[g, ]), levels = c("Control", "Disease"), direction = "auto", quiet = TRUE)
    cur[[g]] <- data.frame(Gene = sprintf("%s (AUC %.3f)", g, as.numeric(auc(r))), FPR = 1 - r$specificities, TPR = r$sensitivities) }
  ggplot(do.call(rbind, cur), aes(FPR, TPR, color = Gene)) + geom_line(linewidth = 0.9) + geom_abline(linetype = "dashed", color = "grey60") + coord_equal() +
    labs(title = title, x = "1 - specificity", y = "Sensitivity", color = NULL) + theme_bw(base_size = 11) + theme(legend.position = c(0.68, 0.22), legend.background = element_rect(fill = "white", color = NA)) }
auc_tab <- data.frame(
  Disease = rep(c("Lung cancer", "Asthma", "Pneumonia"), c(5, 2, 3)),
  Gene = c("CFD", "HLA-E", "ICAM2", "MIF", "PECAM1", "CASP1", "MCL1", "IL2RB", "CD96", "S100A12"),
  Training = c(0.943, 0.942, 0.940, 0.907, 0.938,  0.940, 0.937,  0.999, 0.998, 0.994),
  Validation = c(0.997, 0.992, 0.907, 0.974, 0.920,  0.380, 0.294,  1.000, 0.995, 0.998))
# values: lung cancer validation = GSE30219 (direction fixed from training); asthma validation = GSE41861 bronchial (direction fixed from training);
# pneumonia validation = GSE65682, healthy controls versus community-acquired pneumonia. Training: GSE19804, GSE74986, GSE40012 (apparent AUC).
long <- rbind(data.frame(auc_tab[, 1:2], Set = "Training (apparent)", AUC = auc_tab$Training), data.frame(auc_tab[, 1:2], Set = "External validation", AUC = auc_tab$Validation))
long$Gene <- factor(long$Gene, levels = auc_tab$Gene); long$Disease <- factor(long$Disease, levels = c("Lung cancer", "Asthma", "Pneumonia")); long$Set <- factor(long$Set, levels = c("Training (apparent)", "External validation"))
pd <- ggplot(long, aes(Gene, AUC, fill = Set)) + geom_col(position = position_dodge(0.8), width = 0.75) + geom_hline(yintercept = 0.5, linetype = "solid", color = "grey40") + geom_hline(yintercept = 0.7, linetype = "dashed", color = "grey40") +
  facet_grid(. ~ Disease, scales = "free_x", space = "free_x") + scale_fill_manual(values = c("Training (apparent)" = "#378ADD", "External validation" = "#E24B4A")) +
  coord_cartesian(ylim = c(0, 1.02)) + labs(title = "(d) Training and external validation AUC (direction fixed from training; AUC < 0.5 = opposite direction)", x = NULL, y = "AUC", fill = NULL) +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
save_fig((roc_panel("LungCancer", ttl["LungCancer"]) | roc_panel("Asthma", ttl["Asthma"]) | roc_panel("Pneumonia", ttl["Pneumonia"])) / pd + plot_layout(heights = c(1, 0.75)), "Fig4_ROC_CORRECT", 15, 11)

# ================= S5-S7 Figs: consensus gene versus immune-cell score (Spearman; from downstream4) =================
cr <- as.data.frame(read_excel("results/tables/ssGSEA_and_neutrophil_CORRECT.xlsx", sheet = "Hub_cell_correlations"))
star <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ""))))
for (i in seq_along(names(hubs))) { d <- names(hubs)[i]; z <- cr[cr$Disease == d & cr$Hub %in% hubs[[d]], ]; z$Hub <- factor(z$Hub, levels = rev(hubs[[d]]))
  p <- ggplot(z, aes(Population, Hub, fill = rho)) + geom_tile(color = "white") + geom_text(aes(label = sprintf("%.2f%s", rho, star(p_BH))), size = 3) +
    scale_fill_gradient2(low = "#378ADD", mid = "white", high = "#E24B4A", limits = c(-1, 1)) + labs(x = NULL, y = NULL, fill = "Spearman rho", title = sprintf("%s: consensus gene versus MCP-counter ssGSEA score (* BH p < 0.05, ** < 0.01, *** < 0.001)", d)) +
    theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
  save_fig(p, sprintf("S%dFig_%s_correlation_CORRECT", 4 + i, d), 9, 3 + 0.4 * length(hubs[[d]])) }
cat("\nDone. Figures are in results/figures/ : Fig1, Fig3, Fig4 and S5-S7 (tiff and pdf).\n")
