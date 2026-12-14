# ============================================================
# DOWNSTREAM 3 (fast, no GEO download): uses the DEG tables written by downstream1_overlap_GSEA.R
#  (a) logFC and adjusted P of every hub gene in all three diseases
#  (b) direction of the 4 genes that are immune DEGs in all three diseases
#  (c) GO BP and KEGG enrichment of the 13 hub genes with the CORRECT background (the candidate pool)
# Needs: results/tables/DEG_LungCancer_CORRECT.csv, DEG_Asthma_CORRECT.csv, DEG_Pneumonia_CORRECT.csv and data/hub_lc_CORRECT.rds
# Run: Session > Set Working Directory > Choose Directory (folder with data/ and results/), then Source. 2-5 minutes (KEGG needs internet).
# ============================================================
suppressPackageStartupMessages({library(clusterProfiler); library(org.Hs.eg.db); library(writexl)})
rd <- function(d) read.csv(sprintf("results/tables/DEG_%s_CORRECT.csv", d), stringsAsFactors = FALSE)
T3 <- list(LungCancer = rd("LungCancer"), Asthma = rd("Asthma"), Pneumonia = rd("Pneumonia"))
hubs <- list(LungCancer = readRDS("data/hub_lc_CORRECT.rds"),
             Asthma = readRDS("data/hub_as_CORRECT.rds"), Pneumonia = c("IL2RB", "CD96", "S100A12"))
cat("Hub genes:\n"); print(hubs)
allh <- unlist(hubs); names(allh) <- NULL

# ---- (a) hub gene x disease table ----
get <- function(g, d) { r <- T3[[d]][T3[[d]]$Gene == g, ]; if (nrow(r) == 0) c(NA, NA) else c(round(r$logFC[1], 2), signif(r$adj.P.Val[1], 3)) }
tab <- do.call(rbind, lapply(allh, function(g) { x <- unlist(lapply(names(T3), function(d) get(g, d)))
  data.frame(Gene = g, Hub_in = paste(names(hubs)[sapply(hubs, function(h) g %in% h)], collapse = "+"),
             LC_logFC = x[1], LC_adjP = x[2], AS_logFC = x[3], AS_adjP = x[4], PN_logFC = x[5], PN_adjP = x[6]) }))
cat("\n(a) Hub genes: log2FC and adjusted P in each disease (LC = lung cancer, AS = asthma, PN = pneumonia):\n"); print(tab, row.names = FALSE)

# ---- (b) the 4 immune DEGs shared by all three diseases: direction ----
sh <- c("NKG7", "TLR4", "CD27", "IL1R2")
dirtab <- do.call(rbind, lapply(sh, function(g) { x <- unlist(lapply(names(T3), function(d) get(g, d)))
  data.frame(Gene = g, LC_logFC = x[1], AS_logFC = x[3], PN_logFC = x[5], Same_direction_in_all_three = length(unique(sign(c(x[1], x[3], x[5])))) == 1) }))
cat("\n(b) Genes that are immune DEGs in all three diseases:\n"); print(dirtab, row.names = FALSE)

# ---- (c) enrichment of the 13 hub genes; background = candidate pool (union of immune DEGs) ----
pool <- unique(unlist(lapply(T3, function(t) t$Gene[t$Immune & t$Status != "NS"])))
cat("\nCandidate pool (background):", length(pool), " genes | hub genes:", length(allh), "\n")
ent <- bitr(allh, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db); uni <- bitr(pool, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
cat("Hub genes with Entrez IDs:", nrow(ent), "of", length(allh), "| background genes with Entrez IDs:", nrow(uni), "\n")
ego <- enrichGO(gene = ent$ENTREZID, universe = uni$ENTREZID, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
kk <- tryCatch(enrichKEGG(gene = ent$ENTREZID, universe = uni$ENTREZID, organism = "hsa", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2), error = function(e) NULL)
go_df <- as.data.frame(ego); cat("\nGO BP terms (BH-adjusted p < 0.05) with the pool as background:", nrow(go_df), "\n")
if (nrow(go_df) > 0) print(head(go_df[, c("Description", "Count", "p.adjust", "geneID")], 10), row.names = FALSE)
kegg_df <- if (is.null(kk)) data.frame() else as.data.frame(setReadable(kk, org.Hs.eg.db, "ENTREZID")); cat("\nKEGG pathways (BH-adjusted p < 0.05) with the pool as background:", nrow(kegg_df), "\n")
if (nrow(kegg_df) > 0) print(head(kegg_df[, c("Description", "Count", "p.adjust", "geneID")], 10), row.names = FALSE)
# for comparison: the SAME genes against the default whole-genome background (what astama.R did)
kk0 <- tryCatch(enrichKEGG(gene = ent$ENTREZID, organism = "hsa", pvalueCutoff = 0.05), error = function(e) NULL)
cat("\nFor comparison, KEGG with the default whole-genome background:", if (is.null(kk0)) NA else nrow(as.data.frame(kk0)), "pathways\n")
if (!is.null(kk0) && nrow(as.data.frame(kk0)) > 0) print(head(as.data.frame(setReadable(kk0, org.Hs.eg.db, "ENTREZID"))[, c("Description", "Count", "p.adjust", "geneID")], 8), row.names = FALSE)
write_xlsx(list(Hub_by_disease = tab, Shared4_direction = dirtab, GO_BP = go_df, KEGG = kegg_df), "results/tables/Hub_tables_enrichment_CORRECT.xlsx")
cat("\nDone. Please copy the whole console output.\n")
