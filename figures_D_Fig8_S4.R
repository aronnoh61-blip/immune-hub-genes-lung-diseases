# ============================================================
# FIGURES D: Fig 8 (consensus genes and clinically developed agents) and S4 Fig (TRRUST transcription factors)
# Needs: data/hub_lc_CORRECT.rds, data/hub_as_CORRECT.rds and internet (TRRUST file from grnpedia.org). About 2 minutes.
# Run: Session > Set Working Directory > Choose Directory (folder with data/ and results/), then Source.
# ============================================================
pk <- c("ggplot2", "ggraph", "igraph", "dplyr", "tidyr"); for (p in pk) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages(for (p in pk) library(p, character.only = TRUE))
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE); dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
save_fig <- function(p, name, w, h) { ggsave(sprintf("results/figures/%s.tiff", name), p, width = w, height = h, dpi = 300, compression = "lzw"); ggsave(sprintf("results/figures/%s.pdf", name), p, width = w, height = h) }
hubs <- list(LungCancer = readRDS("data/hub_lc_CORRECT.rds"), Asthma = readRDS("data/hub_as_CORRECT.rds"), Pneumonia = c("IL2RB", "CD96", "S100A12"))
dirn <- c(CFD = "Lower", `HLA-E` = "Lower", ICAM2 = "Lower", MIF = "Higher", PECAM1 = "Lower", CASP1 = "Lower", MCL1 = "Lower", IL2RB = "Lower", CD96 = "Lower", S100A12 = "Higher")  # direction in the disease of selection (logFC sign)

# ---------- Fig 8: genes and agents (from Table 3; status checked in 2026) ----------
ag <- data.frame(Gene = c("MIF","MIF","CFD","HLA-E","CASP1","MCL1","IL2RB","CD96"),
                 Agent = c("Ibudilast","Imalumab","Danicopan","Monalizumab","Belnacasan","AMG-176 / AZD5991 / S64315","Aldesleukin","GSK6097608"),
                 Link = c("direct","direct","direct","indirect","direct","direct","indirect","direct"),
                 Status = c("Clinical trials","Clinical trials","FDA approved (other indication)","Clinical trials","Clinical trials","Clinical trials","FDA approved (other indication)","Clinical trials"), stringsAsFactors = FALSE)
allg <- unique(c(unlist(hubs))); noag <- setdiff(allg, ag$Gene)
edges <- ag[, c("Gene","Agent","Link")]
nodes <- rbind(data.frame(name = allg, type = "Gene", fill = dirn[allg]), data.frame(name = unique(ag$Agent), type = "Agent", fill = ag$Status[match(unique(ag$Agent), ag$Agent)]))
g <- graph_from_data_frame(edges, directed = FALSE, vertices = nodes); set.seed(7)
p8 <- ggraph(g, layout = "fr") + geom_edge_link(aes(linetype = Link), color = "grey40") + scale_edge_linetype_manual(values = c(direct = "solid", indirect = "dashed")) +
  geom_node_point(aes(shape = type, fill = fill), size = 6, stroke = 1) + scale_shape_manual(values = c(Gene = 21, Agent = 22)) +
  scale_fill_manual(values = c(Higher = "#E24B4A", Lower = "#378ADD", `Clinical trials` = "#F2A93B", `FDA approved (other indication)` = "#4CAF50")) +
  geom_node_text(aes(label = name), repel = TRUE, size = 3.2, box.padding = 0.9, point.padding = 0.6) + guides(fill = guide_legend(override.aes = list(shape = 21, size = 5))) + theme_void() + labs(fill = NULL, shape = NULL, edge_linetype = "Targeting",
  caption = paste("No clinical-stage agent identified for:", paste(noag, collapse = ", ")))
save_fig(p8, "Fig8_drug_network_CORRECT", 10, 7)

# ---------- S4 Fig: transcription factors (TRRUST v2) ----------
u <- "https://www.grnpedia.org/trrust/data/trrust_rawdata.human.tsv"
tr <- tryCatch(read.delim(u, header = FALSE, col.names = c("TF", "Target", "Mode", "PMID"), stringsAsFactors = FALSE), error = function(e) NULL)
if (is.null(tr)) { cat("Could not download TRRUST; download", u, "manually, save as data/trrust_rawdata.human.tsv and run again.\n")
  if (file.exists("data/trrust_rawdata.human.tsv")) tr <- read.delim("data/trrust_rawdata.human.tsv", header = FALSE, col.names = c("TF", "Target", "Mode", "PMID"), stringsAsFactors = FALSE) }
if (!is.null(tr)) {
  sel <- tr[tr$Target %in% allg, ]; sel <- sel[!duplicated(sel[, c("TF","Target")]), ]; write.csv(sel, "results/tables/TRRUST_relationships_consensus_genes.csv", row.names = FALSE)
  cat("TF-gene relationships found:", nrow(sel), " | genes with at least one TF:", length(unique(sel$Target)), "of", length(allg), "\n")
  tfn <- sort(table(sel$TF), decreasing = TRUE); cat("TFs regulating the most consensus genes:\n"); print(head(tfn, 10))
  keep <- names(tfn)[tfn >= 2]; if (length(keep) < 5) keep <- names(head(tfn, 15)); sel2 <- sel[sel$TF %in% keep, ]
  sel2$Mode <- factor(sel2$Mode, levels = c("Activation", "Repression", "Unknown"))
  pS4 <- ggplot(sel2, aes(Target, TF, color = Mode)) + geom_point(size = 4) + scale_color_manual(values = c(Activation = "#4CAF50", Repression = "#E24B4A", Unknown = "grey55"), drop = FALSE) +
    labs(x = NULL, y = NULL, title = "Transcription factors reported to regulate the consensus genes (TRRUST v2)") + theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_fig(pS4, "S4Fig_TF_dotplot_CORRECT", 8, max(4, 0.3 * length(keep) + 2)) }
cat("\nDone. Fig 8 and S4 Fig are in results/figures/. Please copy the whole console output.\n")
