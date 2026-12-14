# ============================================================
# DOWNSTREAM 5: STRING protein-protein networks of the immune DEGs (same settings as astama.R: STRING v11.5, score >= 400),
# node and edge counts for the figure captions, top-20 genes by degree, and the position of the 13 hub genes.
# Uses the DEG tables from downstream1_overlap_GSEA.R (results/tables/DEG_*_CORRECT.csv). Needs internet (STRING).
# Run: Session > Set Working Directory > Choose Directory (folder with data/ and results/), then Source. 5-15 minutes.
# ============================================================
suppressPackageStartupMessages({library(STRINGdb); library(igraph); library(ggraph); library(ggplot2); library(dplyr); library(writexl); library(patchwork)})
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE); dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
rd <- function(d) read.csv(sprintf("results/tables/DEG_%s_CORRECT.csv", d), stringsAsFactors = FALSE)
imm <- lapply(c(LungCancer = "LungCancer", Asthma = "Asthma", Pneumonia = "Pneumonia"), function(d) { t <- rd(d); t$Gene[t$Immune & t$Status != "NS"] })
hubs <- list(LungCancer = readRDS("data/hub_lc_CORRECT.rds"), Asthma = readRDS("data/hub_as_CORRECT.rds"), Pneumonia = c("IL2RB", "CD96", "S100A12"))
string_db <- STRINGdb$new(version = "11.5", species = 9606, score_threshold = 400, network_type = "full", input_directory = "data/")

build_ppi <- function(genes, name) {
  cat("\n=== PPI:", name, "| immune DEGs:", length(genes), "===\n")
  mapped <- string_db$map(data.frame(Gene = genes, stringsAsFactors = FALSE), "Gene", removeUnmappedRows = TRUE)
  cat("Mapped to STRING:", nrow(mapped), "of", length(genes), "\n")
  it <- string_db$get_interactions(mapped$STRING_id); id2g <- setNames(mapped$Gene, mapped$STRING_id)
  it$a <- id2g[it$from]; it$b <- id2g[it$to]; it <- it[!is.na(it$a) & !is.na(it$b), ]
  g <- simplify(graph_from_data_frame(it[, c("a", "b", "combined_score")], directed = FALSE))
  V(g)$degree <- degree(g); V(g)$betweenness <- betweenness(g, normalized = TRUE)
  nd <- data.frame(Gene = V(g)$name, Degree = V(g)$degree, Betweenness = round(V(g)$betweenness, 4)) %>% arrange(desc(Degree)) %>% mutate(Rank = row_number())
  cat("Network: nodes =", vcount(g), "| edges =", ecount(g), "| isolated immune DEGs (no interaction) =", length(genes) - vcount(g), "\n")
  cat("Top 20 genes by degree:", paste(head(nd$Gene, 20), collapse = ", "), "\n")
  hb <- nd[nd$Gene %in% hubs[[name]], ]; cat("Hub genes of this disease inside the network (degree, rank):\n"); print(hb, row.names = FALSE)
  cat("Hub genes of this disease NOT in the network:", paste(setdiff(hubs[[name]], nd$Gene), collapse = ", "), "\n")
  set.seed(42)
  p <- ggraph(g, layout = "fr") + geom_edge_link(color = "gray70", alpha = 0.6, width = 0.4) +
    geom_node_point(aes(size = degree, color = degree)) + geom_node_text(aes(label = name), size = 3, repel = TRUE) +
    scale_color_gradient(low = "#B5D4F4", high = "#E24B4A") + scale_size_continuous(range = c(2, 10)) + theme_void() +
    labs(title = paste("PPI network of immune DEGs -", name), color = "Degree", size = "Degree")
  ggsave(sprintf("results/figures/PPI_%s_CORRECT.pdf", name), p, width = 10, height = 8)
  ggsave(sprintf("results/figures/PPI_%s_CORRECT.tiff", name), p, width = 10, height = 8, dpi = 300, compression = "lzw")
  list(nodes = nd, n_nodes = vcount(g), n_edges = ecount(g), plot = p) }
res <- lapply(names(imm), function(n) build_ppi(imm[[n]], n)); names(res) <- names(imm)

# ---- Fig 2: the three networks as one figure with panels (a)-(c) ----
fig2 <- (res$LungCancer$plot | res$Asthma$plot | res$Pneumonia$plot) + plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
ggsave("results/figures/Fig2_PPI_CORRECT.tiff", fig2, width = 18, height = 7, dpi = 300, compression = "lzw"); ggsave("results/figures/Fig2_PPI_CORRECT.pdf", fig2, width = 18, height = 7)
cat("\n=== Summary for the figure captions ===\n")
print(data.frame(Disease = names(res), Immune_DEGs = sapply(imm, length), Nodes = sapply(res, `[[`, "n_nodes"), Edges = sapply(res, `[[`, "n_edges")), row.names = FALSE)
write_xlsx(lapply(res, `[[`, "nodes"), "results/tables/PPI_node_tables_CORRECT.xlsx")
cat("\nDone. Figures: results/figures/PPI_*_CORRECT.pdf/.tiff . Please copy the whole console output.\n")
