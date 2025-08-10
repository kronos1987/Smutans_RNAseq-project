# Plot KEGG pathway enrichment barplot and save as PNG

library(ggplot2)

pathways <- data.frame(
  Pathway = c("Two-component system", "Quorum sensing"),
  ID = c("smu02020", "smu02024"),
  GeneRatio = c(3/3, 2/3),
  p.adjust = c(0.00095, 0.024)
)

pathways$Pathway <- factor(pathways$Pathway, levels = pathways$Pathway[order(pathways$p.adjust)])

p <- ggplot(pathways, aes(x = GeneRatio, y = Pathway)) +
  geom_bar(stat = "identity", fill = "#1F78B4") +
  geom_text(aes(label = paste0("p = ", signif(p.adjust, 3))), hjust = -0.1, size = 5) +
  labs(title = "KEGG Pathway Enrichment Analysis",
       x = "Gene Ratio",
       y = "Pathway") +
  theme_minimal(base_size = 14) +
  xlim(0, 1)

print(p)

ggsave("max_plot/KEGG_pathway_enrichment_figure7.png", plot = p,
       width = 8, height = 5, dpi = 300)
