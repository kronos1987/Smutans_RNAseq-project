library(ggplot2)

# Load DESeq2 results
res <- read.csv("max_plot/DESeq2_results_all_genes.csv", row.names = 1)

# Prepare data frame for plotting
res$logPadj <- -log10(res$padj)
res$Significant <- ifelse(res$padj < 0.05 & abs(res$log2FoldChange) > 1, "Significant", "Not Significant")

# Replace infinite values (if any)
res$logPadj[is.infinite(res$logPadj)] <- max(res$logPadj[is.finite(res$logPadj)]) + 1

p <- ggplot(res, aes(x = log2FoldChange, y = logPadj, color = Significant)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("gray", "red")) +
  labs(title = "Volcano Plot of DESeq2 Results",
       x = "log2 Fold Change",
       y = "-log10 Adjusted p-value") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "top")

print(p)

ggsave("max_plot/DESeq2_volcano_plot.png", plot = p, width = 8, height = 6, dpi = 300)
