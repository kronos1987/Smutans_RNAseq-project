library(DESeq2)
library(pheatmap)
library(RColorBrewer)

# Load DESeq2 results
res <- read.csv("max_plot/DESeq2_results_all_genes.csv", row.names = 1)

# MA-plot
plotMA(res, main = "MA-Plot", ylim = c(-5, 5))

# Prepare normalized counts for heatmap
# فرض می‌کنیم dds در محیط بارگذاری است؛ اگر نیست بارگذاری کن یا دایرکتوری درست بده
load("dds_object.RData") # اگر ذخیره کردی قبلاً؛ اگر نه کد زیر رو اجرا کن
# dds <- DESeqDataSetFromMatrix(...)

normCounts <- counts(dds, normalized = TRUE)

# Select top 30 most significant genes
topGenes <- rownames(head(res[order(res$padj), ], 30))

mat <- normCounts[topGenes, ]
mat <- log2(mat + 1)

# Heatmap
pheatmap(mat,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         show_rownames = TRUE,
         show_colnames = TRUE,
         color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(255),
         main = "Heatmap of Top 30 Differentially Expressed Genes")
