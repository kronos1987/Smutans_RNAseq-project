# DESeq2 differential expression analysis

library(DESeq2)

# Read counts
counts_raw <- read.delim("C:/R/Smutans_RNAseq/counts/counts_futurecounts.txt",
                         skip = 1, header = TRUE, check.names = FALSE)
counts <- counts_raw[, 7:ncol(counts_raw)]
rownames(counts) <- counts_raw$Geneid
colnames(counts) <- gsub(".*/alignment/|_sorted.bam", "", colnames(counts))

# Read sample info
sample_info <- read.csv("C:/R/Smutans_RNAseq/sample_info.csv", row.names = 1)

# Ensure columns of counts and rows of sample_info are in the same order
counts <- counts[, rownames(sample_info)]

# Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = sample_info,
                              design = ~ condition)

# Filter low count genes
dds <- dds[rowSums(counts(dds)) > 10, ]

# Run DESeq2
dds <- DESeq(dds)

# Results with default settings (condition effect)
res <- results(dds)

# Order by adjusted p-value
resOrdered <- res[order(res$padj), ]

# Save results
write.csv(as.data.frame(resOrdered), file = "max_plot/DESeq2_results_all_genes.csv")

# Extract significant genes (adjusted p-value < 0.05)
sigGenes <- subset(resOrdered, padj < 0.05)
write.csv(as.data.frame(sigGenes), file = "max_plot/DESeq2_results_significant_genes.csv")
