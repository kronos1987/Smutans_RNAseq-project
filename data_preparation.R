# Data preparation: Read counts and sample info

counts_raw <- read.delim("C:/R/Smutans_RNAseq/counts/counts_futurecounts.txt",
                         skip = 1, header = TRUE, check.names = FALSE)

counts <- counts_raw[, 7:ncol(counts_raw)]
rownames(counts) <- counts_raw$Geneid

colnames(counts) <- gsub(".*/alignment/|_sorted.bam", "", colnames(counts))

sample_info <- read.csv("C:/R/Smutans_RNAseq/sample_info.csv", row.names = 1)
