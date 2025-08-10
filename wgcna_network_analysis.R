# WGCNA network analysis: adjacency, TOM, module detection

library(WGCNA)
options(stringsAsFactors = FALSE)
allowWGCNAThreads()

datExpr <- as.data.frame(t(counts))
softPower <- 6

adjacency <- adjacency(t(datExpr), power = softPower, type = "unsigned")
TOM <- TOMsimilarity(adjacency)
dissTOM <- 1 - TOM

geneTree <- hclust(as.dist(dissTOM), method = "average")

minModuleSize <- 30
dynamicMods <- cutreeDynamic(dendro = geneTree, method = "tree",
                             deepSplit = 2, minClusterSize = minModuleSize)
dynamicColors <- labels2colors(dynamicMods)
