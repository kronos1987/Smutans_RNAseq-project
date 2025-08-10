# Plot co-expression networks for modules and save as PDF

library(igraph)

folder <- "max_plot"

if (!dir.exists(folder)) {
  dir.create(folder)
}

pdf(file = file.path(folder, "coexpression_networks_all_modules.pdf"),
    width = 18, height = 6)

par(mfrow = c(1, 3), mar = c(1,1,3,1))

modules <- c("turquoise", "blue", "brown")
hubGene <- "SMU_RS09175"

for (module in modules) {
  inModule <- dynamicColors == module
  modGenes <- colnames(datExpr)[inModule]
  modAdj <- adjacency[inModule, inModule]

  threshold <- 0.8
  modAdj[modAdj < threshold] <- 0

  g <- graph_from_adjacency_matrix(modAdj, mode = "undirected", weighted = TRUE, diag = FALSE)
  g <- delete_vertices(g, which(degree(g) == 0))

  color_map <- c(turquoise = "#40E0D0", blue = "#1F78B4", brown = "#A52A2A")
  V(g)$color <- color_map[module]

  if(hubGene %in% V(g)$name){
    hubIndex <- which(V(g)$name == hubGene)
    V(g)$color[hubIndex] <- "red"
  }

  plot(g, vertex.size = 8, vertex.label = V(g)$name,
       vertex.label.cex = 0.7, vertex.label.color = "black",
       edge.width = E(g)$weight * 5,
       main = paste("Co-expression Network -", module, "module"))
}

dev.off()
