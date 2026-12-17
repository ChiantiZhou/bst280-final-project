x <- readRDS("results/expression_for_network.rds")
de <- x$de[x$de$adj.P.Val < .05, ]
z <- t(scale(t(x$expression[de$gene_id, , drop = FALSE])))
gram <- crossprod(z)
eig <- eigen(gram, symmetric = TRUE)
gene_pcs <- z %*% eig$vectors[, seq_len(12)]
set.seed(280)
blocks <- kmeans(gene_pcs, centers = 60L, iter.max = 150, algorithm = "Lloyd")
block_order <- hclust(dist(blocks$centers), method = "ward.D2")$order
rows <- unlist(lapply(block_order, function(b) {
  members <- which(blocks$cluster == b)
  if (length(members) < 2L) return(members)
  members[hclust(dist(gene_pcs[members, , drop = FALSE]), method = "ward.D2")$order]
}))
d <- outer(diag(gram), diag(gram), "+") - 2 * gram
sample_tree <- hclust(as.dist(sqrt(pmax(d, 0))), method = "ward.D2")
cols <- sample_tree$order
groups <- x$samples$PAM50
write.csv(data.frame(symbol = de$symbol[rows], gene_id = de$gene_id[rows],
                     block = blocks$cluster[rows]), "results/heatmap_all_gene_order.csv", row.names = FALSE)
write.csv(data.frame(sample_id = x$samples$sample_id[cols], subtype = groups[cols]),
          "results/heatmap_all_sample_order.csv", row.names = FALSE)
# Rasterize the average row z-score in 1,000 display bands after ordering every gene.
band <- ceiling(seq_along(rows) * 1000 / length(rows))
pixels <- rowsum(z[rows, cols], band, reorder = FALSE) / as.vector(table(band))
pixels[pixels > 2] <- 2
pixels[pixels < -2] <- -2
png("results/heatmap_all_fdr_05.png", 1300, 950, res = 120)
layout(matrix(c(1, 2, 3), ncol = 1), heights = c(2.1, .45, 7))
par(mar = c(0, 4, 3, 2))
plot(sample_tree, labels = FALSE, hang = -1, axes = FALSE, xlab = "", sub = "",
     main = sprintf("Clustered heatmap of all %s FDR < 5%% genes", format(nrow(z), big.mark = ",")))
par(mar = c(0, 4, 0, 2))
plot.new()
plot.window(c(0.5, ncol(z) + .5), c(0, 1), xaxs = "i", yaxs = "i")
rect(seq_along(cols) - .5, 0, seq_along(cols) + .5, 1,
     col = c(LumA = "#146A9C", Basal = "#BC4B35")[groups[cols]], border = NA)
par(mar = c(4, 4, 0, 2))
image(t(pixels[rev(seq_len(nrow(pixels))), , drop = FALSE]), zlim = c(-2, 2),
      col = colorRampPalette(c("#204D85", "white", "#AC3025"))(101),
      axes = FALSE, useRaster = TRUE, xlab = "Tumors in hierarchical order",
      ylab = "Clustered genes (1,000 display bands)")
dev.off()
