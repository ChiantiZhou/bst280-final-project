.libPaths(c("R-library", .libPaths()))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
tf <- args[1]
out <- function(file) file.path("results", file)
de <- read.csv(out("differential_expression.csv"))
ranks <- read.csv(out("panda_tf_ranks.csv"))
delta <- read.csv(out("panda_signed_deltas.csv"), row.names = 1, check.names = FALSE)
stopifnot(tf %in% rownames(delta), !anyDuplicated(colnames(delta)))
d <- as.numeric(delta[tf, ])
names(d) <- colnames(delta)
targets <- data.frame(symbol = names(d), delta = d)
targets <- targets[order(-abs(targets$delta), targets$symbol), ]
network_genes <- read.csv(out("network_input.csv"))[c("gene", "symbol")]
targets$ensembl <- network_genes$gene[match(targets$symbol, network_genes$symbol)]
gene_match <- match(targets$ensembl, sub("\\..*$", "", de$gene_id))
stopifnot(!anyNA(gene_match))
targets$RNA_logFC <- de$logFC[gene_match]
targets$RNA_FDR <- de$adj.P.Val[gene_match]
de <- de[!is.na(de$symbol) & nzchar(de$symbol) & !duplicated(de$symbol), ]
targets$large_delta <- seq_len(nrow(targets)) <= ceiling(nrow(targets) / 20)
targets$RNA_DE <- targets$RNA_FDR < .05
write.csv(targets, out("selected_tf_targets.csv"), row.names = FALSE)
overlap <- with(targets, table(large_delta, RNA_DE))
write.csv(as.data.frame(overlap), out("selected_tf_overlap.csv"), row.names = FALSE)

comparison <- merge(ranks, de[c("symbol", "logFC", "adj.P.Val")], by.x = "tf", by.y = "symbol", all.x = TRUE)
write.csv(comparison, out("tf_rna_vs_network.csv"), row.names = FALSE)
s <- comparison[comparison$tf == tf, ]
# Keep the signed target vector d intact for the distribution plot and GSEA.
tf_plot <- comparison[is.finite(comparison$logFC) &
                      is.finite(comparison$mean_abs_delta), ]
rho_tf <- cor(tf_plot$logFC, tf_plot$mean_abs_delta, method = "spearman")
highlight <- tf_plot$tf == tf

png(out("tf_rna_vs_network.png"), width = 10, height = 7.5,
    units = "in", res = 300, pointsize = 14)
par(mar = c(5.1, 4.1, 4.1, 2.1), family = "sans", mgp = c(2.9, 0.95, 0))
plot(tf_plot$logFC, tf_plot$mean_abs_delta, type = "n",
     xlim = c(-5.5, 2.9), ylim = c(0.085, 0.465),
     xaxs = "i", yaxs = "i", xaxt = "n",
     main = "TF expression and regulatory network changes",
     xlab = expression("TF RNA log"[2] * " fold change (Basal-like minus Luminal A)"),
     ylab = "Mean absolute PANDA edge-weight difference")
axis(1, at = -5:2)
abline(v = 0, col = "grey73", lwd = 0.85)
points(tf_plot$logFC, tf_plot$mean_abs_delta, pch = 21,
       cex = ifelse(highlight, 1.65, 1.12),
       bg = ifelse(highlight, "#CB4934", "#207BB5B5"),
       col = ifelse(highlight, "#B83D28", "#176A9A"), lwd = 0.7)
for (g in unique(c(tf, "ARID5B", "AR"))) {
  z <- tf_plot[tf_plot$tf == g, ]
  if (!nrow(z)) next
  text(z$logFC, z$mean_abs_delta, labels = g,
       pos = if (g == "AR") 3 else 2, offset = 0.68,
       font = if (g == tf) 2 else 1,
       col = if (g == tf) "#BC422E" else "black")
}
text(-5.23, 0.441, bquote("Spearman" ~ rho == .(round(rho_tf, 3))),
     adj = 0, cex = 1.12)
dev.off()

png(out("selected_tf_edge_distribution.png"), 1050, 600, res = 120)
par(mfrow = c(1, 2), mar = c(5, 4, 4, 1))
hist(d, breaks = 36, col = "#3F7C91", border = "white",
     xlab = "Basal-like minus Luminal A edge weight", main = paste(tf, "edge differences"))
abline(v = 0, lty = 2)
plot(seq_along(d) / length(d), cumsum(sort(abs(d), decreasing = TRUE)) / sum(abs(d)),
     type = "l", lwd = 2, col = "#3F7C91", xlab = "Fraction of edges, largest first",
     ylab = "Fraction of total absolute change", main = "Contribution by edge rank")
abline(0, 1, lty = 2)
dev.off()

rank_runs <- read.csv(out("panda_balanced_ranks.csv"), row.names = 1, check.names = FALSE)
show <- union(head(ranks$tf[order(ranks$median_rank)], 12L), tf)
png(out("panda_rank_stability.png"), 1150, 680, res = 120)
boxplot(t(rank_runs[show, ]), las = 2, col = ifelse(show == tf, "#E0A89E", "#9EC2D0"),
        ylab = "Rank across balanced subsamples", main = "PANDA rank stability")
points(seq_along(show), ranks$full_rank[match(show, ranks$tf)], pch = 19, col = "#823136")
legend("topleft", "Full-cohort rank", pch = 19, col = "#823136", bty = "n")
dev.off()

pathways <- fgsea::gmtPathways("hallmark.gmt")
set.seed(280)
net <- as.data.frame(fgsea::fgseaMultilevel(pathways, sort(d, decreasing = TRUE), minSize = 10,
                                            maxSize = 500, nproc = 1))
net$leadingEdge <- vapply(net$leadingEdge, paste, character(1), collapse = ";")
write.csv(net[order(net$padj), ], out("hallmark_network.csv"), row.names = FALSE)
exp <- read.csv(out("hallmark_expression.csv"))
comparison <- merge(exp, net, by = "pathway", all.x = TRUE, suffixes = c("_RNA", "_network"))
comparison$shared_leading_edge <- mapply(function(a, b) {
  if (is.na(a) || is.na(b)) return(NA_character_)
  paste(intersect(strsplit(a, ";", fixed = TRUE)[[1]], strsplit(b, ";", fixed = TRUE)[[1]]),
        collapse = ";")
}, comparison$leadingEdge_RNA, comparison$leadingEdge_network)
write.csv(comparison, out("hallmark_comparison.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = out("R_session.txt"))
print(overlap)
print(s)
print(c(tf_spearman = cor(de$logFC[match(ranks$tf, de$symbol)], ranks$mean_abs_delta,
                         use = "complete.obs", method = "spearman")))
print(head(net[order(net$padj), c("pathway", "NES", "padj")], 10))
