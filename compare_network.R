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
png(out("tf_rna_vs_network.png"), 1000, 750, res = 120)
plot(comparison$logFC, comparison$mean_abs_delta, pch = 19, col = "#437F9080",
     xlab = "TF RNA log2 fold change (Basal-like minus Luminal A)",
     ylab = "Mean absolute PANDA edge-weight difference",
     main = "TF expression and network changes")
abline(v = 0, col = "grey70")
s <- comparison[comparison$tf == tf, ]
points(s$logFC, s$mean_abs_delta, pch = 19, col = "#BD4537", cex = 1.5)
text(s$logFC, s$mean_abs_delta, tf, pos = 3, col = "#BD4537")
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
