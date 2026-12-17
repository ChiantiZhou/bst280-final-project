args <- commandArgs(trailingOnly = TRUE)
data_file <- if (length(args)) args[1] else "../tcga_brca.rds"
.libPaths(c("R-library", .libPaths()))
dir.create("results", showWarnings = FALSE)
write_result <- function(x, name) write.csv(x, file.path("results", paste0(name, ".csv")), row.names = FALSE)

rse <- readRDS(data_file)
col_data <- attr(rse, "colData")
meta <- attr(col_data, "listData")
genes <- attr(attr(attr(rse, "rowRanges"), "elementMetadata"), "listData")
assays <- attr(attr(attr(rse, "assays"), "data"), "listData")
ids <- attr(col_data, "rownames")
labels <- read.csv("brca_pam50_samples.csv")
stopifnot(length(ids) == 1088, !anyDuplicated(ids), !anyDuplicated(labels$sample_id))
i <- match(labels$sample_id, ids)
stopifnot(!anyNA(i), all(labels$patient_id == meta[["tcga.gdc_cases.submitter_id"]][i]))
primary <- meta[["tcga.cgc_sample_sample_type"]][i] == "Primary Tumor"
keep <- which(primary & labels$PAM50 %in% c("LumA", "Basal"))
keep <- keep[order(labels$sample_id[keep])]
keep <- keep[!duplicated(labels$patient_id[keep])]
samples <- labels[keep, ]
i <- i[keep]
group <- factor(samples$PAM50, levels = c("LumA", "Basal"))
samples$age_years <- as.numeric(meta[["tcga.gdc_cases.diagnoses.age_at_diagnosis"]][i]) / 365.25
stage <- meta[["tcga.gdc_cases.diagnoses.tumor_stage"]][i]
samples$stage <- sub("^(stage i{1,3})[abc]$", "\\1", stage)
samples$input_reads <- as.numeric(meta[["recount_qc.star.number_of_input_reads"]][i])
q <- function(x) quantile(x, c(.25, .5, .75), na.rm = TRUE, names = FALSE)
summary_table <- do.call(rbind, lapply(levels(group), function(g) {
  z <- samples[group == g, ]
  age <- q(z$age_years)
  reads <- q(z$input_reads)
  data.frame(group = g, n = nrow(z), age_q1 = age[1], age_median = age[2], age_q3 = age[3],
             missing_age = sum(is.na(z$age_years)), stage_I = sum(z$stage == "stage i", na.rm = TRUE),
             stage_II = sum(z$stage == "stage ii", na.rm = TRUE),
             stage_III = sum(z$stage == "stage iii", na.rm = TRUE),
             stage_IV = sum(z$stage == "stage iv", na.rm = TRUE),
             unknown_stage = sum(is.na(z$stage) | z$stage %in% c("stage x", "not reported", "")),
             reads_q1 = reads[1], reads_median = reads[2], reads_q3 = reads[3],
             missing_reads = sum(is.na(z$input_reads)))
}))
write_result(summary_table, "clinical_summary")
write_result(samples, "matched_samples")
palette <- c(LumA = "#146A9C", Basal = "#BC4B35")
png("results/read_depth.png", 950, 650, res = 115)
boxplot(I(input_reads / 1e6) ~ group, data = samples, outline = FALSE, col = palette,
        xlab = "PAM50 subtype", ylab = "STAR input reads (millions)", main = "Sequencing depth")
stripchart(I(input_reads / 1e6) ~ group, data = samples, vertical = TRUE, method = "jitter",
           add = TRUE, pch = 16, cex = .55, col = adjustcolor("#172B36", .25))
dev.off()

mapped_length <- as.numeric(meta[["recount_qc.star.average_mapped_length"]][i])
stopifnot(all(is.finite(mapped_length) & mapped_length > 0))
counts <- round(sweep(assays$raw_counts[, i, drop = FALSE], 2, mapped_length, "/"))
rownames(counts) <- genes$gene_id
colnames(counts) <- samples$sample_id
symbols <- setNames(as.character(genes$gene_name), genes$gene_id)
logtpm <- assays$logtpm[, i, drop = FALSE]
dimnames(logtpm) <- dimnames(counts)
rm(rse, assays)
pam50 <- strsplit(paste("ACTR3B ANLN BAG1 BCL2 BIRC5 BLVRA CCNB1 CCNE1 CDC20 CDC6 CDH3 CENPF CEP55 CXXC5",
                       "EGFR ERBB2 ESR1 EXO1 FGFR4 FOXA1 FOXC1 GPR160 GRB7 KIF2C KRT14 KRT17 KRT5 MAPT",
                       "MDM2 MELK MIA MKI67 MLPH MMP11 MYBL2 MYC NAT1 NDC80 NUF2 ORC6 PGR PHGDH PTTG1",
                       "RRM2 SFRP1 SLC39A6 TMEM45B TYMS UBE2C UBE2T"), " ")[[1]]
is_pam50 <- symbols %in% c(pam50, "ORC6L", "CDCA1", "KNTC2", "HSPC150")
stopifnot(length(pam50) == 50L)
write_result(data.frame(gene_id = names(symbols)[is_pam50], symbol = symbols[is_pam50]), "pam50_removed")

pca <- function(mat, name, title) {
  centered <- mat - rowMeans(mat)
  gram <- crossprod(centered)
  eig <- eigen(gram, symmetric = TRUE)
  pc <- sweep(eig$vectors[, 1:2], 2, sqrt(eig$values[1:2]), "*")
  explained <- 100 * eig$values[1:2] / sum(diag(gram))
  png(file.path("results", paste0(name, ".png")), 1000, 750, res = 120)
  plot(pc, col = adjustcolor(palette[group], .65), pch = 19, main = title,
       xlab = sprintf("PC1 (%.1f%%)", explained[1]), ylab = sprintf("PC2 (%.1f%%)", explained[2]))
  legend("topright", names(palette), pch = 19, col = palette, bty = "n")
  dev.off()
  write_result(data.frame(sample_id = samples$sample_id, group, PC1 = pc[, 1], PC2 = pc[, 2]), name)
  list(gram = gram, description = data.frame(plot = name, genes = nrow(mat), PC1 = explained[1],
                                             PC2 = explained[2]))
}

# Expression eligibility for unsupervised plots ignores subtype labels.
eligible <- rowSums(sweep(counts, 2, colSums(counts) / 1e6, "/") >= 1) >= 20
all_pca <- pca(logtpm[eligible, ], "pca_expression", "Expression PCA")
without <- pca(logtpm[eligible & !is_pam50, ], "pca_without_pam50", "Expression PCA without PAM50")
gram <- all_pca$gram
dist_sq <- outer(diag(gram), diag(gram), "+") - 2 * gram
dist_sq[dist_sq < 0] <- 0
tree <- hclust(as.dist(sqrt(dist_sq)), method = "ward.D2")
assignment <- cutree(tree, k = 2)
write_result(as.data.frame(table(cluster = assignment, group)), "cluster_subtype")
png("results/sample_clustering.png", 1250, 750, res = 120)
plot(tree, labels = FALSE, hang = -1, main = "Hierarchical clustering of tumors", xlab = "", sub = "")
points(seq_along(group), rep(0, length(group)), col = palette[group[tree$order]], pch = 15, cex = .42)
legend("topright", names(palette), pch = 15, col = palette, bty = "n")
dev.off()
write_result(rbind(all_pca$description, without$description), "pca_summary")

if (!requireNamespace("edgeR", quietly = TRUE) || !requireNamespace("limma", quietly = TRUE)) {
  stop("Install edgeR and limma before running differential expression.")
}
design <- model.matrix(~group)
y <- edgeR::DGEList(counts)
y <- y[edgeR::filterByExpr(y, design), , keep.lib.sizes = FALSE]
y <- edgeR::calcNormFactors(y)
v <- limma::voom(y, design, plot = FALSE)
fit <- limma::eBayes(limma::lmFit(v, design))
de <- limma::topTable(fit, coef = "groupBasal", number = Inf, sort.by = "P")
de$gene_id <- rownames(de)
de$symbol <- unname(symbols[de$gene_id])
write_result(de, "differential_expression")
sig <- de[de$adj.P.Val < .05, ]
write_result(sig, "fdr_05")
if (nrow(sig) >= 2L) {
  selected <- pca(v$E[sig$gene_id, , drop = FALSE], "pca_fdr_05", "PCA of FDR < 5% genes")
  write_result(rbind(all_pca$description, without$description, selected$description), "pca_summary")
}
if (nrow(sig) >= 10L) {
  shown <- head(sig$gene_id, 500L)
  z <- t(scale(t(v$E[shown, , drop = FALSE])))
  write_result(data.frame(gene_id = shown, symbol = symbols[shown]), "heatmap_genes")
  png("results/heatmap_fdr_05.png", 1400, 950, res = 130)
  heatmap(z, scale = "none", labRow = NA, labCol = NA, ColSideColors = palette[group],
          col = colorRampPalette(c("#204D85", "white", "#AC3025"))(101),
          main = sprintf("Top %d FDR < 5%% genes (row z-scores)", length(shown)))
  dev.off()
} else if (nrow(sig)) {
  png("results/expression_fdr_05.png", 1400, 950, res = 120)
  par(mfrow = c(ceiling(nrow(sig) / 3), min(3L, nrow(sig))))
  for (j in seq_len(nrow(sig))) {
    stripchart(v$E[sig$gene_id[j], ] ~ group, vertical = TRUE, method = "jitter",
               pch = 19, cex = .5, col = palette, main = sig$symbol[j], ylab = "voom log2 CPM")
  }
  dev.off()
}
saveRDS(list(expression = v$E, symbols = symbols[rownames(v$E)], samples = samples, de = de),
        "results/expression_for_network.rds")
if (requireNamespace("fgsea", quietly = TRUE) && file.exists("hallmark.gmt")) {
  pathways <- fgsea::gmtPathways("hallmark.gmt")
  stopifnot(length(pathways) == 50L)
  unique_de <- de[!is.na(de$symbol) & nzchar(de$symbol) & !duplicated(de$symbol), ]
  ranks <- sort(setNames(unique_de$t, unique_de$symbol), decreasing = TRUE)
  set.seed(280)
  gsea <- as.data.frame(fgsea::fgseaMultilevel(pathways, ranks, minSize = 10, maxSize = 500, nproc = 1))
  gsea$leadingEdge <- vapply(gsea$leadingEdge, paste, character(1), collapse = ";")
  write_result(gsea[order(gsea$padj), ], "hallmark_expression")
}
