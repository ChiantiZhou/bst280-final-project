library(grid)
x <- read.csv("selected_tf_targets.csv")
x <- x[order(-abs(x$delta), x$symbol), ]
stopifnot(nrow(x) == 1500L, x$symbol[1] == "FAT2")
top <- head(x, 4L)
png("ARID3A_top_targets_R.png", width = 1600, height = 820, res = 160, bg = "white")
grid.newpage()
ink <- "#142C40"
teal <- "#156B80"
label <- function(s, x, y, size = 16, bold = FALSE, col = ink, just = "left") {
  grid.text(s, x, y, just = just, gp = gpar(fontfamily = "sans", fontsize = size,
                                            fontface = if (bold) "bold" else "plain", col = col))
}
label("FAT2 ranked first among ARID3A targets", .065, .91, 27, TRUE)
label("Top 4 of 1,500 targets, ranked by absolute PANDA edge-weight difference", .065, .824, 15)
grid.rect(.5, .686, .87, .11, gp = gpar(fill = ink, col = NA))
at <- c(.09, .22, .535, .72, .907)
headers <- c("Rank", "Target", "Absolute change", "Signed change", "RNA log2 FC")
for (j in seq_along(at)) {
  label(headers[j], at[j], .686, 14, TRUE, "white", if (j > 2) "right" else "left")
}
for (i in seq_len(nrow(top))) {
  y <- .686 - i * .104
  grid.rect(.5, y, .87, .101, gp = gpar(fill = c("#DBEDF0", "#F1F5F7", "#FFFFFF", "#F1F5F7")[i], col = NA))
  vals <- c(i, top$symbol[i], sprintf("%.3f", abs(top$delta[i])),
            sprintf("%+.3f", top$delta[i]), sprintf("%+.3f", top$RNA_logFC[i]))
  for (j in seq_along(at)) {
    label(vals[j], at[j], y, 17, i == 1L, if (i == 1L) teal else ink,
          if (j > 2) "right" else "left")
  }
}
label("Signed differences are basal-like minus luminal A for both measures.", .065, .159, 14)
label("Source: BST 280 PANDA and limma-voom results", .065, .088, 11, col = "#456071")
dev.off()
