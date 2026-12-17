e <- read.csv("FAT2_binding_evidence.csv")
p <- read.delim(gzfile("../ENCFF618NVV.bed.gz"), header = FALSE)
p <- p[p$V1 == e$chrom, ]
start <- e$start_0_based + 1
end <- e$end_exclusive
hit <- p$V2 < end & p$V3 >= start
stopifnot(sum(hit) == e$promoter_peak_count)
left <- max(p$V3[p$V3 < start])
right <- min(p$V2[p$V2 >= end]) + 1
gap <- c(start - left - 1, right - end - 1) / 1e6
ink <- "#142C40"
blue <- "#156B80"
red <- "#B34735"
png("FAT2_ChIPseq_peaks_context_R.png", 1760, 1140, res = 160, bg = "white")
par(mfrow = c(2, 1), mar = c(3.5, 4.1, 3.1, 2.7), oma = c(1.1, 0, 3.1, 0),
    family = "sans", col.axis = ink, col.lab = ink)
track <- function(lim, caption, ticks, labels) {
  plot(0, 0, type = "n", xlim = lim, ylim = c(0, 1), xaxs = "i", axes = FALSE,
       xlab = "", ylab = "", main = "", frame.plot = FALSE)
  axis(1, at = ticks, labels = labels, col = "#91A2AD", cex.axis = .9)
  title(main = caption, adj = 0, line = 1.04, cex.main = 1.04, col.main = ink)
  segments(lim[1], .33, lim[2], .33, col = "#91A2AD", lwd = 2)
  in_view <- p$V2 < max(lim) & p$V3 >= min(lim)
  mid <- (p$V2[in_view] + 1 + p$V3[in_view]) / 2
  if (length(mid)) segments(mid, .33, mid, .62, col = red, lwd = 3)
}
ticks <- seq(145, 175, 5)
track(c(142.2, 174.5) * 1e6, "A. Wider chromosome 5 view", ticks * 1e6, paste(ticks, "Mb"))
x <- e$tss_1_based
segments(x, .25, x, .76, col = blue, lwd = 2, lty = 2)
text(x, .82, "FAT2 promoter", col = blue, font = 2, cex = .94)
text(left, .70, sprintf("nearest left peak (%.2f Mb away)", gap[1]), adj = 1,
     col = red, cex = .8)
text(right, .70, sprintf("nearest right peak (%.2f Mb away)", gap[2]), adj = 1,
     col = red, cex = .8)
legend("bottomleft", "Called ARID3A peak", col = red, lwd = 3, bty = "n", cex = .82)
lim <- c(start - 500, end + 500)
ticks <- c(lim[1], start, end, lim[2])
track(lim, "B. Zoom into the FAT2 promoter (hg38, chr5)", ticks,
      format(ticks, big.mark = ",", scientific = FALSE, trim = TRUE))
rect(start, .22, end, .46, col = "#D7E9ED", border = NA)
segments(start, .33, end, .33, col = blue, lwd = 4)
text(mean(c(start, end)), .68, "0 called peaks overlap the promoter", col = blue,
     font = 2, cex = 1.2)
mtext("ARID3A ChIP-seq in MCF-7 breast cancer cells", outer = TRUE, side = 3,
      line = 1.3, cex = 1.45, font = 2, col = ink)
mtext("ENCODE ENCSR231ENE / ENCFF618NVV. Red marks show called peak positions at a fixed height.",
      outer = TRUE, side = 1, line = .05, cex = .79, col = ink)
dev.off()
