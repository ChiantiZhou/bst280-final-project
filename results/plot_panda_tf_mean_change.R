p <- read.csv("panda_tf_ranks.csv")
stopifnot(nrow(p) == 25, p$tf[which.max(p$mean_abs_delta)] == "ARID3A")
p <- p[order(p$mean_abs_delta), ]
png("panda_tf_mean_change_R.png", 1800, 1350, res = 180, bg = "white")
par(mar = c(4.8, 6.1, 4.8, 1.2), family = "sans", las = 1, mgp = c(2.5, .65, 0),
    col.axis = "#263C4D", col.lab = "#263C4D")
y <- barplot(p$mean_abs_delta, names.arg = p$tf, horiz = TRUE, border = NA,
             col = ifelse(p$tf == "ARID3A", "#156B80", "#A7BBC7"),
             xlim = c(0, .49), axes = FALSE, cex.names = .85, space = .36,
             xlab = "Mean absolute difference in PANDA edge weight")
axis(1, at = seq(0, .4, .1), col = "#8295A3", cex.axis = .9)
title(main = "ARID3A had the largest average edge-weight change",
      line = 2.2, cex.main = 1.17, col.main = "#142C40")
mtext("Basal-like vs. luminal A   |   25 factors, 1,500 targets per factor",
      side = 3, line = .8, cex = .83, col = "#456071")
for (tf in c("ARID3A", "ARID5B")) {
  i <- match(tf, p$tf)
  text(p$mean_abs_delta[i] + .008, y[i], sprintf("%.3f", p$mean_abs_delta[i]),
       adj = c(0, .5), col = "#155366", font = 2, cex = .88)
}
dev.off()
