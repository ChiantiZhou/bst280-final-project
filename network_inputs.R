.libPaths(c("R-library", .libPaths()))
x <- readRDS("results/expression_for_network.rds")
prior <- read.delim("motif.txt", header = FALSE, col.names = c("tf", "gene", "weight"))
id <- sub("\\..*$", "", rownames(x$expression))
eligible <- which(id %in% prior$gene & !duplicated(id) &
                  !is.na(x$symbols) & nzchar(x$symbols))
variance <- rowSums((x$expression - rowMeans(x$expression))^2)
chosen <- eligible[order(variance[eligible], decreasing = TRUE)]
chosen <- head(chosen[!duplicated(x$symbols[chosen])], 1500L)
write.csv(data.frame(gene = id[chosen], symbol = unname(x$symbols[chosen]),
                     x$expression[chosen, ], check.names = FALSE),
          "results/network_input.csv", row.names = FALSE)
