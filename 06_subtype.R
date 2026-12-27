library(ggplot2)
d <- readRDS("results/deseq.rds")
clin <- read.delim("data/tcga/clinical.tsv", check.names = FALSE)
cna <- read.delim("data/tcga/data_cna.txt", check.names = FALSE)
v <- d$vst
top <- order(apply(v, 1, var), decreasing = TRUE)[1:500]
pc <- prcomp(t(v[top, ]))
pct <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
subtype <- clin$Subtype[match(colnames(v), clin[["Sample ID"]])]
score <- unlist(cna[1, -(1:2)])[colnames(v)]
p <- ggplot(data.frame(pc$x[, 1:2], Subtype = subtype), aes(PC1, PC2, colour = Subtype)) +
  geom_point(size = 1, alpha = 0.7) +
  labs(x = paste0("PC1 (", pct[1], "%)"), y = paste0("PC2 (", pct[2], "%)"))
ggsave("figures/pca_subtype.png", p, width = 7, height = 5)
write.csv(as.data.frame.matrix(table(subtype, score)), "results/subtype_by_score.csv")