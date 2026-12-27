library(fgsea); library(ggplot2); library(pheatmap)
d <- readRDS("results/deseq.rds")
dir.create("figures", showWarnings = FALSE)
cols <- c(NonAmplified = "grey70", Amplified = "darkgreen")

# Pathways: are whole gene teams higher or lower in amplified tumours?
sets <- gmtPathways("data/h.all.v2024.1.Hs.symbols.gmt")
r <- d$res[!is.na(d$res$stat), ]
set.seed(2025)
gs <- as.data.frame(fgsea(sets, setNames(r$stat, r$gene), eps = 0))
gs$leadingEdge <- sapply(gs$leadingEdge, paste, collapse = ";")
write.csv(gs, "results/pathways.csv", row.names = FALSE)
s <- gs[which(gs$padj < 0.05), ]
cat("Significant pathways:", nrow(s), "\n")
s$Higher_in <- ifelse(s$NES > 0, "Amplified", "NonAmplified")
p <- ggplot(s, aes(NES, reorder(sub("HALLMARK_", "", pathway), NES), fill = Higher_in)) +
  geom_col() + scale_fill_manual(values = cols) +
  labs(x = "Normalised enrichment score", y = NULL)
ggsave("figures/pathways.png", p, width = 9, height = 6)

# PCA: do tumours separate by group? (500 most variable genes)
v <- d$vst
top <- order(apply(v, 1, var), decreasing = TRUE)[1:500]
pc <- prcomp(t(v[top, ]))
pct <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
p <- ggplot(data.frame(pc$x[, 1:2], Group = d$group), aes(PC1, PC2, colour = Group)) +
  geom_point(size = 1, alpha = 0.7) + scale_colour_manual(values = cols) +
  labs(x = paste0("PC1 (", pct[1], "%)"), y = paste0("PC2 (", pct[2], "%)"))
ggsave("figures/pca.png", p, width = 7, height = 5)

# Heatmap: 30 most significant genes (red = higher than average, blue = lower)
genes <- head(d$sig$gene[order(d$sig$padj)], 30)
z <- t(scale(t(v[genes, ])))
z[z > 2.5] <- 2.5
z[z < -2.5] <- -2.5
pheatmap(z, annotation_col = data.frame(Group = d$group, row.names = colnames(v)),
         annotation_colors = list(Group = cols),
         show_colnames = FALSE,
         color = colorRampPalette(c("blue", "white", "red"))(101),
         breaks = seq(-2.5, 2.5, length.out = 102),
         filename = "figures/heatmap.png", width = 9, height = 8)