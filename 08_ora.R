# Pathway enrichment using only the differentially expressed genes
library(fgsea)

d <- read.csv("results/de_all.csv")
gene <- if ("gene" %in% names(d)) d$gene else d[[1]]   # gene names column
hallmark <- gmtPathways("data/h.all.v2024.1.Hs.symbols.gmt")

sig <- !is.na(d$padj) & d$padj < 0.05 & abs(d$log2FoldChange) >= 1
lists <- list(Higher = gene[sig & d$log2FoldChange > 0],
              Lower  = gene[sig & d$log2FoldChange < 0])

# Test each list against all genes that were analysed
ora <- do.call(rbind, lapply(names(lists), function(x) {
  r <- as.data.frame(fora(hallmark, genes = lists[[x]], universe = gene))
  r$direction <- x
  r$overlapGenes <- sapply(r$overlapGenes, paste, collapse = ";")
  r
}))
write.csv(ora, "results/ora.csv", row.names = FALSE)
print(sapply(lists, length))
print(ora[ora$padj < 0.05, c("direction", "pathway", "overlap", "size", "padj")])