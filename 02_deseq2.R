library(DESeq2)
library(BiocParallel)
d <- readRDS("data/tcga_prepared.rds")
dir.create("results", showWarnings = FALSE)

coldata <- data.frame(group = d$group, row.names = colnames(d$counts))
dds <- DESeqDataSetFromMatrix(d$counts, coldata, design = ~ group)
dds <- DESeq(dds, parallel = TRUE, BPPARAM = MulticoreParam(4))

res <- as.data.frame(results(dds, contrast = c("group", "Amplified", "NonAmplified")))
res$gene <- rownames(res)

# "Significant" = unlikely to be chance AND at least a 2-fold change
sig <- res[!is.na(res$padj) & res$padj < 0.05 & abs(res$log2FoldChange) >= 1, ]
top10 <- head(sig[order(-abs(sig$log2FoldChange)), ], 10)

write.csv(res, "results/de_all.csv", row.names = FALSE)
write.csv(top10, "results/top10.csv", row.names = FALSE)
cat("Up:", sum(sig$log2FoldChange > 0), " Down:", sum(sig$log2FoldChange < 0), "\n")
print(top10[, c("gene", "log2FoldChange", "padj", "baseMean")])
saveRDS(list(vst = assay(vst(dds)), group = d$group, res = res, sig = sig),
        "results/deseq.rds")