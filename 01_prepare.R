# Read expression and ERBB2 copy number
expr <- read.delim("data/tcga/data_mrna_seq_v2_rsem.txt", check.names = FALSE)
cna  <- read.delim("data/tcga/data_cna.txt", check.names = FALSE)
counts <- as.matrix(expr[, -(1:2)])
rownames(counts) <- expr$Hugo_Symbol
erbb2 <- unlist(cna[1, -(1:2)])

# Keep patients that appear in both files
samples <- intersect(colnames(counts), names(erbb2))
counts <- counts[, samples]

group <- factor(ifelse(erbb2[samples] > 0, "Amplified", "NonAmplified"),
                levels = c("NonAmplified", "Amplified"))

# Whole numbers for DESeq2, and drop genes that are barely switched on
counts <- round(counts[complete.cases(counts), ])
counts <- counts[rowSums(counts >= 10) >= min(table(group)), ]

print(table(group))
print(dim(counts))
saveRDS(list(counts = counts, group = group), "data/tcga_prepared.rds")