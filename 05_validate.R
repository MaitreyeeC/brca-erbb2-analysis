library(limma); library(survival)
d <- readRDS("results/deseq.rds")
met <- read.delim("data/metabric/data_mrna_illumina_microarray.txt", check.names = FALSE)
cna <- read.delim("data/metabric/data_cna.txt", check.names = FALSE)
m <- as.matrix(met[, -(1:2)])
rownames(m) <- met$Hugo_Symbol
erbb2 <- unlist(cna[1, -(1:2)])
s <- intersect(colnames(m), names(erbb2)[!is.na(erbb2)])
m <- m[, s]
group <- factor(ifelse(erbb2[s] > 0, "Amplified", "NonAmplified"),
                levels = c("NonAmplified", "Amplified"))
print(table(group))

# Finding 1: do the same genes move the same way?
tt <- topTable(eBayes(lmFit(m, model.matrix(~ group))), coef = 2, number = Inf)
tt$gene <- rownames(tt)
v <- merge(d$sig[, c("gene", "log2FoldChange")], tt[, c("gene", "logFC", "adj.P.Val")])
same <- sign(v$log2FoldChange) == sign(v$logFC)
cat("Genes checked:", nrow(v), "\nSame direction:", sum(same),
    "\nSame direction and significant:", sum(same & v$adj.P.Val < 0.05),
    "\nUp genes repeated:", sum(same & v$logFC > 0), "of", sum(v$log2FoldChange > 0),
    "\nDown genes repeated:", sum(same & v$logFC < 0), "of", sum(v$log2FoldChange < 0), "\n")
write.csv(v, "results/validation_genes.csv", row.names = FALSE)
png("figures/validation_genes.png", 1200, 1200, res = 180)
plot(v$log2FoldChange, v$logFC, xlab = "TCGA log2 fold change",
     ylab = "METABRIC log2 fold change", pch = 16)
abline(h = 0, v = 0, lty = 2)
dev.off()

# Finding 2: do the survival genes still predict risk?
sig <- read.csv("results/signature.csv")
sds <- apply(d$vst[sig$gene, , drop = FALSE], 1, sd)
z <- t(scale(t(m[sig$gene, , drop = FALSE])))
z[is.na(z)] <- 0
score <- colSums(z * sig$coef * sds)   # puts both platforms on a comparable scale
clin <- read.delim("data/metabric/clinical.tsv", check.names = FALSE)
i <- match(s, clin[["Sample ID"]])
time <- clin[["Overall Survival (Months)"]][i]
dead <- as.numeric(substr(clin[["Overall Survival Status"]][i], 1, 1))
ok <- !is.na(time) & !is.na(dead) & time > 0
y <- Surv(time[ok], dead[ok])
sc <- as.numeric(scale(score[ok]))
cx <- coxph(y ~ sc)
cat("Patients:", sum(ok), " Deaths:", sum(dead[ok]), "\n")
print(summary(cx)$conf.int)
cat("p =", summary(cx)$coefficients[, "Pr(>|z|)"],
    " C-index =", concordance(cx)$concordance, "\n")
grp <- factor(ifelse(sc > median(sc), "High risk", "Low risk"))
png("figures/km_metabric.png", 1400, 1000, res = 180)
plot(survfit(y ~ grp), col = c("red", "blue"), xlab = "Months", ylab = "Proportion alive")
legend("bottomleft", levels(grp), col = c("red", "blue"), lty = 1)
dev.off()
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")