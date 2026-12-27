library(glmnet); library(survival)
d <- readRDS("results/deseq.rds")
clin <- read.delim("data/tcga/clinical.tsv", check.names = FALSE)
met <- read.delim("data/metabric/data_mrna_illumina_microarray.txt", check.names = FALSE)

# Use only significant genes that METABRIC also measured, so we can test them there
genes <- intersect(d$sig$gene, met$Hugo_Symbol)
i <- match(colnames(d$vst), clin[["Sample ID"]])
time <- clin[["Overall Survival (Months)"]][i]
dead <- as.numeric(substr(clin[["Overall Survival Status"]][i], 1, 1))
ok <- !is.na(time) & !is.na(dead) & time > 0
x <- t(d$vst[genes, ok])
y <- Surv(time[ok], dead[ok])
cat("Patients:", sum(ok), " Deaths:", sum(dead[ok]), " Genes tried:", length(genes), "\n")

set.seed(2025)
cv <- cv.glmnet(x, y, family = "cox", alpha = 1, nfolds = 10, type.measure = "C")
png("figures/lasso_cv.png", 1400, 1000, res = 180); plot(cv); dev.off()

s <- "lambda.min"   # your choice: "lambda.min" or "lambda.1se"
b <- as.matrix(coef(cv, s = s))
b <- b[b[, 1] != 0, , drop = FALSE]
print(b)
k <- which(cv$lambda == cv[[s]])
cat("Genes kept:", nrow(b), " C-index:", round(cv$cvm[k], 3), "+/-", round(cv$cvsd[k], 3), "\n")
write.csv(data.frame(gene = rownames(b), coef = b[, 1]), "results/signature.csv", row.names = FALSE)

risk <- as.numeric(predict(cv, x, s = s, type = "link"))
grp <- factor(ifelse(risk > median(risk), "High risk", "Low risk"))
print(survdiff(y ~ grp))
png("figures/km_tcga.png", 1400, 1000, res = 180)
plot(survfit(y ~ grp), col = c("red", "blue"), xlab = "Months", ylab = "Proportion alive")
legend("bottomleft", levels(grp), col = c("red", "blue"), lty = 1)
dev.off()