d <- readRDS("results/deseq.rds")
clin <- read.delim("data/tcga/clinical.tsv", check.names = FALSE)
x <- clin[match(colnames(d$vst), clin[["Sample ID"]]), ]
g <- d$group

cat("Age at diagnosis\n")
print(tapply(x[["Diagnosis Age"]], g, summary))
cat("Sex\n")
print(table(x$Sex, g, useNA = "ifany"))
cat("Stage\n")
stage <- table(x[["Neoplasm Disease Stage American Joint Committee on Cancer Code"]], g, useNA = "ifany")
print(stage)
write.csv(as.data.frame.matrix(stage), "results/cohort_stage.csv")