# ERBB2 amplification in breast cancer

**ANAT40040 Assignment 2: Gene Expression Analysis and Interpretation**

## What this project asks

Some breast tumours carry extra copies of the *ERBB2* (HER2) gene. This project asks:

1. Which genes and pathways differ between *ERBB2*-amplified and non-amplified tumours?
2. Can those genes help predict overall survival?
3. Do the findings hold in a second, independent group of patients?

**Discovery data:** TCGA PanCancer Atlas (RNA-seq).
**Validation data:** METABRIC (microarray).
A tumour is called *amplified* if its copy-number value is above 0.

## Main findings

| Analysis | Result |
|---|---|
| TCGA tumours | 1,068 (328 amplified, 740 non-amplified) |
| Differentially expressed genes | 185 (61 higher and 124 lower in amplified tumours) |
| *ERBB2* log2 fold change | 2.84 |
| Hallmark pathways (GSEA) | 15 higher and 14 lower in amplified tumours |
| Survival model (LASSO-Cox) | 14 genes, cross-validated C-index 0.628 |
| METABRIC, gene direction | 171 of 180 genes changed in the same direction |
| METABRIC, survival score | Hazard ratio 1.19 per standard deviation, C-index 0.564 |

The survival model predicts only modestly and is not ready for clinical use.

## Repository layout

```
├── 00_download_api.R           download the data
├── 01_prepare.R ... 08_ora.R   analysis scripts, run in number order
├── figures/                    plots
├── results/                    output tables
└── README.md
```

The `data/` folder is not included. The steps below recreate it.

## What each script does

| Script | Purpose | Main outputs |
|---|---|---|
| `00_download_api.R` | Downloads expression and copy-number data for protein-coding genes from cBioPortal | `data/tcga/`, `data/metabric/` |
| `01_prepare.R` | Matches samples, defines the two groups, removes low-expression genes | `data/tcga_prepared.rds` |
| `02_deseq2.R` | Compares gene expression between groups (DESeq2) | `results/de_all.csv`, `results/top10.csv` |
| `03_figures.R` | Pathway analysis (GSEA), PCA and heatmap | `results/pathways.csv`, `figures/pathways.png`, `figures/pca.png`, `figures/heatmap.png` |
| `04_survival.R` | Builds the survival model in TCGA (LASSO-Cox) | `results/signature.csv`, `figures/lasso_cv.png`, `figures/km_tcga.png` |
| `05_validate.R` | Tests the gene changes and survival model in METABRIC | `results/validation_genes.csv`, `figures/validation_genes.png`, `figures/km_metabric.png` |
| `06_subtype.R` | Looks at breast cancer subtypes | `results/subtype_by_score.csv`, `figures/pca_subtype.png` |
| `07_cohort.R` | Summarises age, sex and stage | `results/cohort_stage.csv` |
| `08_ora.R` | Tests which pathways are over-represented among the differentially expressed genes | `results/ora.csv` |

## How to reproduce

**1. Install R** (version 4.6.2 was used) and the packages:

```r
install.packages(c("BiocManager", "glmnet", "survival", "ggplot2",
                   "pheatmap", "jsonlite", "curl"))
BiocManager::install(c("DESeq2", "limma", "fgsea"))
```

**2. Set the working directory** to the project folder. All file paths are relative to it.

**3. Download the expression and copy-number data:**

```r
source("00_download_api.R")
```

**4. Download the clinical data** (TSV file) from each study page, and save it under the name shown:

| Study | Save as |
|---|---|
| [TCGA PanCancer Atlas](https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018) | `data/tcga/clinical.tsv` |
| [METABRIC](https://www.cbioportal.org/study/summary?id=brca_metabric) | `data/metabric/clinical.tsv` |

**5. Download the pathway gene sets** (MSigDB Hallmark 2024.1) into `data/`:
[h.all.v2024.1.Hs.symbols.gmt](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/h.all.v2024.1.Hs.symbols.gmt)

**6. Run the analysis in order:**

```r
for (script in c("01_prepare.R", "02_deseq2.R", "03_figures.R", "04_survival.R",
                 "05_validate.R", "06_subtype.R", "07_cohort.R", "08_ora.R")) {
  source(script, echo = TRUE)
}
```

## Good to know

- Data were downloaded on 21 December 2026. Later downloads may differ if cBioPortal updates the studies.
- TCGA values are RSEM estimates, rounded to whole numbers for DESeq2, so p-values are approximate.
- The TCGA survival curve uses the same patients that trained the model, so it looks better than it would in new patients.
- `results/deseq.rds` is too large for GitHub. Running `02_deseq2.R` recreates it.
- R session details are in `results/sessionInfo.txt`.

## GenAI use
I used Claude (Anthropic) in collaborative mode for:

- **Component 2:** Improving the clarity of results descriptions and formatting figures and tables.
- **Component 3:** Explaining R functions, debugging scripts and suggesting code improvements.
- **Component 5:** Reviewing and improving the README's clarity and presentation.
