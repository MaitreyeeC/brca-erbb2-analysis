# ERBB2 amplification in breast cancer

ANAT40040 Assignment 2: gene expression analysis of ERBB2-amplified and non-amplified breast tumours in TCGA, with validation in METABRIC.

## Scripts (run in this order)

| Script | What it does | Main outputs |
|---|---|---|
| `00_download_api.R` | Downloads expression and copy-number data from cBioPortal | `data/tcga/`, `data/metabric/` |
| `01_prepare.R` | Matches samples, defines groups, filters low-count genes | `data/tcga_prepared.rds` |
| `02_deseq2.R` | Differential expression with DESeq2 | `results/de_all.csv`, `top10.csv`, `deseq.rds` |
| `03_figures.R` | Pathway enrichment, PCA and heatmap | `results/pathways.csv`, `figures/` |
| `04_survival.R` | LASSO-Cox survival model | `results/signature.csv`, `figures/` |
| `05_validate.R` | Validation in METABRIC | `results/validation_genes.csv`, `figures/` |
| `06_subtype.R` | PCA and copy-number values by intrinsic subtype | `figures/pca_subtype.png`, `results/subtype_by_score.csv` |
| `07_cohort.R` | Age, sex and stage summary | `results/cohort_stage.csv` |
| `08_ora.R` | Over-representation analysis of differentially expressed genes (Hallmark) | `results/ora.csv` |

## How to reproduce

1. Install R (4.6.2 was used), then the packages:

   ```r
   install.packages(c("BiocManager", "glmnet", "survival", "ggplot2", "pheatmap", "jsonlite", "curl"))
   BiocManager::install(c("DESeq2", "limma", "fgsea"))
   ```

2. Set the working directory to the project folder. Create `data/tcga`, `data/metabric`, `results` and `figures` if they do not exist.
3. Run `source("00_download_api.R")`.
4. Download the clinical data TSV from each study page on cBioPortal and save the files as `data/tcga/clinical.tsv` and `data/metabric/clinical.tsv`:
   - TCGA PanCancer Atlas: https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018
   - METABRIC: https://www.cbioportal.org/study/summary?id=brca_metabric
5. Download the MSigDB Hallmark gene sets (version 2024.1) and save the file in `data/`:
   https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/h.all.v2024.1.Hs.symbols.gmt
6. Run scripts `01` to `08` in order with `source()`.

## Notes

- Data were downloaded on 27 December 2026. Later downloads may differ if cBioPortal updates the studies.
- Raw data are not included in this repository.
- Package versions are recorded in `results/sessionInfo.txt`.
- All paths are relative to the project folder.

## GenAI use

Claude (Anthropic) was used to write the analysis scripts and this README, to help interpret the output and to draft the report text. The scripts were run by the author.
