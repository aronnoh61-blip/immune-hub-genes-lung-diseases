# Code for: Consensus machine-learning feature selection identifies disease-specific immune genes in lung cancer, asthma and pneumonia: a multi-cohort analysis

All code is written in R 4.6.0 (Windows 11). Main packages: limma 3.68.2, glmnet 5.1, randomForest 4.7.1.2, caret 7.0.1, pROC 1.19.1, GEOquery 2.80.0, survival 3.8.6, survminer 0.5.2, TCGAbiolinks 2.40.0, clusterProfiler 4.20.0, GSVA 2.6.1, STRINGdb 2.24.0, igraph 2.3.1, ggraph 2.2.2, ggplot2 4.0.3, pheatmap 1.0.13, patchwork 1.3.2.

## How to run
Set the working directory to a folder that will hold `data/` (GEO files are downloaded there automatically) and `results/`. Run the scripts in the order below; each script prints its key results to the console. Scripts need an internet connection (GEO, GDC/Xena, STRING, KEGG, TRRUST).

## Scripts, in order
| Step | Script | What it does |
|---|---|---|
| 1 | `downstream1_overlap_GSEA.R` | Preprocessing of GSE19804, GSE74986 and GSE40012, limma differential expression, immune DEGs, candidate pool (186 genes), overlap between diseases, GSEA of the complete ranked lists; writes `results/tables/DEG_*_CORRECT.csv` |
| 2 | `lc_rebuild_pipeline.R` | Lung cancer: consensus feature selection (LASSO, Random Forest, SVM-RFE), stability in 100 subsamples, DeLong AUC, nested CV, validation in GSE30219 (`QUICK <- FALSE` for the final run) |
| 3 | `asthma_final_pipeline.R` | Asthma: same procedure and the same rule (consensus and selection in at least 80% of subsamples), validation in GSE41861 and GSE69683 |
| 4 | `pneumonia_Day1_sensitivity.R`, `validate_pneumonia_GSE65682.R`, `check_pneumonia_datasets.R` | Pneumonia: Day 1 sensitivity analysis (one sample per individual), external validation and specificity analyses in GSE65682 |
| 5 | `downstream2_asthma_validation_pneumonia_CV.R`, `asthma_study_batch_check.R` | Asthma validation, study and severity check, subject-grouped nested CV for pneumonia |
| 6 | `survival_LC_newhubs.R` | TCGA-LUAD and TCGA-LUSC survival of the lung cancer consensus genes (primary tumours; Benjamini-Hochberg correction) |
| 7 | `downstream3_hub_tables_enrichment.R` | Direction of each consensus gene in each disease; GO and KEGG enrichment with the candidate pool as background |
| 8 | `downstream4_ssGSEA_neutrophil.R` | ssGSEA with MCP-counter marker sets, group tests, gene-cell correlations, neutrophil and sex adjustment (pneumonia) |
| 9 | `downstream5_PPI.R` | STRING networks of the immune DEGs |
| 10 | `extract_cohort_characteristics.R` | Cohort characteristics table (S2 Table) |
| 11 | `figures_A_Fig1_3_4_S5-7.R`, `figures_B_Fig5_S8.R`, `figures_C_Fig6_7_S1-3.R`, `figures_D_Fig8_S4.R` | Figures 1, 3-8 and S1-S8 Figs |

## Runtime note
Scripts that contain a `QUICK` switch are set to `QUICK <- FALSE` (final setting). With `FALSE`, `lc_rebuild_pipeline.R` and `asthma_final_pipeline.R` take several hours (100 subsamples and repeated nested cross-validation); for a quick test set `QUICK <- TRUE`.

## Files that are not part of the final analysis
`stability_nestedCV_DeLong.R`, `lung_asthma_stability_nestedCV_DeLong.R`, `cxcl12_*.R`, `fig5_S8_tumourOnly.R`, `survival_all_genes_BH*.R`, `check_training_AUCs.R` and `find_lung_training_dataset.R` belong to earlier versions of the analysis or to diagnostic checks (including the lung cancer annotation error found during revision). They are kept in the folder `archive/` for transparency and should not be used to reproduce the results.

## Data
All expression data are public: GSE19804, GSE74986, GSE40012, GSE30219, GSE41861, GSE69683, GSE65682 (NCBI GEO) and TCGA-LUAD and TCGA-LUSC (UCSC Xena and the Genomic Data Commons). Marker sets: MCP-counter (Becht et al. 2016). Transcription factor relationships: TRRUST v2.

## Licence
MIT.
