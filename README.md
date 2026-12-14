# TCGA-PDAC-stromal-score

Pipeline for analyzing TCGA-PAAD (pancreatic ductal adenocarcinoma) bulk RNA sequencing data and evaluating the association between stromal activation and overall survival.

## Introduction

This repository contains code files (.R) and data files (.csv) used to download, process, and analyze the TCGA-PAAD dataset. The code is written in R (version 4.3.3).

The analysis included the development of a targeted 12-gene stromal activation signature, comparison with ESTIMATE-derived stromal scores, and refinement of the original signature to seven genes. Stromal activation scores were calculated using the arithmetic mean of log2(TPM + 1) transformed gene expression values. Univariable Cox proportional hazards analyses were performed to evaluate associations with overall survival in a cohort of 161 patients.

## RStudio and package requirements

- R (version 4.3.3)
- RStudio
- dplyr
- readr
- ggplot2
- survival
- TCGAbiolinks
- SummarizedExperiment
- AnnotationDbi
- org.Hs.eg.db
- tidyestimate

## Content summary

### R scripts

- `tcga_paad_download.R`: Code used to download TCGA-PAAD bulk RNA sequencing data and associated clinical metadata.
- `filter_primary_reconstructed.R`: Code used to filter the TCGA-PAAD dataset to include only primary tumor samples and export clinical metadata.
- `build_symbol_tpm_matrix.R`: Code used to generate a TPM expression matrix by converting Ensembl gene identifiers to gene symbols and removing duplicate gene symbols.
- `map_extract_stromaGenes.R`: Code used to extract TPM expression values for the 12 genes included in the original stromal activation signature.
- `run_tidyestimate.R`: Code used to calculate stromal, immune, and ESTIMATE scores from gene expression data.
- `add_purity_estimate.R`: Code used to calculate estimated tumor purity from ESTIMATE scores.
- `composition_reconstructed.R`: Code used to compare estimated stromal, immune, and tumor composition between the upper and lower quartiles of the ESTIMATE stromal score and generate Figure 1A.
- `survival_reconstructed.R`: Code used to calculate stromal activation scores and perform univariable Cox proportional hazards analyses for the original signature, refined signature, ESTIMATE stromal score, individual genes, and selected clinical variables.
- `fix_univariable_forest.R`: Code used to generate the forest plot displaying hazard ratios and 95% confidence intervals for Figure 1B.

### Data files

- `PAAD_primary_survivalTable.csv`: Table containing sample barcodes, vital status, days to death, days to last follow-up, overall survival time, and event status.
- `PAAD_primary_TPM_stromaGenes_SYMBOLS.csv`: TPM expression matrix containing the 12 genes included in the original stromal activation signature across primary tumor samples.
- `PAAD_tidyestimate_scores.csv`: Table containing stromal, immune, and ESTIMATE scores for primary tumor samples.
- `PAAD_tidyestimate_scores_with_purity.csv`: Table containing stromal, immune, and ESTIMATE scores with calculated tumor purity.
- `TCGA-PAAD_primaryOnly_metadata.csv`: Table containing primary tumor sample barcodes, age at diagnosis, gender, and pathological tumor stage.

Individual figure panels were generated in R and assembled in Microsoft PowerPoint for publication.
