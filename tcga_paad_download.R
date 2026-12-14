# Original recovered script; local paths normalized where applicable.
## TCGA-PAAD bulk RNA-seq download + export (minimal, honors-thesis friendly)

## Saves everything to: 



library(TCGAbiolinks)

library(SummarizedExperiment)

library(dplyr)

library(readr)



out_dir <- "."



# 1) Query TCGA-PAAD (pancreatic adenocarcinoma, mostly PDAC)

query <- GDCquery(

  project = "TCGA-PAAD",

  data.category = "Transcriptome Profiling",

  data.type = "Gene Expression Quantification",

  workflow.type = "STAR - Counts"

)



# 2) Download

GDCdownload(query)



# 3) Prepare SummarizedExperiment object

se <- GDCprepare(query)



# 4) Save the full object (this is your "raw dataset" file)

rds_path <- file.path(out_dir, "TCGA-PAAD_rawData.rds")

saveRDS(se, rds_path)



# 5) Export metadata table (one row per sample)

meta <- as.data.frame(colData(se))

meta_path <- file.path(out_dir, "TCGA-PAAD_metadata.csv")

write_csv(meta, meta_path)



# 6) Export raw count matrix

counts <- as.data.frame(assay(se))  # genes x samples

counts_path <- file.path(out_dir, "TCGA-PAAD_counts_raw.csv")

write.csv(counts, counts_path, row.names = TRUE)



# 7) Quick sanity prints (shows up in SLURM .out file)

cat("Saved:", rds_path, "\n")

cat("Saved:", meta_path, "\n")

cat("Saved:", counts_path, "\n")

cat("Genes x Samples:", nrow(counts), "x", ncol(counts), "\n")

cat("Sample types:\n")

print(table(se$sample_type, useNA = "ifany"))

