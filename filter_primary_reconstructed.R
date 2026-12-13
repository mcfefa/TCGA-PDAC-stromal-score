# Reconstructed from saved primary-only object and download workflow.
library(SummarizedExperiment)
x <- readRDS("TCGA-PAAD_rawData.rds")
x <- x[, !is.na(x$sample_type) & x$sample_type == "Primary Tumor"]
saveRDS(x, "TCGA-PAAD_primaryOnly.rds")
write.csv(as.data.frame(colData(x))[, c("barcode", "age_at_diagnosis", "gender", "ajcc_pathologic_stage")], "data/TCGA-PAAD_primaryOnly_metadata.csv", row.names=FALSE)
