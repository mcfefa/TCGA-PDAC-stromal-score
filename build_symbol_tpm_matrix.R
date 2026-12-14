# Original recovered script; local paths normalized where applicable.
library(SummarizedExperiment)

library(AnnotationDbi)

library(org.Hs.eg.db)



# Load primary tumors

x <- readRDS("TCGA-PAAD_primaryOnly.rds")

expr <- assay(x, "tpm_unstrand")



# Remove version numbers from Ensembl

ens <- sub("\\..*$", "", rownames(expr))



# Map Ensembl to SYMBOL

map <- AnnotationDbi::select(org.Hs.eg.db,

                            keys = unique(ens),

                            keytype = "ENSEMBL",

                            columns = c("SYMBOL"))



map <- map[!is.na(map$SYMBOL) & map$SYMBOL != "", ]



idx <- match(ens, map$ENSEMBL)

symbols <- map$SYMBOL[idx]

keep <- !is.na(symbols)



expr2 <- expr[keep, , drop=FALSE]

rownames(expr2) <- symbols[keep]



# Remove duplicates (keep highest mean)

if (any(duplicated(rownames(expr2)))) {

  m <- rowMeans(expr2)

  expr2 <- expr2[order(rownames(expr2), -m), , drop=FALSE]

  expr2 <- expr2[!duplicated(rownames(expr2)), , drop=FALSE]

}



saveRDS(expr2, "PAAD_primary_TPM_SYMBOLS_full.rds")

cat("Saved full SYMBOL TPM matrix\n")

