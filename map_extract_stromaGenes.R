# Original recovered script; local paths normalized where applicable.
library(SummarizedExperiment)

library(AnnotationDbi)

library(org.Hs.eg.db)



genes <- c("ACTA2","PDGFRB","COL1A1","COL1A2","COL3A1","COL5A1","COL11A1","FN1","SPARC","DCN","LUM","TAGLN")



in_rds <- "TCGA-PAAD_primaryOnly.rds"

out_csv <- "data/PAAD_primary_TPM_stromaGenes_SYMBOLS.csv"



x <- readRDS(in_rds)

expr <- assay(x, "tpm_unstrand")



ens <- sub("\\..*$", "", rownames(expr))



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



# Deduplicate symbols by keeping highest mean TPM

if (any(duplicated(rownames(expr2)))) {

  m <- rowMeans(expr2)

  expr2 <- expr2[order(rownames(expr2), -m), , drop=FALSE]

  expr2 <- expr2[!duplicated(rownames(expr2)), , drop=FALSE]

}



present <- intersect(genes, rownames(expr2))

missing <- setdiff(genes, present)



cat("Genes found after mapping:", length(present), "\n")

cat("Missing after mapping:", paste(missing, collapse=", "), "\n")



stopifnot(length(missing) == 0)
expr_sub <- expr2[present, , drop=FALSE]

write.csv(expr_sub, out_csv, row.names=TRUE)



cat("Saved:", out_csv, "\n")

