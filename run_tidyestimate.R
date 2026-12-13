# Original recovered script; local paths normalized where applicable.
library(tidyestimate)

library(readr)

library(dplyr)



# Load gene-symbol TPM matrix

expr <- readRDS("PAAD_primary_TPM_SYMBOLS_full.rds")



# Remove duplicate gene symbols if any

expr <- expr[!duplicated(rownames(expr)), ]



# Run tidyestimate

scores <- expr |>

  filter_common_genes(id = "hgnc_symbol", tell_missing = FALSE, find_alias = TRUE) |>

  estimate_score(is_affymetrix = FALSE)



# Save scores

write_csv(scores, "data/PAAD_tidyestimate_scores.csv")



print(head(scores))

cat("Saved PAAD_tidyestimate_scores.csv\n")
