# Original recovered script; local paths normalized where applicable.
library(readr)

library(dplyr)



scores <- read_csv("data/PAAD_tidyestimate_scores.csv", show_col_types = FALSE)



# Tumor purity formula from ESTIMATE paper

scores <- scores %>%

  mutate(

    purity = cos(0.6049872018 + 0.0001467884 * estimate)

  )



write_csv(scores, "data/PAAD_tidyestimate_scores_with_purity.csv")



print(head(scores))

cat("Saved PAAD_tidyestimate_scores_with_purity.csv\n")
