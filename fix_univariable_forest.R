# Original recovered script; local paths normalized where applicable.
library(ggplot2)

library(readr)

library(dplyr)



# Read data

df <- read_csv("Figure_1B_results.csv", show_col_types = FALSE)



# Add section labels and clean labels

df <- df %>%

  mutate(

    label = variable,

    section = ifelse(

      label %in% c("Stromal score", "Age at diagnosis", "Male vs Female", "Stage II-IV vs Stage I"),

      "Clinical variables",

      "Gene expression"

    )

  ) %>%

  arrange(desc(y)) %>%
mutate(
	y = ifelse(section == "Gene expression", y - 1.2, y)

)

# Keep original y positions from your csv

# These already preserve the ordering

# Header y-values

y_var_header <- max(df$y) + 1.4

y_clin_header <- max(df$y) + 0.6

y_gene_header <- max(df$y[df$section == "Gene expression"]) + 0.4



# X positions for text columns

x_label <- 0.07

x_hrcol <- 12.8

x_pcol  <- 17.0



# Build plot

p <- ggplot(df, aes(x = HR, y = y)) +



  # reference line

  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.4, color = "gray40") +



  # confidence intervals and points

  geom_errorbarh(aes(xmin = LCL, xmax = UCL), height = 0.14, linewidth = 0.5, color = "black") +

  geom_point(size = 2.1, color = "black") +



  # left variable labels

  geom_text(aes(x = x_label, label = label), hjust = 0, size = 4.0) +



  # section headers

  annotate("text", x = x_label, y = y_var_header, label = "Variable", hjust = 0, fontface = "bold", size = 4.2) +

  annotate("text", x = x_label, y = y_clin_header, label = "Clinical variables", hjust = 0, fontface = "bold", size = 4.2) +

  annotate("text", x = x_label, y = y_gene_header, label = "Gene expression", hjust = 0, fontface = "bold", size = 4.2) +



  # right-side headers

  annotate("text", x = x_hrcol, y = y_var_header, label = "HR (95% CI)", hjust = 1, fontface = "bold", size = 4.2) +

  annotate("text", x = x_pcol,  y = y_var_header, label = "P value", hjust = 1, fontface = "bold", size = 4.2) +



  # right-side values

  geom_text(aes(x = x_hrcol, label = hr_ci), hjust = 1, size = 3.8) +

  geom_text(aes(x = x_pcol, label = p_txt), hjust = 1, size = 3.8) +



  # x-axis on log scale

  scale_x_log10(

    limits = c(0.06, 18),

    breaks = c(0.5, 1, 2, 4),

    labels = c("0.5", "1", "2", "4")

  ) +



  # y-axis

  scale_y_continuous(

    limits = c(min(df$y) - 0.5, y_var_header + 1.3),

    breaks = NULL,

    expand = c(0, 0)

  ) +



  labs(

    title = "Cox proportional hazards analysis for overall survival",

    subtitle = "Univariable clinical model plus univariable stromal gene models",

    x = "Hazard ratio",

    y = NULL

  ) +



  coord_cartesian(clip = "off") +



  theme_minimal(base_size = 13) +

  theme(

    panel.grid.major.y = element_blank(),

    panel.grid.minor = element_blank(),

    panel.grid.major.x = element_line(color = "gray85", linewidth = 0.6),

    axis.text.y = element_blank(),

    axis.ticks.y = element_blank(),

    axis.title.y = element_blank(),

    plot.title = element_text(face = "plain", hjust = 0, size = 18),

    plot.subtitle = element_text(hjust = 0, size = 13),

    plot.margin = margin(20, 40, 20, 40)

  )



# Save output

ggsave("Figure_1B.pdf", p, width = 14, height = 8)

ggsave("Figure_1B.png", p, width = 14, height = 8, dpi = 300)



cat("Done. Saved Figure_1B.pdf and .png\n")
