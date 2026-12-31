# Figure 1A: 12-gene stromal activation score vs ESTIMATE stromal score
library(ggplot2)
expr <- read.csv("data/PAAD_primary_TPM_stromaGenes_SYMBOLS.csv", row.names=1, check.names=FALSE)
s <- read.csv("data/PAAD_primary_survivalTable.csv")
s <- s[complete.cases(s[,c("os_days","event")]), ]
e <- read.csv("data/PAAD_tidyestimate_scores.csv")
stopifnot(nrow(s) == 161, all(s$barcode %in% colnames(expr)), all(s$barcode %in% e$sample))
d <- data.frame(barcode=s$barcode,
  activation=colMeans(log2(as.matrix(expr[,s$barcode])+1)),
  estimate=e$stromal[match(s$barcode,e$sample)])
stopifnot(nrow(expr) == 12)
r <- cor.test(d$activation, d$estimate, method="spearman", exact=FALSE)
lab <- sprintf("Spearman rho = %.2f (n = %d)", r$estimate, nrow(d))
print(lab); print(r$p.value)
p <- ggplot(d, aes(estimate, activation)) + geom_point(alpha=0.7) +
  annotate("text", x=-Inf, y=Inf, label=lab, hjust=-0.05, vjust=1.5) +
  theme_classic() + labs(x="ESTIMATE stromal score", y="12-gene stromal activation score")
dir.create("results", showWarnings=FALSE)
ggsave("results/Figure_1A.png", p, width=6, height=4.5, dpi=300)
