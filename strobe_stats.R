# Numbers reported for STROBE items: flow, characteristics, follow-up, model checks
library(survival)
expr <- read.csv("data/PAAD_primary_TPM_stromaGenes_SYMBOLS.csv", row.names=1, check.names=FALSE)
all <- read.csv("data/PAAD_primary_survivalTable.csv")
s <- all[complete.cases(all[,c("os_days","event")]), ]
m <- read.csv("data/TCGA-PAAD_primaryOnly_metadata.csv")
m <- m[match(s$barcode, m$barcode), ]
e <- read.csv("data/PAAD_tidyestimate_scores.csv")
cat("primary:", nrow(all), "excluded:", nrow(all)-nrow(s), "analysed:", nrow(s), "deaths:", sum(s$event), "\n")
print(table(all$vital_status[!all$barcode %in% s$barcode]))
age <- m$age_at_diagnosis/365.25
cat("age mean", mean(age,na.rm=TRUE), "sd", sd(age,na.rm=TRUE), "missing", sum(is.na(age)), "\n")
print(table(m$gender, useNA="ifany")); print(table(m$ajcc_pathologic_stage, useNA="ifany"))
print(survfit(Surv(os_days, 1-event) ~ 1, data=s))  # median follow-up (reverse Kaplan-Meier)
print(survfit(Surv(os_days, event) ~ 1, data=s))    # median overall survival
z <- log2(as.matrix(expr[, s$barcode]) + 1)
six <- c("COL1A2","COL3A1","COL5A1","COL11A1","FN1","LUM")
x <- list(full=colMeans(z), six=colMeans(z[six,]), estimate=as.numeric(scale(e$stromal[match(s$barcode,e$sample)])))
for (n in names(x)) {
  d <- data.frame(time=s$os_days, event=s$event, x=x[[n]])
  f <- coxph(Surv(time,event) ~ x, data=d)
  sd1 <- summary(coxph(Surv(time,event) ~ scale(x), data=d))$conf.int
  cat("\n==", n, "== C-index", summary(f)$concordance[1], " PH p", cox.zph(f, transform="rank")$table[1,"p"], " HR per SD", sd1[1,c(1,3,4)], "\n")
}
