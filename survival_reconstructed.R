# Reconstructed from archived CSVs; numerical checks performed independently in Python.
library(survival)
library(ggplot2)
expr <- read.csv("data/PAAD_primary_TPM_stromaGenes_SYMBOLS.csv", row.names=1, check.names=FALSE)
s <- read.csv("data/PAAD_primary_survivalTable.csv")
s <- s[complete.cases(s[,c("os_days","event")]), ]
genes <- c("ACTA2","PDGFRB","COL1A1","COL1A2","COL3A1","COL5A1","COL11A1","FN1","SPARC","DCN","LUM","TAGLN")
refined <- c("COL1A1","COL1A2","COL3A1","COL5A1","COL11A1","FN1","LUM")
stopifnot(all(genes %in% rownames(expr)), all(s$barcode %in% colnames(expr)), !anyDuplicated(s$barcode))
stopifnot(nrow(s) == 161, all(s$event %in% c(0,1)), !anyDuplicated(substr(s$barcode,1,12)))
z <- log2(as.matrix(expr[genes,s$barcode])+1)
s$stromal_score <- colMeans(z)
s$refined_stromal_score <- colMeans(z[refined,,drop=FALSE])
e <- read.csv("data/PAAD_tidyestimate_scores.csv")
s$estimate_scaled <- as.numeric(scale(e$stromal[match(s$barcode,e$sample)]))
m <- read.csv("data/TCGA-PAAD_primaryOnly_metadata.csv")
stopifnot(!anyDuplicated(e$sample), !anyDuplicated(m$barcode), all(s$barcode %in% m$barcode), all(is.finite(s$stromal_score)), all(is.finite(s$refined_stromal_score)), all(is.finite(s$estimate_scaled)))
m <- m[match(s$barcode,m$barcode),]
s$age <- m$age_at_diagnosis/365.25
s$male <- ifelse(is.na(m$gender),NA,as.integer(m$gender=="male"))
s$stage <- ifelse(m$ajcc_pathologic_stage %in% c("Stage I","Stage IA","Stage IB"),0,ifelse(m$ajcc_pathologic_stage %in% c("Stage II","Stage IIA","Stage IIB","Stage III","Stage IV"),1,NA))
fit <- function(x,label) {
 d <- data.frame(time=s$os_days,event=s$event,x=x)
 f <- summary(coxph(Surv(time,event)~x,data=d,ties="efron"))
 data.frame(n=f$n, events=f$nevent, HR=f$conf.int[1,"exp(coef)"],LCL=f$conf.int[1,"lower .95"],UCL=f$conf.int[1,"upper .95"],pval=f$coefficients[1,"Pr(>|z|)"],variable=label)
}
b <- do.call(rbind,c(list(fit(s$stromal_score,"Stromal score"),fit(s$age,"Age at diagnosis"),fit(s$male,"Male vs Female"),fit(s$stage,"Stage II-IV vs Stage I")),lapply(genes,function(g) fit(z[g,],g))))
b$hr_ci <- sprintf("%.2f (%.2f, %.2f)",b$HR,b$LCL,b$UCL)
b$p_txt <- sprintf("%.3f",b$pval)
b$y <- rev(seq_len(nrow(b)))
write.csv(b,"Figure_1B_results.csv",row.names=FALSE)
cd <- rbind(fit(s$estimate_scaled,"ESTIMATE stromal score (scaled)"),fit(s$refined_stromal_score,"Refined stromal score"))
stopifnot(b$n[1] == 161, all(cd$n == 161))
print(rbind(b[1, c("n","events","HR","LCL","UCL","pval","variable")], cd))
write.csv(cd,"cox_estimate_refined_results.csv",row.names=FALSE)
for(i in seq_len(nrow(cd))) {
 p <- ggplot(cd[i,],aes(HR,variable))+geom_vline(xintercept=1,linetype="dashed")+geom_errorbarh(aes(xmin=LCL,xmax=UCL),height=.1)+geom_point()+scale_x_log10()+theme_minimal()+labs(x="Hazard ratio",y=NULL)
 ggsave(paste0("Figure_1",c("C","D")[i],".png"),p,width=7,height=2,dpi=300)
}
write.csv(s,"reconstructed_scores.csv",row.names=FALSE)
