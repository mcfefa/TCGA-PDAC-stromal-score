# Reconstructed Figure 1A: restrict to the complete survival cohort.
library(ggplot2)
e <- read.csv("data/PAAD_tidyestimate_scores_with_purity.csv")
s <- read.csv("data/PAAD_primary_survivalTable.csv")
e <- e[e$sample %in% s$barcode[complete.cases(s[,c("os_days","event")])],]
stopifnot(nrow(e) == 161, !anyDuplicated(e$sample), all(is.finite(as.matrix(e[,c("stromal","immune","purity")]))))
q <- quantile(e$stromal,c(.25,.75))
e <- e[e$stromal<=q[1] | e$stromal>=q[2],]
e$group <- ifelse(e$stromal<=q[1],"Low stromal composition (Q1)","High stromal composition (Q4)")
e$group <- factor(e$group, levels=c("Low stromal composition (Q1)","High stromal composition (Q4)"))
stopifnot(all(table(e$group) == 41))
rescale <- function(x) (x-min(x))/(max(x)-min(x))
a <- rescale(e$stromal); b <- rescale(e$immune); c <- e$purity
p <- a+b+c
e$Stromal <- a/p; e$Immune <- b/p; e$Tumor <- c/p
e <- e[order(e$group,e$Stromal),]
e$x <- ave(seq_len(nrow(e)),e$group,FUN=seq_along)
long <- do.call(rbind,lapply(c("Immune","Stromal","Tumor"),function(k) data.frame(group=e$group,x=e$x,Component=k,Prop=e[[k]])))
long$Component <- factor(long$Component,levels=c("Immune","Stromal","Tumor"))
plot <- ggplot(long,aes(x,Prop,fill=Component))+geom_col(width=1)+facet_wrap(~group)+scale_fill_manual(values=c(Immune="#B73779",Stromal="#FC8961",Tumor="#51127C"))+theme_minimal()+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank())+labs(x="Samples",y="Estimated relative proportion")
ggsave("Figure_1A.png",plot,width=10,height=4,dpi=300)
print(tapply(e$Stromal,e$group,summary)); print(table(e$group))

med <- tapply(e$Stromal,e$group,median)
fold <- unname(med[2]/med[1])
print(fold)
write.csv(data.frame(group=levels(e$group), n=as.integer(table(e$group)), min=as.numeric(tapply(e$Stromal,e$group,min)), max=as.numeric(tapply(e$Stromal,e$group,max)), median=as.numeric(med), high_to_low_median_ratio=fold), "Figure_1A_summary.csv", row.names=FALSE)
