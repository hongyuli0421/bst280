# Run from the folder containing the two limma CSV files.
# In RStudio: Session > Set Working Directory > To Source File Location.
a <- read.csv('02_limma_LUAD_vs_GTEx.csv')
b <- read.csv('02_limma_LUSC_vs_GTEx.csv')
stopifnot(!anyDuplicated(a$gene_id), !anyDuplicated(b$gene_id), setequal(a$gene_id,b$gene_id))
get_de <- function(d,t) d$gene_id[which(d$adj.P.Val < .05 & abs(d$log2FC) > t)]
res <- do.call(rbind,lapply(c(.5,1,1.5,2),function(t){
  x <- get_de(a,t); y <- get_de(b,t); z <- intersect(x,y)
  same <- sum(a$log2FC[match(z,a$gene_id)] * b$log2FC[match(z,b$gene_id)] > 0)
  data.frame(abs_log2FC_cutoff=t,LUAD=length(x),LUSC=length(y),shared=length(z),union=length(union(x,y)),jaccard=length(z)/length(union(x,y)),same_direction=same,same_direction_fraction=same/length(z))
}))
print(res)
write.csv(res,'sensitivity_results_R.csv',row.names=FALSE)
x <- get_de(a,1); y <- get_de(b,1)
png('DEG_overlap_R.png',width=1200,height=800,res=150)
par(mar=c(2,1,4,1)); plot.new(); plot.window(xlim=c(-2,2),ylim=c(-1.3,1.3),asp=1)
symbols(c(-.55,.55),c(0,0),circles=c(1,1),inches=FALSE,add=TRUE,bg=adjustcolor(c('#C65A80','#4A9C78'),alpha.f=.5),fg=NA)
text(c(-1.05,0,1.05),0,format(c(length(setdiff(x,y)),length(intersect(x,y)),length(setdiff(y,x))),big.mark=','),cex=1.4)
text(c(-.85,.85),1.12,c('LUAD','LUSC')); title('DEG overlap at |log2FC| > 1'); mtext('BH FDR < 0.05',side=1,line=0); dev.off()
png('DEG_sensitivity_R.png',width=1300,height=850,res=150)
par(mar=c(5,5,4,2)); plot(res$abs_log2FC_cutoff,100*res$jaccard,type='b',pch=19,lwd=2,col='#365E83',ylim=c(0,112),xaxt='n',xlab='Absolute log2 fold-change cutoff',ylab='Percent',main='Overlap declines; direction stays consistent'); axis(1,at=res$abs_log2FC_cutoff); lines(res$abs_log2FC_cutoff,100*res$same_direction_fraction,type='b',pch=15,lwd=2,col='#4A9C78'); text(res$abs_log2FC_cutoff,100*res$jaccard,labels=sprintf('%.1f%%',100*res$jaccard),pos=3,cex=.8); text(res$abs_log2FC_cutoff,100*res$same_direction_fraction,labels=sprintf('%.1f%%',100*res$same_direction_fraction),pos=3,cex=.8); legend('bottomleft',c('Jaccard overlap','Same direction among shared DEGs'),col=c('#365E83','#4A9C78'),pch=c(19,15),lty=1,bty='n',cex=.85); dev.off()
