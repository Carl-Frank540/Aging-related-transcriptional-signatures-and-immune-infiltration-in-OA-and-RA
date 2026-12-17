# Figure 7 (OA) and Figure S3 (RA), panels a-c. R 4.5.2.
# From this directory, run Rscript --vanilla 02_figures.R to use the supplied
# fractions, or first run Rscript --vanilla 01_fractions.R to recompute them.
# Manuscript PDFs remain unchanged. Rebuilt PDFs have the suffix _replot.
# Tested with ggplot2 4.0.1, linkET 0.1.0, RColorBrewer 1.1-3 and pheatmap 1.0.13.
# Adapted from the archived BH-corrected group and correlation scripts.
# The original comparison code is also applied to the RA and control samples.
options(stringsAsFactors=FALSE, OutDec=".")
suppressPackageStartupMessages({
  library(ggplot2)
  library(linkET)
  library(grid)
})
base <- if (file.exists("input/Genes.csv")) "." else "Figure7_S3_files"
out <- file.path(base,"output")
genes <- read.csv(file.path(base,"input","Genes.csv"),header=FALSE)[[1L]]

# Test all 22 prespecified cell types as one family, including constant cells
# in the BH denominator. Keep the default handling of ranks and ties in R.
test_cells <- function(imm,group,disease) {
  control <- group=="Control"
  tab <- do.call(rbind,lapply(colnames(imm),function(cell) {
    f <- imm[,cell]
    ok <- length(unique(f))>1L
    p <- if (ok) suppressWarnings(wilcox.test(f ~ group,alternative="two.sided")$p.value) else NA_real_
    data.frame(Immune=cell, disease=disease, n_control=sum(control), n_disease=sum(!control),
               median_control=median(f[control]),median_disease=median(f[!control]),
               p.value=p,test_status=if (ok) "tested" else "not testable")
  }))
  tab$p_adj <- p.adjust(tab$p.value,"BH",n=nrow(tab))
  tab$p_adj_signif <- with(tab,ifelse(is.na(p_adj),"NA",ifelse(p_adj<.001,"***",
                            ifelse(p_adj<.01,"**",ifelse(p_adj<.05,"*","ns")))))
  tab
}

# Pool control and disease specimens within each comparison. One BH family
# covers all 4 x 21 tests. Do not use absolute correlations for the heatmap.
test_pairs <- function(imm,expr) {
  tab <- expand.grid(env=colnames(imm),spec=colnames(expr),stringsAsFactors=FALSE)
  vals <- vapply(seq_len(nrow(tab)),function(k) {
    res <- suppressWarnings(cor.test(imm[,tab$env[k]],expr[,tab$spec[k]],method="spearman"))
    c(unname(res$estimate),res$p.value)
  },numeric(2))
  tab$rho <- vals[1,]
  tab$r <- abs(tab$rho)
  tab$p <- vals[2,]
  tab$p_adj <- p.adjust(tab$p,"BH")
  tab$pd <- with(tab,ifelse(p_adj<.05,ifelse(rho>0,"positive correlation","negative correlation"),
                            "not significant"))
  tab$rd <- cut(tab$r,c(-Inf,.2,.4,.6,Inf),labels=c("< 0.2","0.2 - 0.4","0.4 - 0.6",">= 0.6"))
  tab[,c("spec","env","r","p","p_adj","rho","pd","rd")]
}

box_panel <- function(imm,group,tab,disease) {
  long <- data.frame(Immune=factor(rep(colnames(imm),each=nrow(imm)),levels=colnames(imm)),
                     Fraction=as.vector(imm),Group=rep(group,ncol(imm)))
  tab$Immune <- factor(tab$Immune,levels=colnames(imm))
  tab$y <- max(imm)*1.10
  ggplot(long,aes(Immune,Fraction,fill=Group)) +
    geom_boxplot(width=.8,outlier.size=1.7,position=position_dodge(width=.8)) +
    scale_fill_manual(values=c("#FFC0CB","#87CEFA")) +
    geom_text(data=tab,aes(x=Immune,y=y,label=p_adj_signif),inherit.aes=FALSE,size=3.5) +
    theme_classic(base_size=14) +
    theme(legend.position="top",axis.text.x=element_text(angle=45,hjust=1),
          axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.8),
          plot.margin=margin(8,10,8,10)) +
    labs(title="Immune Cell Comparison",x=NULL,y="Fraction",
         subtitle=sprintf("(Control n=%d, %s n=%d)",sum(group=="Control"),disease,sum(group==disease)),
         caption="BH-adjusted P     * < 0.05     ** < 0.01     *** < 0.001     ns >= 0.05     NA = not testable")
}

network_panel <- function(imm,tab,disease) {
  heading <- if (disease=="RA") "Gene-immune cell correlations in RA and controls" else
             "Single Gene-immune infiltrating cells Correlation"
  linkET::qcorrplot(linkET::correlate(as.data.frame(imm),method="spearman"),
                    type="lower",diag=FALSE) +
    geom_square() +
    geom_couple(aes(colour=pd,size=rd),data=tab,curvature=nice_curvature()) +
    scale_fill_gradientn(colours=rev(RColorBrewer::brewer.pal(8,"Pastel2")),
                         name="Cell-Cell Correlation") +
    scale_size_manual(name="Absolute Spearman r",
                      values=c("< 0.2"=.5,"0.2 - 0.4"=1,"0.4 - 0.6"=2,">= 0.6"=3)) +
    scale_colour_manual(name="BH-adjusted P < 0.05",
                        values=c("positive correlation"="#F28C8C","negative correlation"="#8AB8FF",
                                 "not significant"="#B2BABB"),
                        labels=c("positive correlation"="Positive","negative correlation"="Negative",
                                 "not significant"="Not significant")) +
    guides(size=guide_legend(override.aes=list(colour="grey35"),order=2),
           colour=guide_legend(override.aes=list(size=3),order=1),
           fill=guide_colorbar(order=3)) +
    labs(title=heading,x=NULL,y=NULL) +
    theme_minimal() +
    theme(panel.grid.major=element_line(colour="#f0f0f0",linewidth=.5),
          panel.grid.minor=element_line(colour="#f0f0f0",linewidth=.25),
          axis.text=element_text(size=10,colour="#555555"),
          axis.text.x=element_text(angle=90,hjust=1,vjust=.5),
          plot.title=element_text(size=16,face="bold",colour="#d35400",hjust=.5))
}

draw_panels <- function(path,imm,group,diff,variable,pairs,disease) {
  pdf(path,width=17.7,height=13.7,title="",useDingbats=FALSE)
  on.exit(dev.off(),add=TRUE)
  grid.newpage()
  plot_a <- box_panel(imm,group,diff,disease)
  plot_b <- network_panel(variable,pairs,disease)
  rho <- matrix(pairs$rho,nrow=length(genes),byrow=TRUE,
                dimnames=list(genes,colnames(variable)))
  plot_c <- pheatmap::pheatmap(rho,silent=TRUE,cluster_rows=FALSE,cluster_cols=FALSE,
      color=colorRampPalette(c("#6b8e23","white","#ba6262"))(100),
      display_numbers=matrix(sprintf("%.2f",rho),nrow=length(genes)),number_color="black",
      fontsize=18,fontsize_number=15,fontsize_row=19,fontsize_col=17,border_color=NA,
      main="Correlation between genes and immune cells")$gtable
  draw <- function(g,x,y,w,h) {
    pushViewport(viewport(x=x,y=y,width=w,height=h,just=c("left","bottom")))
    grid.draw(g)
    popViewport()
  }
  draw(ggplotGrob(plot_a),.019,.501,.456,.461)
  draw(ggplotGrob(plot_b),.471,.495,.522,.482)
  draw(plot_c,.029,.014,.946,.459)
  grid.text(c("a","b","c"),x=c(.012,.469,.012),y=c(.976,.976,.464),
            gp=gpar(fontfamily="serif",fontsize=30))
}

run_group <- function(disease) {
  stem <- if (disease=="OA") "Figure7" else "Figure_S3"
  dest <- function(suffix) file.path(out,paste0(stem,suffix))
  imm <- as.matrix(read.csv(dest("_fractions.csv"),row.names=1,check.names=FALSE))
  expr <- read.csv(file.path(base,"input",paste0(disease,"_Control.csv")),
                   row.names=1,check.names=FALSE)
  ids <- rownames(imm)
  stopifnot(ncol(imm)==22L,all(is.finite(imm)),all(genes %in% rownames(expr)),
            setequal(ids,colnames(expr)),all(sub(".*_","",ids) %in% c("con",disease)))
  expr <- t(as.matrix(expr[genes,ids,drop=FALSE]))
  group <- factor(ifelse(grepl("_con$",ids),"Control",disease),levels=c("Control",disease))
  diff <- test_cells(imm,group,disease)
  variable <- imm[,apply(imm,2,sd)>0,drop=FALSE]
  pairs <- test_pairs(variable,expr)
  stopifnot(nrow(pairs)==84L,identical(rownames(expr),rownames(variable)))
  write.csv(diff,dest("_Wilcoxon_BH.csv"),row.names=FALSE)
  write.csv(pairs,dest("_gene_cell_BH.csv"),row.names=FALSE)
  write.csv(cor(variable,method="spearman"),dest("_cell_cell_Spearman.csv"))
  draw_panels(dest("_replot.pdf"),imm,group,diff,variable,pairs,disease)
  message(stem," (n=",length(ids),"): ",sum(diff$p_adj<.05,na.rm=TRUE),
          " significant cell types, ",sum(pairs$p_adj<.05)," significant gene-cell associations.")
}
run_group("OA")
run_group("RA")
