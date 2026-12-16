# Panel 5f: TNFA qPCR
# Run from the package root: python3 run_panel.py --run 5f
# Source provenance and input mappings: manifest.json.

# Redraw Figure 5 c-g from local source data; originals are never modified.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(readxl)})
arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
out <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", arg[1]), fixed=TRUE)))
root <- normalizePath(file.path(out, "../.."))
pdfdir <- file.path(out, "output/pdf")
dir.create(pdfdir, recursive=TRUE, showWarnings=FALSE)
cols <- c(PBS="#2874C5", Histatin5="#EABF00")
theme_set(theme_classic(base_size=11, base_family="Arial") + theme(
  axis.text=element_text(color="black"), axis.line=element_line(linewidth=.55),
  axis.ticks=element_line(linewidth=.5), axis.title=element_text(size=11),
  plot.title=element_text(size=12,face="bold",hjust=.5),
  plot.subtitle=element_text(size=10,hjust=.5),
  legend.position="top", legend.title=element_blank(),
  plot.tag=element_text(face="bold",size=18),
  plot.margin=margin(10,12,10,10)))
sig <- function(p) ifelse(p<=.0001,"****",ifelse(p<=.001,"***",ifelse(p<=.01,"**",ifelse(p<=.05,"*","ns"))))
tests <- list()
test <- function(d, id) {
  tt <- t.test(value~treatment, data=d, var.equal=FALSE)
  tests[[id]] <<- data.frame(comparison=id, p=tt$p.value, label=sig(tt$p.value), method="Two-sided unpaired Welch t-test; unadjusted")
  sig(tt$p.value)
}
summ <- function(d, mult=1) {
  do.call(rbind,lapply(split(d,d$x),function(z) data.frame(x=z$x[1], treatment=z$treatment[1],
    mean=mean(z$value),sd=sd(z$value),n=nrow(z),low=mean(z$value)-mult*sd(z$value),high=mean(z$value)+mult*sd(z$value))))
}
bracket <- function(p,x1,x2,y,label,step) p +
  annotate("segment",x=x1,xend=x2,y=y,yend=y,linewidth=.5) +
  annotate("segment",x=c(x1,x2),xend=c(x1,x2),y=y,yend=y-step,linewidth=.5) +
  annotate("text",x=(x1+x2)/2,y=y+step*.7,label=label,vjust=0,size=4,family="Arial")

# qPCR: preserve existing Fc values, not a new Ct-normalization analysis.
qp <- read.csv(file.path(root,"qPCR/Fc_pg_delta.csv"),fileEncoding="GB18030",check.names=FALSE)
qp <- qp[qp$Group%in%c("D+","D-","G+","G-"),]
qp$treatment <- ifelse(grepl("+",qp$Group,fixed=TRUE),"Histatin5","PBS")
qp$x <- unname(c("D+"=1,"D-"=2,"G+"=3.5,"G-"=4.5)[qp$Group])
qp$value <- qp$Fc
qplot <- function(gene,tag,title,top,by) {
  d<-qp[qp$Gene==gene,]; s<-summ(d,mult=2) # original mean_sdl default: +/-2 SD, NOT SEM
  p<-ggplot(d,aes(x,value)) +
    geom_col(data=s,aes(x=x,y=mean,fill=treatment),inherit.aes=FALSE,width=.70,color="black",linewidth=.55) +
    geom_errorbar(data=s,aes(x=x,y=mean,ymin=low,ymax=high),inherit.aes=FALSE,width=.20,linewidth=.6) +
    geom_point(position=position_jitter(width=.09,height=0,seed=18),size=2) +
    scale_fill_manual(values=cols,breaks=c("Histatin5","PBS")) +
    scale_x_continuous(breaks=c(1.5,4),labels=expression(atop(italic(P.~gingivalis),Delta*italic(porU)*"::ErmF-AM"),atop(italic(P.~gingivalis),"ATCC 33277")),limits=c(.45,5.05)) +
    scale_y_continuous(limits=c(0,top),breaks=seq(0,top,by),expand=expansion(mult=c(0,0))) +
    labs(x=NULL,y="Fold change",title=title,tag=tag)
  p<-bracket(p,1,2,top*.88,test(d[startsWith(d$Group,"D"),],paste0(tag,"_delta_porU")),top*.01)
  bracket(p,3.5,4.5,top*.88,test(d[startsWith(d$Group,"G"),],paste0(tag,"_WT")),top*.01)
}
# Select only the target gene and use its current manuscript panel label.
qp <- qp[qp$Gene == 'TNFα', , drop=FALSE]
p <- qplot('TNFα', 'f', 'TNF-alpha expression', 155, 50)
ggsave(file.path(pdfdir, 'panel_5f.pdf'), p, device=cairo_pdf,
       width=5.5, height=4.25, bg='white')
write.csv(qp, file.path(out, 'panel_5f_values.csv'), row.names=FALSE)
result <- list(values=qp, tests=do.call(rbind, tests), error_bars='2 SD (retained source convention)')
saveRDS(result, file.path(out, 'panel_5f_data_and_statistics.rds'))
jsonlite::write_json(result, file.path(out, 'panel_5f_data_and_statistics.json'), pretty=TRUE, digits=12)
capture.output(sessionInfo(), file=file.path(out, 'sessionInfo.txt'))
