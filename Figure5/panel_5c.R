# Panel 5c: WT and delta_porU CFU growth
# Run from the package root: python3 run_panel.py --run 5c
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

# CFU: one ratio per experimental block, after averaging its three colony counts.
# Workbook raw-sheet blocks A:E, J:N, T:X, rows 2:13 (not 9 independent samples).
cfufile <- file.path(root,"Hst5_growth/CFU_counts_raw.xlsx")
m <- as.matrix(read_excel(cfufile,sheet="\u539f\u59cb",col_names=FALSE,.name_repair="minimal"))
cfu <- do.call(rbind,lapply(seq_along(c(1,10,20)),function(k) {
  j<-c(1,10,20)[k]
  do.call(rbind,lapply(c("G-","G+","D-","D+"),function(g) {
    r0<-which(m[1:13,j]==paste(g,"0")); r16<-which(m[1:13,j]==paste(g,"16"))
    a<-as.numeric(m[r0,j+1:3]); b<-as.numeric(m[r16,j+1:3])
    stopifnot(length(a)==3,length(b)==3,all(is.finite(c(a,b))),mean(a)>0)
    data.frame(group=g,block=k,cfu0=mean(a),cfu16=mean(b),value=mean(b)/mean(a))
  }))
}))
cfu$treatment <- ifelse(grepl("+",cfu$group,fixed=TRUE),"Histatin5","PBS")
cfu$x <- unname(c("G-"=1,"G+"=2,"D-"=3.4,"D+"=4.4)[cfu$group])
cs <- summ(cfu)
pc <- ggplot(cfu,aes(x,value)) + geom_hline(yintercept=1,linetype="dashed",color="grey50",linewidth=.55) +
  geom_point(aes(color=treatment),position=position_jitter(width=.055,height=0,seed=5),size=2.7) +
  geom_errorbar(data=cs,aes(x=x,y=mean,ymin=low,ymax=high),inherit.aes=FALSE,width=.18,linewidth=.7) +
  geom_point(data=cs,aes(x=x,y=mean),inherit.aes=FALSE,shape=95,size=7) +
  scale_color_manual(values=cols,guide="none") +
  scale_x_continuous(breaks=c(1,2,3.4,4.4),labels=rep(c("PBS","Histatin5"),2),limits=c(.5,4.9)) +
  scale_y_continuous(limits=c(0,5.1),breaks=0:5,expand=expansion(mult=c(0,0))) +
  labs(x=NULL,y="Growth ratio (16 h CFU / 0 h CFU)",title=expression(italic(P.~gingivalis)),
       subtitle="ATCC 33277 (WT)                         ΔporU",tag="c")
pc <- bracket(pc,1,2,4.5,test(subset(cfu,grepl("G",group)),"c_WT"),.065)
pc <- bracket(pc,3.4,4.4,4.5,test(subset(cfu,grepl("D",group)),"c_delta_porU"),.065)

ggsave(file.path(pdfdir, 'panel_5c.pdf'), pc, device=cairo_pdf,
       width=5.5, height=4.25, bg='white')
write.csv(cfu, file.path(out, 'panel_5c_values.csv'), row.names=FALSE)
result <- list(values=cfu, tests=do.call(rbind, tests), error_bars='SD')
saveRDS(result, file.path(out, 'panel_5c_data_and_statistics.rds'))
jsonlite::write_json(result, file.path(out, 'panel_5c_data_and_statistics.json'), pretty=TRUE, digits=12)
capture.output(sessionInfo(), file=file.path(out, 'sessionInfo.txt'))
